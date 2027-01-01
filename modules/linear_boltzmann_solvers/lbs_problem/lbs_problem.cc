// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/point_source/point_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/field_functions/field_function_grid_based.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mpi/mpi_utils.h"
#include "framework/mpi/sweep_communicator.h"
#include "framework/utils/hdf_utils.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/data_types/allowable_range.h"
#include "framework/utils/error.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/caliper_scopes.h"
#include "caliper/cali.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <fstream>
#include <cstring>
#include <cassert>
#include <memory>
#include <optional>
#include <stdexcept>
#include <sys/stat.h>
#include <unordered_map>
#include <functional>
#include <utility>

namespace opensn
{

InputParameters
LBSProblem::GetInputParameters()
{
  InputParameters params = Problem::GetInputParameters();

  params.ChangeExistingParamToOptional("name", "LBSProblem");

  params.AddRequiredParameter<std::shared_ptr<Mesh>>("mesh", "Mesh");

  params.AddRequiredParameter<unsigned int>("num_groups",
                                            "The total number of groups within the solver");

  params.AddRequiredParameterArray("groupsets",
                                   "An array of blocks each specifying the input parameters for a "
                                   "\"LBSGroupset\".");

  params.AddRequiredParameterArray("xs_map",
                                   "Cross-section map from block IDs to cross-section objects.");

  params.AddOptionalParameterArray<std::shared_ptr<VolumetricSource>>(
    "volumetric_sources", {}, "An array of handles to volumetric sources.");

  params.AddOptionalParameterArray<std::shared_ptr<PointSource>>(
    "point_sources", {}, "An array of point sources.");

  params.AddOptionalParameterBlock(
    "options", ParameterBlock(), "Block of options. See \"OptionsBlock\".");

  params.AddOptionalParameter("use_gpus", false, "Offload the sweep computation to GPUs.");

  return params;
}

LBSProblem::LBSProblem(const InputParameters& params)
  : Problem(params),
    num_groups_(params.GetParamValue<unsigned int>("num_groups")),
    grid_(params.GetSharedPtrParam<Mesh>("mesh")),
    use_gpus_(params.GetParamValue<bool>("use_gpus"))
{
  // Initialize options
  if (params.IsParameterValid("options"))
  {
    auto options_params = LBSProblem::GetOptionsBlock();
    options_params.AssignParameters(params.GetParam("options"));
    ParseOptions(options_params);
  }

  // Set geometry type
  geometry_type_ = grid_->GetGeometryType();

  InitializeGroupsets(params);
  InitializeSources(params);
  InitializeXSMap(params);
}

const LBSOptions&
LBSProblem::GetOptions() const
{
  return options_;
}

double
LBSProblem::GetTime() const
{
  return time_;
}

void
LBSProblem::SetTime(double time)
{
  time_ = time;
}

void
LBSProblem::SetTimeStep(double dt)
{
  OpenSnInvalidArgumentIf(not std::isfinite(dt) or dt <= 0.0,
                          GetName() + ": dt must be finite and greater than zero.");
  dt_ = dt;
}

double
LBSProblem::GetTimeStep() const
{
  return dt_;
}

void
LBSProblem::SetTheta(double theta)
{
  OpenSnInvalidArgumentIf(not std::isfinite(theta) or theta <= 0.0 or theta > 1.0,
                          GetName() + ": theta must be in (0.0, 1.0].");
  theta_ = theta;
}

double
LBSProblem::GetTheta() const
{
  return theta_;
}

bool
LBSProblem::IsTimeDependent() const
{
  return false;
}

void
LBSProblem::SetTimeDependentMode()
{
  throw std::invalid_argument(GetName() +
                              ": Time-dependent mode is not supported for this problem type.");
}

void
LBSProblem::SetSteadyStateMode()
{
  // Steady-state is the default for problem types without time-dependent support.
}

GeometryType
LBSProblem::GetGeometryType() const
{
  return geometry_type_;
}

unsigned int
LBSProblem::GetNumMoments() const
{
  return num_moments_;
}

unsigned int
LBSProblem::GetMaxCellDOFCount() const
{
  return max_cell_dof_count_;
}

unsigned int
LBSProblem::GetMinCellDOFCount() const
{
  return min_cell_dof_count_;
}

bool
LBSProblem::UseGPUs() const
{
  return use_gpus_;
}

unsigned int
LBSProblem::GetNumGroups() const
{
  return num_groups_;
}

unsigned int
LBSProblem::GetScatteringOrder() const
{
  return scattering_order_;
}

unsigned int
LBSProblem::GetNumPrecursors() const
{
  return num_precursors_;
}

unsigned int
LBSProblem::GetMaxPrecursorsPerMaterial() const
{
  return max_precursors_per_material_;
}

const std::vector<LBSGroupset>&
LBSProblem::GetGroupsets() const
{
  return groupsets_;
}

LBSGroupset&
LBSProblem::GetGroupset(size_t groupset_id)
{
  return groupsets_.at(groupset_id);
}

const LBSGroupset&
LBSProblem::GetGroupset(size_t groupset_id) const
{
  return groupsets_.at(groupset_id);
}

size_t
LBSProblem::GetNumGroupsets() const
{
  return groupsets_.size();
}

namespace
{

template <typename Source>
void
CheckSourcePointers(const std::vector<std::shared_ptr<Source>>& sources, const char* parameter)
{
  for (size_t i = 0; i < sources.size(); ++i)
    OpenSnInvalidArgumentIf(not sources[i],
                            std::string(parameter) + "[" + std::to_string(i) +
                              "] must be a source object.");
}

} // namespace

void
LBSProblem::SetPointSources(const std::vector<std::shared_ptr<PointSource>>& sources,
                            bool clear_existing)
{
  CheckSourcePointers(sources, "point_sources");
  auto new_sources = clear_existing ? std::vector<std::shared_ptr<PointSource>>{} : point_sources_;
  for (const auto& source : sources)
  {
    // Locate the source in the mesh first; some rules need its location.
    source->Initialize(*this);
    new_sources.push_back(source);
  }
  ValidateChange(point_sources_, new_sources);
  point_sources_ = std::move(new_sources);
}

void
LBSProblem::AddPointSource(std::shared_ptr<PointSource> point_source)
{
  SetPointSources({std::move(point_source)}, false);
}

void
LBSProblem::ClearPointSources()
{
  SetPointSources({}, true);
}

const std::vector<std::shared_ptr<PointSource>>&
LBSProblem::GetPointSources() const
{
  return point_sources_;
}

void
LBSProblem::SetVolumetricSources(const std::vector<std::shared_ptr<VolumetricSource>>& sources,
                                 bool clear_existing)
{
  CheckSourcePointers(sources, "volumetric_sources");
  auto new_sources =
    clear_existing ? std::vector<std::shared_ptr<VolumetricSource>>{} : volumetric_sources_;
  for (const auto& source : sources)
  {
    source->Initialize(*this);
    new_sources.push_back(source);
  }
  ValidateChange(volumetric_sources_, new_sources);
  volumetric_sources_ = std::move(new_sources);
}

void
LBSProblem::AddVolumetricSource(std::shared_ptr<VolumetricSource> volumetric_source)
{
  SetVolumetricSources({std::move(volumetric_source)}, false);
}

void
LBSProblem::ClearVolumetricSources()
{
  SetVolumetricSources({}, true);
}

const std::vector<std::shared_ptr<VolumetricSource>>&
LBSProblem::GetVolumetricSources() const
{
  return volumetric_sources_;
}

const BlockID2XSMap&
LBSProblem::GetBlockID2XSMap() const
{
  return block_id_to_xs_map_;
}

void
LBSProblem::SetBlockID2XSMap(const BlockID2XSMap& xs_map)
{
  ValidateChange(block_id_to_xs_map_, xs_map);

  const BlockID2XSMap old_xs_map = block_id_to_xs_map_;
  const size_t old_max_precursors_per_material = max_precursors_per_material_;
  const auto old_precursor_new_state = precursor_new_local_;
  const auto old_precursor_old_state = precursor_old_local_;
  const bool old_use_precursors = options_.use_precursors;

  block_id_to_xs_map_ = xs_map;
  RebuildRuntimeObjects();

  if (options_.use_precursors)
  {
    const size_t new_max_precursors_per_material = max_precursors_per_material_;
    const size_t num_precursor_dofs = local_node_count_ * new_max_precursors_per_material;

    std::vector<double> remapped_precursors_new(num_precursor_dofs, 0.0);
    std::vector<double> remapped_precursors_old(num_precursor_dofs, 0.0);
    // Families are matched by index. Concentrations in families that the new material does not
    // have are discarded; the sum of their absolute nodal values is reported below.
    double local_discarded = 0.0;
    if (old_precursor_new_state.size() == local_node_count_ * old_max_precursors_per_material)
    {
      for (const auto& cell : grid_->GetLocalCells())
      {
        unsigned int old_num_precursors = 0;
        if (const auto old_xs_it = old_xs_map.find(cell->block_id); old_xs_it != old_xs_map.end())
        {
          const auto& old_xs = old_xs_it->second;
          if (old_xs->IsFissionable())
            old_num_precursors = old_xs->GetPrecursors().size();
        }

        const auto& new_xs = block_id_to_xs_map_.at(cell->block_id);
        const unsigned int new_num_precursors =
          new_xs->IsFissionable() ? new_xs->GetPrecursors().size() : 0;
        const unsigned int num_precursors_to_copy =
          std::min(old_num_precursors, new_num_precursors);

        const auto& cell_mapping = discretization_->GetCellMapping(*cell);
        for (size_t i = 0; i < cell_mapping.GetNumNodes(); ++i)
        {
          const auto node_id = discretization_->MapDOFLocal(*cell, i);
          const size_t old_base = node_id * old_max_precursors_per_material;
          const size_t new_base = node_id * new_max_precursors_per_material;
          for (unsigned int j = 0; j < num_precursors_to_copy; ++j)
          {
            remapped_precursors_new[new_base + j] = old_precursor_new_state[old_base + j];
            remapped_precursors_old[new_base + j] = old_precursor_old_state[old_base + j];
          }
          for (unsigned int j = num_precursors_to_copy; j < old_num_precursors; ++j)
            local_discarded += std::fabs(old_precursor_new_state[old_base + j]) +
                               std::fabs(old_precursor_old_state[old_base + j]);
        }
      }
    }

    double global_discarded = 0.0;
    mpi_comm.all_reduce(local_discarded, global_discarded, mpi::op::sum<double>());
    if (global_discarded > 0.0)
      log.Log0Warning() << GetName()
                        << ": The new cross sections have fewer precursor families than the old "
                           "ones in some cells; precursor concentrations of the missing families "
                           "(sum of absolute nodal values over the new and old time levels "
                        << global_discarded << ") were discarded";

    precursor_new_local_ = std::move(remapped_precursors_new);
    precursor_old_local_ = std::move(remapped_precursors_old);
  }
  else
  {
    // Without a given value, use_precursors follows the materials, so it switches off when the new
    // cross sections have no fissionable material. The concentrations are then discarded.
    if (old_use_precursors)
    {
      double local_discarded = 0.0;
      for (const auto value : old_precursor_new_state)
        local_discarded += std::fabs(value);
      for (const auto value : old_precursor_old_state)
        local_discarded += std::fabs(value);
      double global_discarded = 0.0;
      mpi_comm.all_reduce(local_discarded, global_discarded, mpi::op::sum<double>());
      if (global_discarded > 0.0)
        log.Log0Warning() << GetName()
                          << ": The new cross sections have no fissionable material, so precursors "
                             "are no longer used and their concentrations (sum of absolute nodal "
                             "values over the new and old time levels "
                          << global_discarded << ") were discarded";
    }
    precursor_new_local_.clear();
    precursor_old_local_.clear();
  }
}

void
LBSProblem::RebuildRuntimeObjects()
{
  InitializeMaterials();
  auto outflow = std::move(outflow_carrier_);
  ResetGPUCarriers();
  outflow_carrier_ = std::move(outflow);
  InitializeGPUExtras();
}

std::shared_ptr<Mesh>
LBSProblem::GetGrid() const
{
  return grid_;
}

const SpatialDiscretization&
LBSProblem::GetSpatialDiscretization() const
{
  return *discretization_;
}

const std::vector<UnitCellMatrices>&
LBSProblem::GetUnitCellMatrices() const
{
  return unit_cell_matrices_;
}

const std::map<uint64_t, UnitCellMatrices>&
LBSProblem::GetUnitGhostCellMatrices() const
{
  return unit_ghost_cell_matrices_;
}

const std::vector<CellLBSView>&
LBSProblem::GetCellTransportViews() const
{
  return cell_transport_views_;
}

OutflowBank&
LBSProblem::GetOutflowBank()
{
  return outflow_bank_;
}

std::vector<CellOutflowView>&
LBSProblem::GetCellOutflowViews()
{
  return cell_outflow_views_;
}

const std::vector<CellOutflowView>&
LBSProblem::GetCellOutflowViews() const
{
  return cell_outflow_views_;
}

void
LBSProblem::ConfigureOutflowStorage(const bool include_internal_faces)
{
  store_internal_outflows_ = include_internal_faces;
  cell_outflow_views_.clear();
  outflow_bank_ = OutflowBank(*grid_, num_groups_, store_internal_outflows_);
  cell_outflow_views_ = outflow_bank_.GetCellOutflowViews();
  // Only the outflow storage mode changed here. Cross sections, mesh geometry, and the flux/
  // source pinners are untouched, so a full GPU carrier rebuild is unnecessary.
  RebuildOutflowDependentGPUCarriers();
}

const UnknownManager&
LBSProblem::GetUnknownManager() const
{
  return flux_moments_uk_man_;
}

size_t
LBSProblem::GetLocalNodeCount() const
{
  return local_node_count_;
}

std::uint64_t
LBSProblem::GetGlobalNodeCount() const
{
  return global_node_count_;
}

GroupsetBlockedVector&
LBSProblem::GetQMomentsLocal()
{
  return q_moments_local_;
}

const GroupsetBlockedVector&
LBSProblem::GetQMomentsLocal() const
{
  return q_moments_local_;
}

const std::vector<double>&
LBSProblem::GetExtSrcMomentsLocal() const
{
  return ext_src_moments_local_.Get();
}

void
LBSProblem::CheckExtSrcMomentsSize(std::size_t size) const
{
  if (not phi_old_local_.Empty())
    OpenSnLogicalErrorIf(
      size != phi_old_local_.Size(),
      "SetExtSrcMomentsFrom size mismatch. Provided size=" + std::to_string(size) +
        ", expected storage size=" + std::to_string(phi_old_local_.Size()) + ".");
  assert((ext_src_moments_local_.Get().empty() or size == ext_src_moments_local_.Get().size()) &&
         "SetExtSrcMomentsFrom size mismatch.");
}

void
LBSProblem::SetExtSrcMomentsFrom(const std::vector<double>& ext_src_moments)
{
  CheckExtSrcMomentsSize(ext_src_moments.size());
  ext_src_moments_local_.Mutable() = ext_src_moments;
}

void
LBSProblem::SetExtSrcMomentsFrom(std::vector<double>&& ext_src_moments)
{
  CheckExtSrcMomentsSize(ext_src_moments.size());
  ext_src_moments_local_.Mutable() = std::move(ext_src_moments);
}

void
LBSProblem::RequireSourceMoments(const std::optional<std::string>& local_error) const
{
  // Without source moments, no rank-local work sets them up, so an error cannot come from another
  // rank.
  if (not options_.use_src_moments)
  {
    if (local_error)
      throw std::runtime_error(*local_error);
    return;
  }
  // A rank without cells has no moments either; reduce so that every rank reports the error. The
  // same reduction reports a rank-local error.
  const bool provided = ext_src_moments_local_.Get().size() == phi_old_local_.Size() or
                        (ext_src_moments_local_.Get().empty() and SuppliesSourceMoments());
  constexpr int local_failure = 2;
  const int local_state = local_error ? local_failure : (provided ? 0 : 1);
  int state = 0;
  mpi_comm.all_reduce(local_state, state, mpi::op::max<int>());
  if (state == local_failure)
    ThrowLocalErrorOnEveryRank(local_error);
  if (state != 0)
    throw std::invalid_argument(
      GetName() + ": `use_source_moments=True` requires source moments, but none have been "
                  "provided. Load them (e.g. with ReadSourceMoments or "
                  "ReadFluxMomentsAndMakeSourceMoments) before solving.");
}

GroupsetBlockedVector&
LBSProblem::GetPhiOldLocal()
{
  return phi_old_local_;
}

const GroupsetBlockedVector&
LBSProblem::GetPhiOldLocal() const
{
  return phi_old_local_;
}

GroupsetBlockedVector&
LBSProblem::GetPhiNewLocal()
{
  return phi_new_local_;
}

const GroupsetBlockedVector&
LBSProblem::GetPhiNewLocal() const
{
  return phi_new_local_;
}

std::vector<double>&
LBSProblem::GetPrecursorsNewLocal()
{
  return precursor_new_local_;
}

const std::vector<double>&
LBSProblem::GetPrecursorsNewLocal() const
{
  return precursor_new_local_;
}

std::vector<double>&
LBSProblem::GetPrecursorsOldLocal()
{
  return precursor_old_local_;
}

const std::vector<double>&
LBSProblem::GetPrecursorsOldLocal() const
{
  return precursor_old_local_;
}

SetSourceFunction
LBSProblem::GetActiveSetSourceFunction() const
{
  return active_set_source_function_;
}

void
LBSProblem::SetActiveSetSourceFunction(SetSourceFunction source_function)
{
  active_set_source_function_ = std::move(source_function);
}

std::pair<std::uint64_t, std::uint64_t>
LBSProblem::GetNumPhiIterativeUnknowns()
{
  const auto& sdm = *discretization_;
  const auto num_local_phi_dofs = sdm.GetNumLocalDOFs(flux_moments_uk_man_);
  const auto num_global_phi_dofs = sdm.GetNumGlobalDOFs(flux_moments_uk_man_);

  return {num_local_phi_dofs, num_global_phi_dofs};
}

InputParameters
LBSProblem::GetOptionsBlock()
{
  InputParameters params;

  params.AddOptionalParameter("max_mpi_message_size",
                              4194304,
                              "The maximum size in bytes of one sweep MPI message. Larger "
                              "angular-flux transfers are split into messages of at most this "
                              "size.");
  params.AddOptionalParameter(
    "max_mpi_outstanding_sends",
    0,
    "The maximum number of sweep MPI sends that each rank may have posted and not completed in "
    "CPU AAH and CBC sweeps. Further messages wait until earlier ones complete. With CSDA, a psi "
    "message "
    "and its psiE partner are posted together when no other send is outstanding, so a limit of 1 "
    "allows 2 posted sends. Set it below the network "
    "transmit queue size, such as FI_CXI_DEFAULT_TX_SIZE on Slingshot, when MPI runs out of "
    "transmit resources. 0 means no limit.");
  params.AddOptionalParameter(
    "restart_writes_enabled", false, "Flag that controls writing of restart dumps");
  params.AddOptionalParameter("write_delayed_psi_to_restart",
                              true,
                              "Flag that controls writing of delayed angular fluxes to "
                              "steady-state restarts. Time-dependent restarts always include "
                              "them.");
  params.AddOptionalParameter("write_angular_flux_to_restart",
                              true,
                              "Flag that controls writing angular fluxes to steady-state restart "
                              "dumps when `save_angular_flux` is enabled. Time-dependent restarts "
                              "always include them.");
  params.AddOptionalParameter(
    "read_restart_path", "", "Full path for reading restart dumps including file stem.");
  params.AddOptionalParameter(
    "read_initial_condition_path",
    "",
    "Full path for reading restart data as an initial condition, including file stem.");
  params.AddOptionalParameter(
    "write_restart_path", "", "Full path for writing restart dumps including file stem.");
  params.AddOptionalParameter("write_restart_time_interval",
                              0,
                              "Time interval in seconds at which restart data is to be written.");
  params.AddOptionalParameter(
    "use_precursors",
    true,
    "Flag for delayed neutrons. When false, every solve uses prompt neutrons only, even if the "
    "cross sections have delayed-neutron data. When not given, it is true exactly when the "
    "active cross sections have a fissionable material.");
  params.AddOptionalParameter(
    "delayed_neutrons", true, "Alias of use_precursors. Give at most one of the two names.");
  params.AddOptionalParameter("use_source_moments",
                              false,
                              "Flag for ignoring fixed sources and selectively using source "
                              "moments obtained elsewhere.");
  params.AddOptionalParameter(
    "save_angular_flux", false, "Flag indicating whether angular fluxes are to be stored or not.");
  params.AddOptionalParameter(
    "deterministic_sweeps",
    false,
    "Flag for making sweeps bitwise reproducible: the scalar flux moments and outflows are summed "
    "on the host from stored angular fluxes in a fixed angle order, independent of MPI message "
    "timing and GPU thread scheduling. Requires host memory for the angular flux; GPU sweeps also "
    "copy it to the host after every sweep.");
  params.AddOptionalParameter(
    "allow_quadrature_aliasing",
    false,
    "Flag for accepting an angular quadrature that aliases a large part of the anisotropic "
    "scattering source. By default such a quadrature is an error.");
  params.AddOptionalParameter(
    "adjoint", false, "Flag for enabling adjoint mode on Cartesian geometries.");
  params.AddOptionalParameter(
    "verbose_inner_iterations",
    true,
    "Flag to control verbosity of inner iterations, including WGS and AGS iterations.");
  params.AddOptionalParameter(
    "verbose_outer_iterations", true, "Flag to control verbosity of outer iterations.");
  params.AddOptionalParameter("power_default_kappa",
                              3.20435e-11,
                              "Default `kappa` value (Energy released per fission) to use for "
                              "power generation when cross sections do not have `kappa` values. "
                              "Default: 3.20435e-11 Joule (corresponding to 200 MeV per fission).");
  params.AddOptionalParameter(
    "csda_enabled", false, "Enable CSDA charged-particle transport with energy-slope solve.");
  params.AddOptionalParameter(
    "dsa_void_sigma_tr",
    MultiGroupXS::TRANSPORT_XS_TOLERANCE,
    "Transport cross section (1/cm) below which, in magnitude, a group of a material is void for "
    "the diffusion acceleration methods. In such groups they use the largest V/S of the connected "
    "regions of the material instead of 1/(3 sigma_tr). Regions with no faces to another material "
    "or a non-reflecting boundary are skipped, and a material with no other region keeps "
    "1/(3 sigma_tr). CMFD compares the homogenized transport cross section of each coarse cell "
    "with the threshold instead. SMM rejects a void group, and a zero transport cross section "
    "even with 0. With 0, no group is void.");
  params.AddOptionalParameter(
    "field_function_prefix_option",
    "prefix",
    "Select the field function prefix. The default `prefix` uses `field_function_prefix`. "
    "`solver_name` uses the problem name and requires an empty `field_function_prefix`. "
    "Without a prefix, flux fields are named `phi_gXXX_mYY`. The group and moment indices "
    "are zero-padded to at least three and two digits, respectively.");
  params.AddOptionalParameter(
    "field_function_prefix",
    "",
    "Prefix for field function names, empty by default. OpenSn adds an underscore after a "
    "nonempty prefix. For example, the prefix `run` gives `run_phi_g000_m00` for the scalar "
    "flux of group zero.");
  params.ConstrainParameterRange("field_function_prefix_option",
                                 AllowableRangeList::New({"prefix", "solver_name"}));
  params.AddOptionalParameter(
    "fused_aao_sweep",
    false,
    "If true and sweep_type is \"AAH\" on GPU, uses an opt-in scheduler that fuses multiple "
    "angle sets' current level into each kernel launch instead of one launch per angle set. "
    "Falls back to the default all-at-once scheduler when false.");
  params.AddOptionalParameter(
    "fused_aao_lanes",
    8,
    "With fused_aao_sweep, the number of fused runs (each a batch of angle sets on its own GPU "
    "stream) that may be in flight at once on each rank. More lanes let angle sets that become "
    "ready while other runs are in flight, such as those waiting on other ranks, start without "
    "waiting. Ignored unless fused_aao_sweep is true.");
  params.AddOptionalParameter("sweep_setup_threads",
                              0,
                              "Maximum host threads per rank for sweep ordering and FLUDS setup. "
                              "Independent work limits the thread count. "
                              "Zero uses the OpenSn thread count (OPENSN_NUM_THREADS, default 1). "
                              "Larger values are capped at that count.");
  params.AddOptionalParameter(
    "gpu_cbc_sweep_workers",
    8,
    "Number of sweep worker threads on each rank for each groupset of a GPU CBC sweep. The number "
    "of angle sets limits it. Each worker uses its own GPU stream. Should be below the number "
    "of cores bound to each rank. OpenSn ignores it unless sweep_type is \"CBC\" and use_gpus is "
    "true.");

  params.ConstrainParameterRange("max_mpi_message_size", AllowableRangeLowLimit::New(1024));
  params.ConstrainParameterRange("max_mpi_outstanding_sends", AllowableRangeLowLimit::New(0));
  params.ConstrainParameterRange("fused_aao_lanes", AllowableRangeLowLimit::New(1));
  params.ConstrainParameterRange("sweep_setup_threads", AllowableRangeLowLimit::New(0));
  params.ConstrainParameterRange("gpu_cbc_sweep_workers", AllowableRangeLowLimit::New(1));
  params.ConstrainParameterRange("write_restart_time_interval", AllowableRangeLowLimit::New(0));
  params.ConstrainParameterRange(
    "power_default_kappa",
    AllowableRangeLowHighLimit::New(0.0, std::numeric_limits<double>::max(), false));
  params.ConstrainParameterRange(
    "dsa_void_sigma_tr", AllowableRangeLowHighLimit::New(0.0, std::numeric_limits<double>::max()));

  // Set last, so that every option names the block in its errors.
  params.SetErrorOriginScope("LBSProblem options");
  return params;
}

InputParameters
LBSProblem::GetXSMapEntryBlock()
{
  InputParameters params;
  params.AddRequiredParameterArray("block_ids", "Mesh block IDs");
  params.AddRequiredParameter<std::shared_ptr<MultiGroupXS>>("xs", "Cross-section object");
  params.SetErrorOriginScope("LBSProblem xs_map entry");
  return params;
}

void
LBSProblem::ParseOptions(const InputParameters& input)
{
  auto params = LBSProblem::GetOptionsBlock();
  params.AssignParameters(input);
  const auto& params_at_assignment = input.GetParametersAtAssignment();
  const auto& specified_params = params_at_assignment.GetNumParameters() > 0
                                   ? params_at_assignment
                                   : static_cast<const ParameterBlock&>(input);

  // use_precursors and its alias delayed_neutrons
  std::optional<bool> use_precursors;
  std::optional<bool> delayed_neutrons;

  using OptionSetter = std::function<void(const ParameterBlock&)>;
  const std::unordered_map<std::string, OptionSetter> option_setters = {
    {"max_mpi_message_size",
     [this](const ParameterBlock& spec) { options_.max_mpi_message_size = spec.GetValue<int>(); }},
    {"max_mpi_outstanding_sends",
     [this](const ParameterBlock& spec)
     { options_.max_mpi_outstanding_sends = spec.GetValue<int>(); }},
    {"restart_writes_enabled",
     [this](const ParameterBlock& spec)
     { options_.restart.writes_enabled = spec.GetValue<bool>(); }},
    {"write_delayed_psi_to_restart",
     [this](const ParameterBlock& spec)
     { options_.restart.write_delayed_psi = spec.GetValue<bool>(); }},
    {"write_angular_flux_to_restart",
     [this](const ParameterBlock& spec)
     { options_.restart.write_angular_flux = spec.GetValue<bool>(); }},
    {"read_restart_path",
     [this](const ParameterBlock& spec)
     { options_.restart.read_path = BuildRestartPath(spec.GetValue<std::string>()); }},
    {"read_initial_condition_path",
     [this](const ParameterBlock& spec)
     {
       options_.restart.read_initial_condition_path =
         BuildRestartPath(spec.GetValue<std::string>());
     }},
    {"write_restart_path",
     [this](const ParameterBlock& spec)
     { options_.restart.write_path = BuildRestartPath(spec.GetValue<std::string>()); }},
    {"write_restart_time_interval",
     [this](const ParameterBlock& spec)
     { options_.restart.write_time_interval = std::chrono::seconds(spec.GetValue<int>()); }},
    {"use_precursors",
     [&use_precursors](const ParameterBlock& spec) { use_precursors = spec.GetValue<bool>(); }},
    {"delayed_neutrons",
     [&delayed_neutrons](const ParameterBlock& spec) { delayed_neutrons = spec.GetValue<bool>(); }},
    {"use_source_moments",
     [this](const ParameterBlock& spec) { options_.use_src_moments = spec.GetValue<bool>(); }},
    {"save_angular_flux",
     [this](const ParameterBlock& spec) { options_.save_angular_flux = spec.GetValue<bool>(); }},
    {"allow_quadrature_aliasing",
     [this](const ParameterBlock& spec)
     { options_.allow_quadrature_aliasing = spec.GetValue<bool>(); }},
    {"deterministic_sweeps",
     [this](const ParameterBlock& spec) { options_.deterministic_sweeps = spec.GetValue<bool>(); }},
    {"verbose_inner_iterations",
     [this](const ParameterBlock& spec)
     { options_.verbose_inner_iterations = spec.GetValue<bool>(); }},
    {"verbose_outer_iterations",
     [this](const ParameterBlock& spec)
     { options_.verbose_outer_iterations = spec.GetValue<bool>(); }},
    {"power_default_kappa",
     [this](const ParameterBlock& spec)
     { options_.power_default_kappa = spec.GetValue<double>(); }},
    {"csda_enabled",
     [this](const ParameterBlock& spec) { options_.csda_enabled = spec.GetValue<bool>(); }},
    {"dsa_void_sigma_tr",
     [this](const ParameterBlock& spec) { options_.dsa_void_sigma_tr = spec.GetValue<double>(); }},
    {"field_function_prefix_option",
     [this](const ParameterBlock& spec)
     { options_.field_function_prefix_option = spec.GetValue<std::string>(); }},
    {"field_function_prefix",
     [this](const ParameterBlock& spec)
     { options_.field_function_prefix = spec.GetValue<std::string>(); }},
    {"adjoint", [this](const ParameterBlock& spec) { options_.adjoint = spec.GetValue<bool>(); }},
    {"fused_aao_sweep",
     [this](const ParameterBlock& spec) { options_.fused_aao_sweep = spec.GetValue<bool>(); }},
    {"fused_aao_lanes",
     [this](const ParameterBlock& spec)
     { options_.fused_aao_lanes = static_cast<unsigned int>(spec.GetValue<int>()); }},
    {"sweep_setup_threads",
     [this](const ParameterBlock& spec)
     { options_.sweep_setup_threads = static_cast<unsigned int>(spec.GetValue<int>()); }},
    {"gpu_cbc_sweep_workers",
     [this](const ParameterBlock& spec)
     { options_.gpu_cbc_sweep_workers = static_cast<unsigned int>(spec.GetValue<int>()); }},
  };

  for (const auto& spec : specified_params.GetParameters())
  {
    const auto setter_it = option_setters.find(spec.GetName());
    if (setter_it != option_setters.end())
      setter_it->second(spec);
  }

  // Without assigned options the block holds every default, so whether a name was given is taken
  // from the assignment.
  const bool delayed_neutrons_given = params_at_assignment.Has("delayed_neutrons");
  const bool use_precursors_given = params_at_assignment.Has("use_precursors");
  OpenSnInvalidArgumentIf(use_precursors_given and delayed_neutrons_given,
                          "options.use_precursors and options.delayed_neutrons are the same "
                          "option. Give only one of them.");
  // An option that is not given keeps its current value: at construction the default, which
  // InitializeMaterials replaces with whether the cross sections have a fissionable material.
  if (delayed_neutrons_given)
    options_.use_precursors = delayed_neutrons.value_or(options_.use_precursors);
  else if (use_precursors_given)
    options_.use_precursors = use_precursors.value_or(options_.use_precursors);
  if (delayed_neutrons_given or use_precursors_given)
    options_.use_precursors_given = true;
}

std::filesystem::path
LBSProblem::BuildRestartPath(const std::string& path_stem)
{
  if (path_stem.empty())
    return {};

  auto path = std::filesystem::path(path_stem);
  path += std::to_string(opensn::mpi_comm.rank()) + ".restart.h5";
  return path;
}

RestartLayoutStatus
LBSProblem::CheckRestartLayout(hid_t /*file_id*/, const LBSGroupset& /*gs*/) const
{
  return RestartLayoutStatus::NO_DATA;
}

bool
LBSProblem::ReadProblemRestartData(hid_t /*file_id*/,
                                   bool /*allow_transient_initialization_from_steady*/,
                                   bool /*repartitioned*/,
                                   std::optional<bool> /*layout*/)
{
  return true;
}

bool
LBSProblem::WriteProblemRestartData(hid_t /*file_id*/) const
{
  return true;
}

void
LBSProblem::BuildRuntime()
{
  CaliperPhaseScope cali_setup_phase("Setup", CaliperSetupPhaseDepth());

  // Validate the configuration given at construction before building any runtime data.
  ValidateConfiguration();

  InitializeMaterials();

  if (options_.restart.writes_enabled)
  {
    const auto dir = options_.restart.write_path.parent_path();

    // Rank 0 creates the restart directory if necessary; all ranks then report the outcome. If dir
    // is empty, the write path resolves relative to the working directory.
    int local_failed = 0;
    if ((not dir.empty()) and opensn::mpi_comm.rank() == 0)
    {
      std::error_code error;
      if (not std::filesystem::exists(dir, error))
        std::filesystem::create_directories(dir, error);
      local_failed = (error or not std::filesystem::is_directory(dir, error)) ? 1 : 0;
    }
    int failed = 0;
    opensn::mpi_comm.all_reduce(local_failed, failed, mpi::op::max<int>());
    if (failed != 0)
      throw std::invalid_argument(GetName() + ": could not create the restart directory " +
                                  dir.string() + ", or it exists and is not a directory.");
    options_.restart.MarkWriteComplete();
  }

  PrintSimHeader();
  mpi_comm.barrier();

  InitializeRuntimeCore();
  InitializeSources();
  BuildRuntimeData();

  // Some rules need built data, e.g. the location of point sources in the mesh.
  ValidateConfiguration();
  built_ = true;
}

void
LBSProblem::InitializeRuntimeCore()
{
  CaliperPhaseScope cali_setup_phase("Setup", CaliperSetupPhaseDepth());

  InitializeSpatialDiscretization();
  InitializeParrays();
  InitializeBoundaries();
  InitializeGPUExtras();
}

void
LBSProblem::ValidateConfiguration() const
{
  std::vector<std::string> errors;
  CheckConfigurationErrors(errors);

  // The materials are rank-local objects, so a reload can make the configuration invalid on some
  // ranks only. Every rank throws the error of the lowest failing rank, which is named if other
  // ranks found none, so that no rank goes on to a collective alone.
  const auto local_error = CaptureError([&] { ThrowConfigurationErrors(GetName(), errors); });
  int num_failed = local_error.empty() ? 0 : 1;
  mpi_comm.all_reduce(num_failed, mpi::op::sum<int>());
  if (num_failed == 0)
    return;
  if (const auto failure = FindFirstRankError(mpi_comm, local_error))
    throw std::invalid_argument(num_failed < mpi_comm.size() ? DescribeRankError(*failure)
                                                             : failure->second);
}

void
ThrowConfigurationErrors(const std::string& name, const std::vector<std::string>& errors)
{
  if (errors.empty())
    return;

  // Thrown directly: the message names the problem or solver, which is the useful context.
  if (errors.size() == 1)
    throw std::invalid_argument(name + ": " + errors.front());

  std::string message = name + ": invalid configuration:";
  for (const auto& error : errors)
    message += "\n  - " + error;
  throw std::invalid_argument(message);
}

namespace
{

/**
 * Compares this rank's particle-species map with that of rank 0. Returns on every rank the
 * difference found by the lowest rank whose map differs, or nullopt on every rank if the map is
 * the same everywhere. Collective.
 */
std::optional<std::string>
CompareParticleTypesWithRankZero(const std::vector<ParticleType>& particle_types)
{
  std::vector<int> root_types(particle_types.size());
  std::transform(particle_types.begin(),
                 particle_types.end(),
                 root_types.begin(),
                 [](const ParticleType type) { return static_cast<int>(type); });
  BroadcastVector(mpi_comm, root_types, 0);

  const auto describe = [](const ParticleType type)
  {
    return type == ParticleType::UNKNOWN ? std::string("no species")
                                         : "the species " + ParticleTypeName(type);
  };
  const auto error = CaptureError(
    [&]
    {
      if (particle_types.size() != root_types.size())
        throw std::invalid_argument("the problem has " + std::to_string(particle_types.size()) +
                                    " groups on this rank but " +
                                    std::to_string(root_types.size()) + " on rank 0.");
      for (size_t g = 0; g < particle_types.size(); ++g)
        if (const auto root_type = static_cast<ParticleType>(root_types[g]);
            particle_types[g] != root_type)
          throw std::invalid_argument("the materials give group " + std::to_string(g) + " " +
                                      describe(particle_types[g]) + " on this rank but " +
                                      describe(root_type) +
                                      " on rank 0. Every rank must load the same cross sections.");
    });
  const auto failure = FindFirstRankError(mpi_comm, error);
  return failure ? std::optional(DescribeRankError(*failure)) : std::nullopt;
}

} // namespace

void
LBSProblem::CheckConfigurationErrors(std::vector<std::string>& errors) const
{
#ifdef __OPENSN_WITH_GPU__
  // GPU visibility is rank-local; reduce it so every rank reports the same error. Collective.
  const int local_missing_gpu = (use_gpus_ and not HasCapableDevices()) ? 1 : 0;
  if (local_missing_gpu != 0)
    log.LogAllWarning() << GetName() << ": GPU support was requested, but no GPU is visible on "
                        << "rank " << mpi_comm.rank();
  int missing_gpu = 0;
  mpi_comm.all_reduce(local_missing_gpu, missing_gpu, mpi::op::max<int>());
  if (missing_gpu != 0)
    errors.emplace_back("GPU support was requested, but no GPU was detected on at least one rank.");
#else
  if (use_gpus_)
    errors.emplace_back("GPU support was requested, but OpenSn was built without GPU support.");
#endif

  if (geometry_type_ == GeometryType::INVALID)
    errors.emplace_back("Invalid geometry type.");

  // Groups and groupsets: the groupsets must partition the groups consecutively.
  if (num_groups_ == 0)
    errors.emplace_back("Number of groups must be > 0.");
  if (groupsets_.empty())
    errors.emplace_back("At least one groupset must be specified.");
  else if (groupsets_.front().first_group != 0)
    errors.emplace_back("Groupset " + std::to_string(groupsets_.front().id) + " starts at group " +
                        std::to_string(groupsets_.front().first_group) +
                        ", but the first groupset must start at group 0.");
  for (size_t gs = 0; gs < groupsets_.size(); ++gs)
  {
    const auto& groupset = groupsets_[gs];
    if (groupset.last_group >= num_groups_)
      errors.emplace_back("Groupset " + std::to_string(groupset.id) + " has last group " +
                          std::to_string(groupset.last_group) + ", but the problem only has " +
                          std::to_string(num_groups_) + " groups.");
    if (gs > 0 and groupset.first_group != groupsets_[gs - 1].last_group + 1)
      errors.emplace_back("Groupset " + std::to_string(groupset.id) + " starts at group " +
                          std::to_string(groupset.first_group) + ", but it should start at group " +
                          std::to_string(groupsets_[gs - 1].last_group + 1) +
                          " to be consecutive with groupset " +
                          std::to_string(groupsets_[gs - 1].id) + ".");
  }
  if (not groupsets_.empty() and num_groups_ > 0 and groupsets_.back().last_group < num_groups_ - 1)
    errors.emplace_back("Groupset " + std::to_string(groupsets_.back().id) + " ends at group " +
                        std::to_string(groupsets_.back().last_group) +
                        ", but the last groupset must end at group " +
                        std::to_string(num_groups_ - 1) + ".");

  // Options
  const auto& restart = options_.restart;
  if (restart.write_time_interval > std::chrono::seconds(0) and not restart.writes_enabled)
    errors.emplace_back("`write_restart_time_interval>0` requires `restart_writes_enabled=true`.");
  if (restart.write_time_interval > std::chrono::seconds(0) and
      restart.write_time_interval < std::chrono::seconds(30))
    errors.emplace_back(
      "`write_restart_time_interval` must be 0 (disabled) or at least 30 seconds.");
  if (restart.writes_enabled and restart.write_path.empty())
    errors.emplace_back("`restart_writes_enabled=true` requires a non-empty `write_restart_path`.");
  if (not restart.read_path.empty() and not restart.read_initial_condition_path.empty())
    errors.emplace_back("`read_restart_path` and `read_initial_condition_path` are alternatives; "
                        "set only one.");
  if (not options_.field_function_prefix.empty() and
      options_.field_function_prefix_option != "prefix")
    errors.emplace_back("non-empty `field_function_prefix` requires "
                        "`field_function_prefix_option=\"prefix\"`.");

  // Cross sections. Count only owned cells before the reduction: including ghost copies would
  // count the same global cell once on its owner and again on every rank that ghosts it.
  const auto& xs_map = block_id_to_xs_map_;
  const auto has_xs = [&xs_map](unsigned int block_id)
  { return block_id != std::numeric_limits<unsigned int>::max() and xs_map.contains(block_id); };
  std::uint64_t local_cells_without_xs = 0;
  for (const auto& cell : grid_->GetLocalCells())
    local_cells_without_xs += has_xs(cell->block_id) ? 0 : 1;
  std::uint64_t cells_without_xs = 0;
  mpi_comm.all_reduce(local_cells_without_xs, cells_without_xs, mpi::op::sum<std::uint64_t>());
  if (cells_without_xs > 0)
    errors.emplace_back(std::to_string(cells_without_xs) +
                        " cells encountered with an invalid material id.");

  bool has_fewer_groups = false;
  for (const auto& [block_id, xs] : xs_map)
    if (xs->GetNumGroups() < num_groups_)
    {
      has_fewer_groups = true;
      errors.emplace_back("Cross-sections for block \"" + std::to_string(block_id) +
                          "\" have fewer groups (" + std::to_string(xs->GetNumGroups()) +
                          ") than the simulation (" + std::to_string(num_groups_) +
                          "). Cross-sections must have at least as many groups as the simulation.");
    }
  mpi_comm.all_reduce(has_fewer_groups, mpi::op::logical_or<bool>());

  // Every material must agree on the particle species of each simulated group. If a material has
  // fewer groups than the simulation on any rank, which is refused above, no rank resolves them.
  // The materials are rank-local objects, so a reload can make them disagree on some ranks only:
  // the check is made on each rank without MPI calls, and a failure on any rank is reported on
  // every rank, with the error of the lowest failing rank, so that every rank reaches the same
  // verdict.
  std::vector<ParticleType> particle_types(num_groups_, ParticleType::UNKNOWN);
  std::optional<std::string> species_error;
  if (not has_fewer_groups)
    species_error = CaptureLocalError(
      [&]
      {
        particle_types = ResolveParticleTypes(xs_map, num_groups_);
        CheckUntypedMaterials(xs_map, particle_types);
      });
  bool species_failed = species_error.has_value();
  mpi_comm.all_reduce(species_failed, mpi::op::logical_or<bool>());
  if (species_failed)
  {
    try
    {
      ThrowLocalErrorOnEveryRank<std::invalid_argument>(species_error);
    }
    catch (const std::invalid_argument& error)
    {
      errors.emplace_back(error.what());
    }
  }
  // The map must also be the same on every rank, which it is not if the ranks loaded different
  // files: the particle balance reduces one set of rates per species.
  else if (const auto mismatch = CompareParticleTypesWithRankZero(particle_types))
    errors.push_back(*mismatch);

  // The groups of a library beyond num_groups are not transported, so their flux is zero. That is
  // exact, in forward and adjoint mode, only if no omitted group scatters or produces particles
  // into a simulated group.
  for (const auto& [block_id, xs] : xs_map)
  {
    if (xs->GetNumGroups() <= num_groups_)
      continue;
    const auto coupling = [&]() -> std::optional<std::pair<unsigned int, unsigned int>>
    {
      for (const auto& matrix : xs->GetTransferMatrices(false))
        for (unsigned int g = 0; g < num_groups_; ++g)
          for (const auto& [_, gp, value] : matrix.Row(g))
            if (gp >= num_groups_ and value != 0.0)
              return std::make_pair(gp, g);
      if (xs->IsFissionable())
      {
        const auto& production = xs->GetProductionMatrix(false);
        for (unsigned int g = 0; g < num_groups_; ++g)
          for (unsigned int gp = num_groups_; gp < xs->GetNumGroups(); ++gp)
            if ((g < production.size() and gp < production[g].size() and
                 production[g][gp] != 0.0) or
                ComputeDelayedFissionProduction(*xs, g, gp) != 0.0)
              return std::make_pair(gp, g);
      }
      return std::nullopt;
    }();
    if (coupling)
      errors.emplace_back(
        "Cross-sections for block \"" + std::to_string(block_id) +
        "\" transfer particles from group " + std::to_string(coupling->first) +
        ", which the simulation omits, into simulated group " + std::to_string(coupling->second) +
        ". The simulation transports groups 0 to " + std::to_string(num_groups_ - 1) +
        ", so no omitted group may scatter or produce particles into these groups.");
  }

  // Cross sections that provide energy bounds must agree on the boundaries between the simulated
  // groups. The top of group 0 and the bottom of the last simulated group are range cutoffs, which
  // libraries set differently for the same group structure (for example 20 MeV or 19.6403 MeV), so
  // they are not compared. Bounds are optional, so cross sections without them are not compared.
  // Comparing the smallest and largest bound across materials makes the result independent of
  // block order. For nonnegative energies, these extremes match if and only if every pair of
  // materials matches.
  struct Extent
  {
    double min = 0.0, max = 0.0;
    unsigned int min_block = 0, max_block = 0;
  };
  const auto Extend = [](Extent& extent, double value, unsigned int block_id, bool first)
  {
    if (first or value < extent.min)
    {
      extent.min = value;
      extent.min_block = block_id;
    }
    if (first or value > extent.max)
    {
      extent.max = value;
      extent.max_block = block_id;
    }
  };
  for (unsigned int g = 0; g < num_groups_; ++g)
  {
    Extent upper, lower;
    bool first = true;
    for (const auto& [block_id, xs] : xs_map)
    {
      if (xs->GetNumGroups() < num_groups_ or not xs->HasEnergyGroupBounds())
        continue;
      const auto [upper_bound, lower_bound] = xs->GetEnergyGroupBounds(g);
      if (g > 0)
        Extend(upper, upper_bound, block_id, first);
      if (g + 1 < num_groups_)
        Extend(lower, lower_bound, block_id, first);
      first = false;
    }
    if (first or
        MultiGroupXS::EnergyGroupBoundsMatch({upper.min, lower.min}, {upper.max, lower.max}))
      continue;
    const bool upper_differs =
      not MultiGroupXS::EnergyGroupBoundsMatch({upper.min, 0.0}, {upper.max, 0.0});
    const auto& extent = upper_differs ? upper : lower;
    errors.emplace_back("Cross-sections for blocks \"" + std::to_string(extent.min_block) +
                        "\" and \"" + std::to_string(extent.max_block) +
                        "\" have different energy bounds for group " + std::to_string(g) +
                        ". Cross-sections that provide energy bounds must share the group "
                        "structure of the simulated groups.");
    break;
  }

  // With precursors, delayed-neutron data on one fissionable material requires it on all of them.
  const bool has_fissionable_precursors = std::any_of(
    xs_map.begin(),
    xs_map.end(),
    [](const auto& entry)
    { return entry.second->IsFissionable() and not entry.second->GetPrecursors().empty(); });
  // Without a given value, use_precursors is true for any map with a fissionable material.
  const bool precursors_requested = options_.use_precursors or not options_.use_precursors_given;
  if (precursors_requested and has_fissionable_precursors)
    for (const auto& [block_id, xs] : xs_map)
      if (xs->IsFissionable() and xs->GetPrecursors().empty())
        errors.emplace_back(
          "incompatible cross-section data for material id " + std::to_string(block_id) +
          ". When options.use_precursors=true and delayed-neutron precursor data is present for "
          "one fissionable material, it must be present for all fissionable materials.");

  if (options_.adjoint)
  {
    if (grid_->GetCoordinateSystem() != CoordinateSystemType::CARTESIAN)
      errors.emplace_back("Adjoint calculations are supported only for Cartesian geometry.");

    // The adjoint is solved with transposed cross sections and the forward M2D/D2M operators.
    // That is the exact discrete adjoint only when G = W M2D^T diag(w) M2D commutes with the
    // scattering operator, which does not hold in general for Galerkin operators.
    for (const auto& groupset : groupsets_)
    {
      if (groupset.quadrature and groupset.quadrature->GetOperatorConstructionMethod() !=
                                    OperatorConstructionMethod::STANDARD)
        errors.emplace_back("Adjoint calculations are not supported with Galerkin quadrature "
                            "operators (groupset " +
                            std::to_string(groupset.id) + "). Use operator_method='standard'.");

      if (not groupset.quadrature)
        continue;
      try
      {
        groupset.quadrature->MapOppositeDirections();
      }
      catch (const std::exception& error)
      {
        errors.emplace_back("Adjoint calculations require an equal-weight opposite direction for "
                            "every quadrature direction (groupset " +
                            std::to_string(groupset.id) + "): " + error.what());
      }
    }

    if (IsTimeDependent())
      errors.emplace_back("Time-dependent adjoint problems are not supported.");
  }
}

void
LBSProblem::InitializeSources()
{
  // Initialize point sources
  for (auto& point_source : point_sources_)
    point_source->Initialize(*this);

  // Initialize volumetric sources
  for (auto& volumetric_source : volumetric_sources_)
    volumetric_source->Initialize(*this);
}

void
LBSProblem::PrintSimHeader()
{
  if (opensn::mpi_comm.rank() == 0)
  {
    std::stringstream outstr;
    outstr << "\n"
           << "Initializing " << GetName() << "\n\n"
           << "Scattering order    : " << scattering_order_ << "\n"
           << "Number of moments   : " << num_moments_ << "\n"
           << "Number of groups    : " << num_groups_ << "\n"
           << "Number of groupsets : " << groupsets_.size() << "\n\n";

    for (const auto& groupset : groupsets_)
    {
      outstr << "***** Groupset " << groupset.id << " *****\n"
             << "Groups:\n";
      const auto n_gs_groups = groupset.GetNumGroups();
      constexpr int groups_per_line = 12;
      for (size_t i = 0; i < n_gs_groups; ++i)
      {
        outstr << std::setw(5) << groupset.first_group + i << ' ';
        if ((i + 1) % groups_per_line == 0)
          outstr << '\n';
      }
      if (n_gs_groups > 0 && n_gs_groups % groups_per_line != 0)
        outstr << '\n';
    }

    log.Log() << outstr.str() << '\n';
  }
}

void
LBSProblem::InitializeSources(const InputParameters& params)
{
  if (params.Has("volumetric_sources"))
  {
    const auto& vol_srcs = params.GetParam("volumetric_sources");
    vol_srcs.RequireBlockTypeIs(ParameterBlockType::ARRAY);
    for (const auto& src : vol_srcs)
      volumetric_sources_.push_back(src.GetValue<std::shared_ptr<VolumetricSource>>());
  }

  if (params.Has("point_sources"))
  {
    const auto& pt_srcs = params.GetParam("point_sources");
    pt_srcs.RequireBlockTypeIs(ParameterBlockType::ARRAY);
    for (const auto& src : pt_srcs)
      point_sources_.push_back(src.GetValue<std::shared_ptr<PointSource>>());
  }
}

void
LBSProblem::InitializeGroupsets(const InputParameters& params)
{
  const auto& groupsets_array = params.GetParam("groupsets");
  const size_t num_gs = groupsets_array.GetNumParameters();
  for (size_t gs = 0; gs < num_gs; ++gs)
  {
    const auto& groupset_params = groupsets_array.GetParam(gs);
    InputParameters gs_input_params = LBSGroupset::GetInputParameters();
    gs_input_params.SetObjectType("LBSProblem groupset");
    gs_input_params.AssignParameters(groupset_params);
    groupsets_.emplace_back(gs_input_params, gs, *this);
  }
}

void
LBSProblem::InitializeXSMap(const InputParameters& params)
{
  // Build XS map
  const auto& xs_array = params.GetParam("xs_map");
  const size_t num_xs = xs_array.GetNumParameters();
  for (size_t i = 0; i < num_xs; ++i)
  {
    const auto& item_params = xs_array.GetParam(i);
    InputParameters xs_entry_pars = GetXSMapEntryBlock();
    xs_entry_pars.AssignParameters(item_params);

    const auto& block_ids_param = xs_entry_pars.GetParam("block_ids");
    block_ids_param.RequireBlockTypeIs(ParameterBlockType::ARRAY);
    const auto& block_ids = block_ids_param.GetVectorValue<unsigned int>();
    auto xs = xs_entry_pars.GetSharedPtrParam<MultiGroupXS>("xs");
    for (const auto& block_id : block_ids)
      block_id_to_xs_map_[block_id] = xs;
  }
}

std::vector<ParticleType>
LBSProblem::ResolveParticleTypes(const BlockID2XSMap& xs_map, const unsigned int num_groups)
{
  std::vector<ParticleType> resolved(num_groups, ParticleType::UNKNOWN);
  std::vector<unsigned int> resolving_block(num_groups, 0);
  for (const auto& [block_id, xs] : xs_map)
  {
    const auto& types = xs->GetParticleTypes();
    if (std::all_of(types.begin(),
                    types.end(),
                    [](const ParticleType type) { return type == ParticleType::UNKNOWN; }))
      continue;
    if (types.size() < num_groups)
      throw std::invalid_argument(
        "Material on block " + std::to_string(block_id) +
        ": particle types are incompatible with the configured number of groups (" +
        std::to_string(types.size()) + " entries for " + std::to_string(num_groups) + " groups).");

    // Only the simulated groups, the first num_groups, are resolved. The groups of a material
    // beyond them are not simulated.
    for (unsigned int g = 0; g < num_groups; ++g)
    {
      if (types[g] == ParticleType::UNKNOWN)
        continue;
      if (resolved[g] == ParticleType::UNKNOWN)
      {
        resolved[g] = types[g];
        resolving_block[g] = block_id;
      }
      else if (resolved[g] != types[g])
        throw std::invalid_argument(
          "Materials assign conflicting particle species to group " + std::to_string(g) + ": " +
          ParticleTypeName(resolved[g]) + " on block " + std::to_string(resolving_block[g]) +
          " and " + ParticleTypeName(types[g]) + " on block " + std::to_string(block_id) + ".");
    }
  }
  return resolved;
}

void
LBSProblem::CheckParticleTypesCurrent() const
{
  // The materials are rank-local objects, so a reload can change them on some ranks only. A
  // failure on any rank is raised on every rank, so that none is left waiting in the collective
  // that follows the check.
  RunWithCollectiveErrors<std::invalid_argument>(
    [&]
    {
      const std::string hint = " Re-initialize the problem (for example by setting its "
                               "cross-section map again) after changing a material's particle "
                               "types.";
      // The map is built with the materials (see InitializeMaterials); a problem whose materials
      // are not initialized yet has none.
      if (particle_types_.size() != num_groups_)
        throw std::invalid_argument(GetName() + ": the particle species map has " +
                                    std::to_string(particle_types_.size()) + " entries for " +
                                    std::to_string(num_groups_) +
                                    " groups; the map is built when the problem's materials are "
                                    "initialized.");
      std::vector<ParticleType> current;
      try
      {
        current = ResolveParticleTypes(block_id_to_xs_map_, num_groups_);
      }
      catch (const std::invalid_argument& error)
      {
        throw std::invalid_argument(GetName() +
                                    ": the particle species of the materials changed after the "
                                    "problem was initialized and no longer resolve: " +
                                    error.what() + hint);
      }
      // Both maps have one entry per group: ResolveParticleTypes returns num_groups_ entries.
      for (size_t g = 0; g < current.size(); ++g)
        if (current[g] != particle_types_[g])
          throw std::invalid_argument(
            GetName() + ": the particle species of group " + std::to_string(g) + " changed from " +
            ParticleTypeName(particle_types_[g]) + " to " + ParticleTypeName(current[g]) +
            " after the problem was initialized." + hint);
      // A reload that keeps the map can still leave a material without particle types, which then
      // takes the species of the problem. It is held to the rules of the configuration check.
      try
      {
        CheckUntypedMaterials(block_id_to_xs_map_, current);
      }
      catch (const std::invalid_argument& error)
      {
        throw std::invalid_argument(
          GetName() + ": the materials changed after the problem was initialized: " + error.what() +
          hint);
      }
    });
}

void
LBSProblem::CheckUntypedMaterials(const BlockID2XSMap& xs_map,
                                  const std::vector<ParticleType>& particle_types)
{
  const auto is_unknown = [](const ParticleType type) { return type == ParticleType::UNKNOWN; };
  if (std::all_of(particle_types.begin(), particle_types.end(), is_unknown))
    return;

  const auto num_groups = particle_types.size();
  for (const auto& [block_id, xs] : xs_map)
  {
    const auto& types = xs->GetParticleTypes();
    if (not std::all_of(types.begin(), types.end(), is_unknown))
      continue;

    // The material takes the species of the problem, so its fission data must vanish outside the
    // neutron groups, as those of a material with particle types.
    try
    {
      xs->CheckFissionData(particle_types);
    }
    catch (const std::invalid_argument& error)
    {
      throw std::invalid_argument(
        "Material on block " + std::to_string(block_id) +
        " has no particle types and takes the species of the problem: " + error.what());
    }

    const auto& transfer_matrices = xs->GetTransferMatrices(false);
    if (transfer_matrices.empty())
      continue;

    // The first crossing transfer in (from-group, to-group) order.
    const auto& S0 = transfer_matrices.front();
    bool found = false;
    size_t first_from = 0, first_to = 0;
    for (size_t g_to = 0; g_to < std::min(num_groups, S0.rowI_indices.size()); ++g_to)
      for (size_t k = 0; k < S0.rowI_indices[g_to].size(); ++k)
      {
        const size_t g_from = S0.rowI_indices[g_to][k];
        if (g_from >= num_groups or S0.rowI_values[g_to][k] == 0.0 or
            particle_types[g_from] == particle_types[g_to])
          continue;
        if (not found or g_from < first_from or (g_from == first_from and g_to < first_to))
        {
          found = true;
          first_from = g_from;
          first_to = g_to;
        }
      }
    if (found)
      throw std::invalid_argument("Material on block " + std::to_string(block_id) +
                                  " has no particle types but transfers between " +
                                  ParticleTypeName(particle_types[first_from]) + " and " +
                                  ParticleTypeName(particle_types[first_to]) +
                                  " groups (from group " + std::to_string(first_from) +
                                  " to group " + std::to_string(first_to) + "); label it.");
  }
}

void
LBSProblem::InitializeMaterials()
{
  CaliperPhaseScope cali_setup_phase("Setup", CaliperSetupPhaseDepth());
  CALI_CXX_MARK_SCOPE("Materials");

  log.Log0Verbose1() << "Initializing Materials";

  // The cross-section map has been validated (see CheckConfigurationErrors). The problem passes its
  // own mode to the cross-section getters, so problems that share cross sections can run in
  // different modes. In adjoint mode the cross sections are set to adjoint mode, which builds their
  // transposes and keeps them current when they are scaled. A forward problem leaves that setting
  // alone, because another problem may be using the transposes.
  if (options_.adjoint)
    for (const auto& [blk_id, mat] : block_id_to_xs_map_)
      mat->SetAdjointMode(true);

  // The particle species of the groups. The map has been validated with the materials and is the
  // same on every rank (see CheckConfigurationErrors).
  particle_types_ = ResolveParticleTypes(block_id_to_xs_map_, num_groups_);

  // Initialize precursor properties
  num_precursors_ = 0;
  max_precursors_per_material_ = 0;
  for (const auto& mat_id_xs : block_id_to_xs_map_)
  {
    const auto& xs = mat_id_xs.second;
    if (xs->IsFissionable())
    {
      num_precursors_ += xs->GetPrecursors().size();
      max_precursors_per_material_ = std::max(static_cast<unsigned int>(xs->GetPrecursors().size()),
                                              max_precursors_per_material_);
    }
  }

  const bool has_fissionable_material =
    std::any_of(block_id_to_xs_map_.begin(),
                block_id_to_xs_map_.end(),
                [](const auto& mat_id_xs) { return mat_id_xs.second->IsFissionable(); });

  // Unless the user gave it, precursor treatment follows whether a material can fission. Without
  // fissionable material it has no effect, so this changes no result.
  if (not options_.use_precursors_given)
    options_.use_precursors = has_fissionable_material;

  const bool has_any_precursor_data =
    std::any_of(block_id_to_xs_map_.begin(),
                block_id_to_xs_map_.end(),
                [](const auto& mat_id_xs)
                {
                  const auto& xs = mat_id_xs.second;
                  return xs->IsFissionable() and not xs->GetPrecursors().empty();
                });

  if (options_.use_precursors and has_fissionable_material and not has_any_precursor_data)
  {
    log.Log0Warning() << GetName()
                      << ": options.use_precursors is enabled, but no precursor data was found "
                         "in the active cross-section map. Running without delayed-neutron "
                         "precursor coupling.";
  }

  // Update transport views if available
  if (grid_->GetLocalCellCount() == cell_transport_views_.size())
    for (const auto& cell : grid_->GetLocalCells())
    {
      const auto& xs_ptr = block_id_to_xs_map_[cell->block_id];
      auto& transport_view = cell_transport_views_[cell->local_id];
      transport_view.ReassignXS(*xs_ptr);
    }

  mpi_comm.barrier();
}

void
LBSProblem::InitializeSpatialDiscretization()
{
  CALI_CXX_MARK_SCOPE("SpatialDiscretization");

  OpenSnLogicalErrorIf(not discretization_,
                       GetName() + ": Missing spatial discretization. Construct the problem "
                                   "through its factory Create(...) entry point.");
  log.Log() << "Initializing spatial discretization metadata\n";

  ComputeUnitIntegrals();
}

void
LBSProblem::ComputeUnitIntegrals()
{
  CALI_CXX_MARK_SCOPE("UnitIntegrals");

  log.Log() << "Computing unit integrals\n";
  const auto& sdm = *discretization_;

  const size_t num_local_cells = grid_->GetLocalCellCount();
  unit_cell_matrices_.resize(num_local_cells);

  for (const auto& cell : grid_->GetLocalCells())
  {
    unit_cell_matrices_[cell->local_id] =
      ComputeUnitCellIntegrals(sdm, *cell, grid_->GetCoordinateSystem());
  }

  const auto ghost_ids = grid_->GetGhostGlobalIDs();
  for (auto ghost_id : ghost_ids)
    unit_ghost_cell_matrices_[ghost_id] =
      ComputeUnitCellIntegrals(sdm, grid_->GetGlobalCell(ghost_id), grid_->GetCoordinateSystem());

  // Assessing global unit cell matrix storage
  std::array<size_t, 2> num_local_ucms = {unit_cell_matrices_.size(),
                                          unit_ghost_cell_matrices_.size()};
  std::array<size_t, 2> num_global_ucms = {0, 0};

  mpi_comm.all_reduce(num_local_ucms.data(), 2, num_global_ucms.data(), mpi::op::sum<size_t>());

  opensn::mpi_comm.barrier();
  log.Log() << "Ghost cell unit cell-matrix ratio: "
            << static_cast<double>(num_global_ucms[1]) * 100 /
                 static_cast<double>(num_global_ucms[0])
            << "%";
  log.Log() << "Cell matrices computed";
}

void
LBSProblem::InitializeParrays()
{
  CALI_CXX_MARK_SCOPE("ParallelArrays");

  log.Log() << "Initializing parallel arrays (G=" << num_groups_ << ", M=" << num_moments_ << ")";

  // Initialize unknown
  // structure
  flux_moments_uk_man_.unknowns.clear();
  for (unsigned int m = 0; m < num_moments_; ++m)
  {
    flux_moments_uk_man_.AddUnknown(UnknownType::VECTOR_N, num_groups_);
    flux_moments_uk_man_.unknowns.back().name = "m" + std::to_string(m);
  }

  // Compute local # of dof
  local_node_count_ = discretization_->GetNumLocalNodes();
  global_node_count_ = discretization_->GetNumGlobalNodes();

  std::vector<FluxMomentLayout::GroupRange> groupset_ranges;
  groupset_ranges.reserve(groupsets_.size());
  for (const auto& groupset : groupsets_)
    groupset_ranges.push_back({groupset.first_group, groupset.GetNumGroups()});
  flux_moment_layout_ =
    FluxMomentLayout(local_node_count_, num_moments_, num_groups_, groupset_ranges);

  // Compute num of unknowns
  size_t local_unknown_count = flux_moment_layout_.GetNumLocalDOFs();
  log.LogAllVerbose1() << "LBS Number of phi unknowns: " << local_unknown_count;

  // Size local vectors
  const auto block_sizes = flux_moment_layout_.GetBlockSizes();
  q_moments_local_.Resize(block_sizes);
  phi_old_local_.Resize(block_sizes);
  phi_new_local_.Resize(block_sizes);

  // Setup precursor vector
  if (options_.use_precursors)
  {
    // Precursors are stored per spatial node, like the scalar flux: index node * J + j.
    size_t num_precursor_dofs = local_node_count_ * max_precursors_per_material_;
    precursor_new_local_.assign(num_precursor_dofs, 0.0);
    precursor_old_local_.assign(num_precursor_dofs, 0.0);
  }

  // Initialize cell transport metadata and outflow tallies.
  std::uint64_t node_counter = 0; // Local node index of each cell's first node
  min_cell_dof_count_ = std::numeric_limits<unsigned int>::max();
  max_cell_dof_count_ = 0;
  cell_transport_views_.clear();
  cell_transport_views_.reserve(grid_->GetLocalCellCount());
  for (const auto& cell : grid_->GetLocalCells())
  {
    size_t num_nodes = discretization_->GetCellNumNodes(*cell);

    // compute cell volumes
    double cell_volume = 0.0;
    const auto& IntV_shapeI = unit_cell_matrices_[cell->local_id].intV_shapeI;
    for (size_t i = 0; i < num_nodes; ++i)
      cell_volume += IntV_shapeI(i);

    const size_t num_faces = cell->faces.size();
    std::vector<bool> face_local_flags(num_faces, true);
    std::vector<int> face_locality(num_faces, opensn::mpi_comm.rank());
    std::vector<const Cell*> neighbor_cell_ptrs(num_faces, nullptr);
    int f = 0;
    for (auto& face : cell->faces)
    {
      if (not face.has_neighbor)
      {
        face_local_flags[f] = false;
        face_locality[f] = -1;
      } // if bndry
      else
      {
        const int neighbor_partition = face.GetNeighborPartitionID(grid_.get());
        face_local_flags[f] = (neighbor_partition == opensn::mpi_comm.rank());
        face_locality[f] = neighbor_partition;
        neighbor_cell_ptrs[f] = &grid_->GetGlobalCell(face.neighbor_id);
      }

      ++f;
    }

    // The flux-moment layout numbers nodes like the discretization's local node map.
    for (size_t i = 0; i < num_nodes; ++i)
      OpenSnLogicalErrorIf(discretization_->MapDOFLocal(*cell, i) != node_counter + i,
                           GetName() + ": local cell " + std::to_string(cell->local_id) + " node " +
                             std::to_string(i) +
                             " is not numbered consecutively in local cell order.");

    max_cell_dof_count_ = std::max(max_cell_dof_count_, static_cast<unsigned int>(num_nodes));
    min_cell_dof_count_ = std::min(min_cell_dof_count_, static_cast<unsigned int>(num_nodes));
    cell_transport_views_.emplace_back(flux_moment_layout_,
                                       node_counter,
                                       num_nodes,
                                       *block_id_to_xs_map_[cell->block_id],
                                       cell_volume,
                                       face_local_flags,
                                       face_locality,
                                       neighbor_cell_ptrs);
    node_counter += num_nodes;
  } // for local cell
  OpenSnLogicalErrorIf(node_counter != local_node_count_,
                       GetName() + ": the local cells have " + std::to_string(node_counter) +
                         " nodes, but the discretization has " + std::to_string(local_node_count_) +
                         " local nodes.");
  cell_outflow_views_.clear();
  outflow_bank_ = OutflowBank(*grid_, num_groups_, store_internal_outflows_);
  cell_outflow_views_ = outflow_bank_.GetCellOutflowViews();

  // Populate grid nodal mappings
  // This is used in the Flux Data Structure (FLUDS).
  grid_nodal_mappings_.clear();
  grid_nodal_mappings_.reserve(grid_->GetLocalCellCount());
  for (const auto& cell : grid_->GetLocalCells())
  {
    CellFaceNodalMapping cell_nodal_mapping;
    cell_nodal_mapping.reserve(cell->faces.size());

    for (auto& face : cell->faces)
    {
      std::vector<short> face_node_mapping;
      std::vector<short> cell_node_mapping;
      int adj_face_idx = -1;

      if (face.has_neighbor)
      {
        grid_->FindAssociatedVertices(face, face_node_mapping);
        grid_->FindAssociatedCellVertices(face, cell_node_mapping);
        adj_face_idx = face.GetNeighborAdjacentFaceIndex(grid_.get());
      }

      cell_nodal_mapping.emplace_back(adj_face_idx, face_node_mapping, cell_node_mapping);
    }

    grid_nodal_mappings_.push_back(cell_nodal_mapping);
  }

  sweep_communicator_ = std::make_shared<SweepCommunicator>(mpi_comm, groupsets_.size());

  opensn::mpi_comm.barrier();
  log.Log() << "Done with parallel arrays" << std::endl;
}

bool
LBSProblem::TakeSourceBlockOnDevice(std::size_t block) const
{
  const bool on_device = source_block_on_device_.has_value() and * source_block_on_device_ == block;
  source_block_on_device_.reset();
  return on_device;
}

#ifndef __OPENSN_WITH_GPU__
bool
LBSProblem::BuildSourceMomentsOnDevice(const LBSGroupset& /*groupset*/,
                                       const GroupsetBlockedSpan<const double>& /*phi*/,
                                       SourceFlags /*terms*/,
                                       const double* /*own_block_device*/,
                                       std::span<const double> /*initial_block*/,
                                       const double* /*initial_block_device*/) const
{
  return false;
}

const double*
LBSProblem::GetSourceBlockDevicePtr(std::size_t /*block*/) const
{
  return nullptr;
}

bool
LBSProblem::SupportsDeviceSourceMoments(SourceFlags /*terms*/) const
{
  return false;
}

bool
LBSProblem::HasIntegratedMemory()
{
  return false;
}

void
LBSProblem::InitializeGPUExtras()
{
}

void
LBSProblem::ResetGPUCarriers()
{
}

void
LBSProblem::RebuildOutflowDependentGPUCarriers()
{
}

bool
LBSProblem::HasCapableDevices()
{
  return false;
}
#endif // __OPENSN_WITH_GPU__

std::vector<double>
LBSProblem::MakeSourceMomentsFromPhi()
{
  if (not IsAdjointSolutionReoriented())
    return MakeSourceMomentsFromPhi(phi_new_local_.Data());
  std::vector<double> phi(phi_new_local_.Data().begin(), phi_new_local_.Data().end());
  ReverseMomentDirections(phi);
  return MakeSourceMomentsFromPhi(phi);
}

void
LBSProblem::ReverseMomentDirections(std::span<double> phi) const
{
  OpenSnLogicalErrorIf(phi.size() != flux_moment_layout_.GetStorageSize(),
                       GetName() + ": ReverseMomentDirections size mismatch.");
  for (const auto& groupset : groupsets_)
  {
    const auto& moment_map = groupset.quadrature->GetMomentToHarmonicsIndexMap();
    for (const auto& cell : grid_->GetLocalCells())
    {
      const auto& transport_view = cell_transport_views_[cell->local_id];
      for (int i = 0; i < transport_view.GetNumNodes(); ++i)
        for (unsigned int m = 0; m < num_moments_; ++m)
        {
          if (moment_map[m].ell % 2 == 0)
            continue;
          const auto dof_map = transport_view.MapDOF(i, m, groupset.first_group);
          for (unsigned int gsg = 0; gsg < groupset.GetNumGroups(); ++gsg)
            phi[dof_map + gsg] = -phi[dof_map + gsg];
        }
    }
  }
}

std::vector<double>
LBSProblem::MakeSourceMomentsFromPhi(std::span<const double> phi)
{
  CALI_CXX_MARK_SCOPE("Source/MomentsFromPhi");

  const auto storage_size = flux_moment_layout_.GetStorageSize();
  OpenSnLogicalErrorIf(not active_set_source_function_,
                       GetName() + ": MakeSourceMomentsFromPhi requires a source function, "
                                   "but this problem type has none.");
  OpenSnInvalidArgumentIf(
    phi.size() != storage_size,
    "MakeSourceMomentsFromPhi size mismatch. Provided size=" + std::to_string(phi.size()) +
      ", expected storage size=" + std::to_string(storage_size) + ".");

  std::vector<double> source_moments(storage_size, 0.0);
  const GroupsetBlockedSpan<double> q_blocks(source_moments, flux_moment_layout_);
  const GroupsetBlockedSpan<const double> phi_blocks(phi, flux_moment_layout_);
  for (auto& groupset : groupsets_)
  {
    active_set_source_function_(groupset,
                                q_blocks,
                                phi_blocks,
                                APPLY_AGS_SCATTER_SOURCES | APPLY_WGS_SCATTER_SOURCES |
                                  APPLY_AGS_FISSION_SOURCES | APPLY_WGS_FISSION_SOURCES |
                                  APPLY_PREVIOUS_PRECURSOR_SOURCES);
  }

  return source_moments;
}

LBSProblem::~LBSProblem()
{
  ResetGPUCarriers();
}

void
LBSProblem::ZeroPhi()
{
  phi_old_local_.Fill(0.0);
  phi_new_local_.Fill(0.0);
  ++num_solution_resets_;
}

void
LBSProblem::CopyPhiNewToOld()
{
  phi_old_local_.Assign(phi_new_local_.Data());
}

void
LBSProblem::SetPhiOldFrom(std::span<const double> phi_old)
{
  phi_old_local_.Assign(phi_old);
}

void
LBSProblem::SetPrecursorsOldFrom(const std::vector<double>& precursors_old)
{
  assert(precursors_old.size() == precursor_old_local_.size() &&
         "SetPrecursorsOldFrom size mismatch.");
  precursor_old_local_ = precursors_old;
}

void
LBSProblem::SetPhiNewFrom(std::span<const double> phi_new)
{
  phi_new_local_.Assign(phi_new);
}

void
LBSProblem::ScalePhiOld(double factor)
{
  phi_old_local_.Scale(factor);
}

void
LBSProblem::ScalePhiNew(double factor)
{
  phi_new_local_.Scale(factor);
}

void
LBSProblem::ZeroQMoments()
{
  q_moments_local_.Fill(0.0);
  // The host blocks are now newer than any device block.
  source_block_on_device_.reset();
}

void
LBSProblem::ScaleQMoments(double factor)
{
  q_moments_local_.Scale(factor);
  // The host blocks are now newer than any device block.
  source_block_on_device_.reset();
}

void
LBSProblem::SetQMomentsFrom(std::span<const double> q_moments)
{
  q_moments_local_.Assign(q_moments);
  // The host blocks are now newer than any device block.
  source_block_on_device_.reset();
}

void
LBSProblem::ScalePrecursors(double factor)
{
  for (auto& value : precursor_new_local_)
    value *= factor;
}

void
LBSProblem::ZeroPrecursors()
{
  std::fill(precursor_new_local_.begin(), precursor_new_local_.end(), 0.0);
}

void
LBSProblem::ZeroExtSrcMoments()
{
  auto& values = ext_src_moments_local_.Mutable();
  std::fill(values.begin(), values.end(), 0.0);
}

void
LBSProblem::ScaleExtSrcMoments(double factor)
{
  for (auto& value : ext_src_moments_local_.Mutable())
    value *= factor;
}

void
LBSProblem::SetAdjoint(bool adjoint)
{
  ValidateChange(options_.adjoint, adjoint);

  const bool mode_changed = (adjoint != options_.adjoint);
  if (not mode_changed)
    return;

  options_.adjoint = adjoint;

  // Forward and adjoint sources are fundamentally different. Vacuum and reflecting boundaries mean
  // the same in both modes, so only the boundary sources are cleared. Source moments are cleared
  // but use_source_moments is kept, so a solve requires new moments.
  point_sources_.clear();
  volumetric_sources_.clear();
  ClearBoundarySources();
  ext_src_moments_local_.Mutable().clear();

  // Rebuild the materials, and everything that depends on them, in the new mode.
  RebuildRuntimeObjects();

  // Reset all solution vectors.
  ZeroPhi();
  ResetDerivedSolutionVectors();
  ZeroPrecursors();

  log.Log0Warning() << GetName() << ": SetAdjoint(" << (adjoint ? "True" : "False")
                    << ") switched the problem to " << (adjoint ? "adjoint" : "forward")
                    << " mode and cleared all point sources, volumetric sources, source moments, "
                       "and isotropic and arbitrary boundary sources. Those boundaries are now "
                       "vacuum. Vacuum and reflecting boundaries are kept. Apply the sources for "
                       "the new mode with SetPointSources, SetVolumetricSources, "
                       "SetBoundaryOptions, or ReadSourceMoments before solving.";
}

void
LBSProblem::SetForward()
{
  SetAdjoint(false);
}

bool
LBSProblem::IsAdjoint() const
{
  return options_.adjoint;
}

} // namespace opensn
