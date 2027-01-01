// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_cell_sweep_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/csda_sweep_helper.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/solver_scheme.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_async_comm.h"
#include "framework/math/linear_solver/petsc_linear_system_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/math/functions/function.h"
#include "framework/data_types/allowable_range.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/source_function.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/transient_source_function.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/wgdsa.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/tgdsa.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/logging/log.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/error.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/utils.h"
#include "framework/runtime.h"
#include "framework/mpi/mpi_utils.h"
#include "caliper/cali.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <numeric>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace opensn
{

namespace
{

/// Lagged angular flux of one groupset and the layout fingerprint of its slots.
struct SavedDelayedPsi
{
  std::vector<double> values;
  std::uint64_t layout = 0;
};

std::vector<SavedDelayedPsi>
SaveOldDelayedPsi(std::vector<LBSGroupset>& groupsets)
{
  std::vector<SavedDelayedPsi> saved(groupsets.size());
  for (size_t gs = 0; gs < groupsets.size(); ++gs)
    if (groupsets[gs].angle_agg)
    {
      saved[gs].values = groupsets[gs].angle_agg->GetOldDelayedAngularDOFsAsSTLVector();
      saved[gs].layout = groupsets[gs].angle_agg->GetDelayedAngularDOFLayoutFingerprint();
    }
  return saved;
}

/**
 * Restores the lagged angular flux of each groupset whose layout is unchanged on all ranks. A new
 * layout of the same size can put the values in other slots, so a size check is not sufficient.
 * Collective, with one reduction for all groupsets.
 */
void
RestoreOldDelayedPsi(std::vector<LBSGroupset>& groupsets, const std::vector<SavedDelayedPsi>& saved)
{
  std::vector<int> same_layout(groupsets.size());
  for (size_t gs = 0; gs < groupsets.size(); ++gs)
    if (const auto& angle_agg = groupsets[gs].angle_agg)
      same_layout[gs] =
        static_cast<int>(saved[gs].values.size() == angle_agg->GetNumDelayedAngularDOFs().first and
                         saved[gs].layout == angle_agg->GetDelayedAngularDOFLayoutFingerprint());
  mpi_comm.all_reduce(
    static_cast<int>(same_layout.size()), same_layout.data(), mpi::op::min<int>());
  for (size_t gs = 0; gs < groupsets.size(); ++gs)
    if (same_layout[gs] != 0 and not saved[gs].values.empty())
      groupsets[gs].angle_agg->SetOldDelayedAngularDOFsFromSTLVector(saved[gs].values);
}

} // namespace

struct DiscreteOrdinatesProblem::PendingSweepRebuild
{
  std::map<uint64_t, LBSBoundaryType> boundary_types;
  std::vector<SavedDelayedPsi> delayed_psi;
};

InputParameters
DiscreteOrdinatesProblem::GetInputParameters()
{
  InputParameters params = LBSProblem::GetInputParameters();

  params.ChangeExistingParamToOptional("name", "DiscreteOrdinatesProblem");

  params.AddOptionalParameterArray(
    "boundary_conditions", {}, "An array containing tables for each boundary specification.");
  // Each "boundary_conditions" entry follows the "BoundaryOptionsBlock" parameter-block schema.

  params.AddOptionalParameter(
    "sweep_type", "AAH", "The sweep type to use for sweep operatorations.");
  params.ConstrainParameterRange("sweep_type", AllowableRangeList::New({"AAH", "CBC"}));
  params.AddOptionalParameter("time_dependent",
                              false,
                              "If true, initializes the problem in time-dependent mode. "
                              "Requires `options.save_angular_flux=true`.");

  params.AddOptionalParameter(
    "uncollided_flux",
    "",
    "Optional precomputed uncollided flux file used to construct a first collision source.");

  return params;
}

InputParameters
DiscreteOrdinatesProblem::GetBoundaryOptionsBlock()
{
  InputParameters params;

  params.AddRequiredParameter<std::string>("name",
                                           "Boundary name that identifies the specific boundary");
  params.AddRequiredParameter<std::string>("type", "Boundary type specification.");
  params.AddOptionalParameterArray<double>("group_strength",
                                           {},
                                           "Required only if \"type\" is \"isotropic\". An array "
                                           "of isotropic strength per group");
  params.AddOptionalParameter("start_time",
                              -std::numeric_limits<double>::infinity(),
                              "Time at which an isotropic boundary condition becomes active.");
  params.AddOptionalParameter("end_time",
                              std::numeric_limits<double>::infinity(),
                              "Time at which an isotropic boundary condition becomes inactive.");
  params.AddOptionalParameter<std::shared_ptr<AngularFluxFunction>>(
    "function",
    std::shared_ptr<AngularFluxFunction>{},
    "Angular flux function to be used for arbitrary boundary conditions. The function takes an "
    "energy group index and a direction index and returns the incoming angular flux value.");
  params.AddOptionalParameter<std::shared_ptr<AngularFluxTimeFunction>>(
    "time_function",
    std::shared_ptr<AngularFluxTimeFunction>{},
    "Time-dependent angular flux function to be used for arbitrary boundary conditions. The "
    "function takes an energy group index, a direction index, and time, and returns the incoming "
    "angular flux value.");
  params.ConstrainParameterRange(
    "type", AllowableRangeList::New({"vacuum", "isotropic", "reflecting", "arbitrary"}));

  params.SetErrorOriginScope("DiscreteOrdinatesProblem boundary condition");
  return params;
}

std::shared_ptr<DiscreteOrdinatesProblem>
DiscreteOrdinatesProblem::Create(const ParameterBlock& params)
{
  return Build(std::shared_ptr<DiscreteOrdinatesProblem>(new DiscreteOrdinatesProblem(
    MakeInputParameters<DiscreteOrdinatesProblem>("DiscreteOrdinatesProblem", params))));
}

DiscreteOrdinatesProblem::DiscreteOrdinatesProblem(const InputParameters& params)
  : LBSProblem(params), sweep_type_(params.GetParamValue<std::string>("sweep_type"))
{
  // The configuration (time-dependent mode, adjoint, uncollided flux, ...) is validated by
  // ValidateConfiguration() in BuildRuntime(), once the object is fully constructed. The rules are
  // virtual, and virtual dispatch to a derived override is not available from a constructor.
  if (params.GetParamValue<bool>("time_dependent"))
    SetSweepChunkMode(SweepChunkMode::TIME_DEPENDENT);
  else
    SetSweepChunkMode(SweepChunkMode::STEADY_STATE);

  uncollided_flux_file_ = params.GetParamValue<std::string>("uncollided_flux");
  if (HasUncollidedFlux())
  {
    uncollided_xs_map_ = block_id_to_xs_map_;
    uncollided_adjoint_ = options_.adjoint;
  }

  if (params.Has("boundary_conditions"))
  {
    const auto& bcs = params.GetParam("boundary_conditions");
    bcs.RequireBlockTypeIs(ParameterBlockType::ARRAY);
    for (size_t b = 0; b < bcs.GetNumParameters(); ++b)
    {
      auto bndry_params = GetBoundaryOptionsBlock();
      bndry_params.AssignParameters(bcs.GetParam(b));
      ParseBoundaryDefinition(bndry_params, boundary_definitions_);
    }
  }

  // Set scattering order and number of flux moments from the first groupset. The rules require
  // every groupset to have a quadrature with the same scattering order.
  const auto first_quadrature =
    std::find_if(groupsets_.begin(),
                 groupsets_.end(),
                 [](const auto& groupset) { return groupset.quadrature != nullptr; });
  if (first_quadrature != groupsets_.end())
  {
    scattering_order_ = first_quadrature->quadrature->GetScatteringOrder();
    num_moments_ = first_quadrature->quadrature->GetNumMoments();
  }
  for (const auto& [blk_id, mat] : block_id_to_xs_map_)
  {
    auto lxs = block_id_to_xs_map_[blk_id]->GetScatteringOrder();
    if (scattering_order_ > lxs)
    {
      log.Log0Warning()
        << "Computing the flux with more scattering moments than are present in the "
        << "cross-section data for block " << blk_id << std::endl;
    }
    else if (scattering_order_ < lxs)
    {
      log.Log0Warning()
        << "Computing the flux with fewer scattering moments than are present in the "
        << "cross-section data for block " << blk_id << ". A truncated cross-section "
        << "expansion will be used." << std::endl;
    }
  }

  // Build groupset angular flux unknown manager
  for (auto& groupset : groupsets_)
  {
    if (not groupset.quadrature)
      continue;
    groupset.psi_uk_man_.unknowns.clear();
    size_t num_angles = groupset.quadrature->GetNumAngles();
    auto gs_num_groups = groupset.GetNumGroups();
    auto& grpset_psi_uk_man = groupset.psi_uk_man_;
    const auto VarVecN = UnknownType::VECTOR_N;
    for (unsigned int n = 0; n < num_angles; ++n)
      grpset_psi_uk_man.AddUnknown(VarVecN, gs_num_groups);
  }
}

DiscreteOrdinatesProblem::~DiscreteOrdinatesProblem()
{
  ags_solver_.reset();
  wgs_solvers_.clear();
  wgs_contexts_.clear();

  ResetBoundaryCarrier();

  for (auto& groupset : groupsets_)
  {
    WGDSA::CleanUp(groupset);
    TGDSA::CleanUp(groupset);

    // Reset sweep orderings
    if (groupset.angle_agg != nullptr)
      groupset.angle_agg->GetAngleSetGroups().clear();
  }
}

std::pair<std::uint64_t, std::uint64_t>
DiscreteOrdinatesProblem::GetNumPhiIterativeUnknowns()
{
  const auto& sdm = *discretization_;
  const auto num_local_phi_dofs = sdm.GetNumLocalDOFs(flux_moments_uk_man_);
  const auto num_global_phi_dofs = sdm.GetNumGlobalDOFs(flux_moments_uk_man_);

  std::uint64_t num_local_psi_dofs = 0;
  std::uint64_t num_global_psi_dofs = 0;
  for (auto& groupset : groupsets_)
  {
    const auto num_delayed_psi_info = groupset.angle_agg->GetNumDelayedAngularDOFs();
    num_local_psi_dofs += num_delayed_psi_info.first;
    num_global_psi_dofs += num_delayed_psi_info.second;
  }

  const auto num_local_dofs = num_local_phi_dofs + num_local_psi_dofs;
  const auto num_global_dofs = num_global_phi_dofs + num_global_psi_dofs;

  return {num_local_dofs, num_global_dofs};
}

void
DiscreteOrdinatesProblem::CheckSweepRuntime() const
{
  OpenSnLogicalErrorIf(pending_sweep_rebuild_,
                       "The sweep runtime requires a successful rebuild before it can be used.");
}

std::shared_ptr<AGSLinearSolver>
DiscreteOrdinatesProblem::GetAGSSolver()
{
  CheckSweepRuntime();
  assert(ags_solver_ and "AGS solver requested before solver schemes were initialized.");
  return ags_solver_;
}

std::shared_ptr<LinearSolver>
DiscreteOrdinatesProblem::GetWGSSolver(size_t groupset_id)
{
  CheckSweepRuntime();
  assert(not wgs_solvers_.empty() and
         "WGS solver requested before solver schemes were initialized.");
  assert(wgs_solvers_.size() == groupsets_.size() and
         "WGS solver count does not match groupset count.");
  return wgs_solvers_.at(groupset_id);
}

size_t
DiscreteOrdinatesProblem::GetNumWGSSolvers()
{
  assert(not wgs_solvers_.empty() and
         "WGS solver count requested before solver schemes were initialized.");
  assert(wgs_solvers_.size() == groupsets_.size() and
         "WGS solver count does not match groupset count.");
  return wgs_solvers_.size();
}

WGSContext&
DiscreteOrdinatesProblem::GetWGSContext(int groupset_id)
{
  CheckSweepRuntime();
  assert(not wgs_contexts_.empty() and
         "WGS context requested before solver schemes were initialized.");
  assert(wgs_contexts_.size() == groupsets_.size() and
         "WGS context count does not match groupset count.");
  auto& wgs_context_ptr = wgs_contexts_.at(groupset_id);
  assert(wgs_context_ptr and "Null WGS context.");
  return *wgs_context_ptr;
}

PsiLocalStorage&
DiscreteOrdinatesProblem::GetPsiNewLocal()
{
  OpenSnLogicalErrorIf(not psi_new_local_,
                       GetName() +
                         ": angular-flux storage requested before the problem was built.");
  return *psi_new_local_;
}

const PsiLocalStorage&
DiscreteOrdinatesProblem::GetPsiNewLocal() const
{
  OpenSnLogicalErrorIf(not psi_new_local_,
                       GetName() +
                         ": angular-flux storage requested before the problem was built.");
  return *psi_new_local_;
}

std::unique_ptr<PsiLocalStorage>
DiscreteOrdinatesProblem::CreateAngularFluxStorage(std::size_t groupset_id) const
{
  auto storage = MakePsiLocalStorage(use_gpus_);
  storage->Configure(*grid_, *discretization_, groupsets_);
  storage->Allocate(groupset_id);
  return storage;
}

std::unique_ptr<PsiLocalStorage>
DiscreteOrdinatesProblem::CreateAngularFluxHistory() const
{
  auto storage = MakePsiLocalStorage(use_gpus_ and HasIntegratedMemory());
  storage->Configure(*grid_, *discretization_, groupsets_);
  for (std::size_t gs = 0; gs < groupsets_.size(); ++gs)
    if (psi_new_local_->IsAllocated(gs))
      storage->Allocate(gs);
  return storage;
}

std::vector<double>&
DiscreteOrdinatesProblem::GetPhiENewLocal()
{
  return phi_e_new_local_;
}

const std::vector<double>&
DiscreteOrdinatesProblem::GetPhiENewLocal() const
{
  return phi_e_new_local_;
}

size_t
DiscreteOrdinatesProblem::GetMaxLevelSize() const
{
  return max_level_size_;
}

size_t
DiscreteOrdinatesProblem::GetMaxGroupsetSize() const
{
  return max_groupset_size_;
}

size_t
DiscreteOrdinatesProblem::GetMaxAngleSetSize() const
{
  return max_angleset_size_;
}

void
DiscreteOrdinatesProblem::PrintSimHeader()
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
             << "Quadrature type : " << groupset.quadrature->GetName() << "\n"
             << "Number of angles: " << groupset.quadrature->GetNumAngles() << "\n"
             << "Quadrature norm : " << std::fixed << std::setprecision(2)
             << groupset.quadrature->GetWeightSum() << std::defaultfloat << "\n"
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
DiscreteOrdinatesProblem::CheckNoExternalSources(const std::string& reason,
                                                 std::vector<std::string>& errors) const
{
  if (not GetVolumetricSources().empty())
    errors.emplace_back("the problem has volumetric sources. " + reason);
  if (not GetPointSources().empty())
    errors.emplace_back("the problem has point sources. " + reason);
  // Source moments are a fixed source too, except the first-collision source this problem builds
  // from its own uncollided flux file.
  if (options_.use_src_moments and not HasUncollidedFlux())
    errors.emplace_back("the problem uses external source moments (`use_source_moments=True`). " +
                        reason);
  for (const auto& [boundary_id, definition] : boundary_definitions_)
  {
    const bool incoming_flux = definition.type == LBSBoundaryType::ARBITRARY or
                               (definition.type == LBSBoundaryType::ISOTROPIC and
                                std::any_of(definition.group_strength.begin(),
                                            definition.group_strength.end(),
                                            [](double strength) { return strength != 0.0; }));
    if (incoming_flux)
      errors.emplace_back("boundary " + std::to_string(boundary_id) +
                          " has an incoming-flux (isotropic or arbitrary) condition. " + reason);
  }
}

void
DiscreteOrdinatesProblem::CheckConfigurationErrors(std::vector<std::string>& errors) const
{
  LBSProblem::CheckConfigurationErrors(errors);

  if (IsTimeDependent())
  {
    if (not SupportsTimeDependentMode())
      errors.emplace_back(
        "Time-dependent curvilinear (RZ and 1D spherical) problems are not yet supported.");
    if (not options_.save_angular_flux)
      errors.emplace_back("Time-dependent mode requires `options.save_angular_flux=true`.");

    // The time-dependent sweep reads the inverse velocity of every group.
    for (const auto& [block_id, xs] : block_id_to_xs_map_)
      if (xs->GetInverseVelocity().size() < GetNumGroups())
        errors.emplace_back(
          "Time-dependent mode requires VELOCITY or INV_VELOCITY data for every group, but the "
          "cross section assigned to block ID " +
          std::to_string(block_id) +
          " has none (for MultiGroupXS.CreateSimpleOneGroup, pass a positive `velocity`).");
  }

  if (HasUncollidedFlux())
  {
    if (IsTimeDependent())
      errors.emplace_back(
        "uncollided flux is only supported for steady-state fixed-source calculations.");
    // The file holds the uncollided flux of forward sources or of adjoint (detector) sources, and
    // its mode is checked against the problem's when it is read.
    if (options_.adjoint != uncollided_adjoint_)
      errors.emplace_back("the transport mode cannot be changed after loading an uncollided flux "
                          "file.");
    // The first-collision source was computed from the cross sections the problem was built with.
    if (block_id_to_xs_map_ != uncollided_xs_map_)
      errors.emplace_back(
        "cross sections cannot be replaced after loading an uncollided flux file.");
    // The first-collision source replaces the fixed sources, which would be silently ignored. This
    // includes incoming-flux boundaries: the sweep disables boundary sources when source moments
    // are used (see SweepWGSContext::ApplyInverseTransportOperator).
    CheckNoExternalSources("An uncollided flux file replaces fixed sources; remove them.", errors);
  }

  // A reflecting boundary mirrors directions in one plane. The loop is the same on all ranks.
  for (const auto& [boundary_id, definition] : boundary_definitions_)
    if (definition.type == LBSBoundaryType::REFLECTING and
        not ComputeReflectingBoundaryNormal(boundary_id))
    {
      std::string boundary_name = std::to_string(boundary_id);
      for (const auto& [name, id] : grid_->GetBoundaryNameMap())
        if (id == boundary_id)
          boundary_name = "\"" + name + "\"";
      errors.emplace_back("reflecting boundary " + boundary_name +
                          " is not planar; all of its faces must have the same outward normal.");
    }

  // Cylindrical and spherical meshes need the angular-derivative terms of the curvilinear problem;
  // the Cartesian sweep would silently omit them.
  const auto coordinate_system = grid_->GetCoordinateSystem();
  if (coordinate_system != CoordinateSystemType::CARTESIAN and not IsCurvilinear())
    errors.emplace_back(
      std::string(coordinate_system == CoordinateSystemType::SPHERICAL ? "Spherical"
                                                                       : "Cylindrical") +
      " meshes require DiscreteOrdinatesCurvilinearProblem; DiscreteOrdinatesProblem supports "
      "only Cartesian meshes.");

  // Validate angle aggregations whose shared sweep ordering depends on the mesh geometry.
  for (const auto& groupset : groupsets_)
  {
    if (groupset.angleagg_method == AngleAggregationType::AZIMUTHAL and
        geometry_type_ != GeometryType::TWOD_CYLINDRICAL and
        geometry_type_ != GeometryType::ONED_SPHERICAL)
      errors.emplace_back("Groupset " + std::to_string(groupset.id) +
                          ": AZIMUTHAL angle aggregation is only valid for TWOD_CYLINDRICAL and "
                          "ONED_SPHERICAL geometries.");

    const bool quadrant = groupset.angleagg_method == AngleAggregationType::QUADRANT;
    const bool octant = groupset.angleagg_method == AngleAggregationType::OCTANT;
    if (quadrant and geometry_type_ != GeometryType::TWOD_CARTESIAN)
      errors.emplace_back("Groupset " + std::to_string(groupset.id) +
                          ": QUADRANT angle aggregation requires a 2D Cartesian mesh.");
    if (octant and geometry_type_ != GeometryType::THREED_CARTESIAN)
      errors.emplace_back("Groupset " + std::to_string(groupset.id) +
                          ": OCTANT angle aggregation requires a 3D Cartesian mesh.");
    if ((quadrant or octant) and grid_->GetType() != MeshType::ORTHOGONAL)
      errors.emplace_back("Groupset " + std::to_string(groupset.id) + ": " +
                          (quadrant ? "QUADRANT" : "OCTANT") +
                          " angle aggregation requires an orthogonal mesh.");
  }

  // TGDSA corrects the error mode coupled across the groups of a groupset.
  for (const auto& groupset : groupsets_)
    if (groupset.apply_tgdsa and groupset.GetNumGroups() < 2)
      errors.emplace_back("Groupset " + std::to_string(groupset.id) +
                          ": apply_tgdsa requires at least two groups, but the groupset has one.");

  // The energy coupling changes the WGDSA correction, so it has no meaning without WGDSA.
  for (const auto& groupset : groupsets_)
    if (groupset.wgdsa_energy_coupling and not groupset.apply_wgdsa)
      errors.emplace_back("Groupset " + std::to_string(groupset.id) +
                          ": wgdsa_energy_coupling requires apply_wgdsa.");

  // Quadratures: every groupset needs one, with the mesh dimension and the moment layout of the
  // first quadrature. Scattering couples groups by moment index, so every groupset must list the
  // same spherical harmonics in the same order.
  const auto grid_dim = grid_->GetDimension();
  const AngularQuadrature* reference = nullptr;
  for (const auto& groupset : groupsets_)
  {
    if (not groupset.quadrature)
    {
      errors.emplace_back("Groupset " + std::to_string(groupset.id) +
                          " does not have an associated quadrature set.");
      continue;
    }
    if (not reference)
      reference = groupset.quadrature.get();
    const auto quad_dim = groupset.quadrature->GetDimension();
    if (groupset.quadrature->GetScatteringOrder() != scattering_order_)
      errors.emplace_back("Number of scattering moments differs between groupsets.");
    else if (quad_dim == reference->GetDimension() and
             groupset.quadrature->GetMomentToHarmonicsIndexMap() !=
               reference->GetMomentToHarmonicsIndexMap())
      errors.emplace_back("Groupset " + std::to_string(groupset.id) +
                          ": its quadrature selects different spherical harmonics, or orders "
                          "them differently, than the quadrature of the first groupset.");
    if (grid_dim != quad_dim)
      errors.emplace_back("Dimensionality of quadrature set (" + std::to_string(quad_dim) +
                          ") for groupset #" + std::to_string(groupset.id) +
                          " does not match dimensionality of mesh (" + std::to_string(grid_dim) +
                          ").");

    // Each direction must lie strictly inside one quadrant (x, y) or octant (x, y, z). A zero
    // component makes the direction parallel to the faces normal to that axis.
    const bool quadrant = groupset.angleagg_method == AngleAggregationType::QUADRANT;
    const bool orthant_aggregation =
      quadrant or groupset.angleagg_method == AngleAggregationType::OCTANT;
    if (orthant_aggregation and (quad_dim == 2 or quad_dim == 3))
      for (size_t n = 0; n < groupset.quadrature->GetNumAngles(); ++n)
      {
        const auto& omega = groupset.quadrature->GetOmega(n);
        const std::array<double, 3> components = {omega.x, omega.y, omega.z};
        const auto* const zero =
          std::find_if(components.begin(),
                       components.begin() + quad_dim,
                       [](double value) { return std::abs(value) <= FACE_ORIENTATION_TOLERANCE; });
        if (zero != components.begin() + quad_dim)
        {
          const char axis = "xyz"[zero - components.begin()];
          errors.emplace_back("Groupset " + std::to_string(groupset.id) + ": " +
                              (quadrant ? "QUADRANT" : "OCTANT") +
                              " angle aggregation cannot use direction " + std::to_string(n) + " " +
                              omega.PrintStr() + ": Omega_" + axis +
                              " is zero, so the direction is not inside any one " +
                              (quadrant ? "quadrant" : "octant") + ".");
          break;
        }
      }
  }

  CheckQuadratureAliasing(errors);

  // The fused scheduler is only for GPU AAH sweeps.
  if (options_.fused_aao_sweep and (not use_gpus_ or sweep_type_ != "AAH"))
    errors.emplace_back("fused_aao_sweep requires sweep_type=\"AAH\" and use_gpus=True.");

  if (options_.max_mpi_outstanding_sends > 0 and use_gpus_)
    errors.emplace_back("max_mpi_outstanding_sends requires use_gpus=False.");

  CheckCSDA(errors);

  // Collective. Check all ranks before any sweep can propagate NaNs.
  CheckNonStreamingDirections(errors);
}

void
DiscreteOrdinatesProblem::CheckQuadratureAliasing(std::vector<std::string>& errors) const
{
  if (options_.allow_quadrature_aliasing)
    return;

  // Every moment phi_ell of the flux is at most phi_0 in magnitude. A groupset builds the source of
  // its groups g' with its own quadrature, which aliases a unit source moment of degree ell by
  // a_ell(g'). The flux of group g therefore puts at most
  // sum_g' a_ell(g') |sigma_s,ell(g -> g')| phi_0(g) in the wrong place, while its collision rate
  // is sigma_t(g) phi_0(g). The ratio is the misplaced scattering source per collision. The adjoint
  // source uses the transposed transfer matrix.
  double max_ratio = 0.0;
  unsigned int max_ratio_ell = 0;
  unsigned int max_ratio_group = 0;
  unsigned int max_ratio_block = 0;
  unsigned int max_ell = 0;
  for (const auto& groupset : groupsets_)
    if (groupset.quadrature)
      max_ell = std::max(max_ell, groupset.quadrature->GetScatteringOrder());
  for (unsigned int ell = 0; ell <= max_ell; ++ell)
  {
    std::vector<double> aliasing(num_groups_, 0.0);
    for (const auto& groupset : groupsets_)
    {
      const double value = groupset.quadrature ? groupset.quadrature->MomentAliasing(ell) : 0.0;
      if (value > AngularQuadrature::moment_operator_tolerance)
        for (unsigned int g = groupset.first_group; g <= groupset.last_group and g < num_groups_;
             ++g)
          aliasing[g] = value;
    }
    if (std::ranges::all_of(aliasing, [](double value) { return value == 0.0; }))
      continue;

    for (const auto& [block_id, xs] : block_id_to_xs_map_)
    {
      // The transposed matrices exist only once the materials are in adjoint mode, which follows
      // this check. Read the forward matrices and exchange the group indices instead.
      const auto& transfer_matrices = xs->GetTransferMatrices(false);
      if (ell >= transfer_matrices.size())
        continue;
      const auto& transfer = transfer_matrices[ell];
      const auto& sigma_t = xs->GetSigmaTotal();
      // Row g' holds the transfers into group g' from the groups in rowI_indices. A material can
      // have more groups than the problem.
      std::vector<double> misplaced(num_groups_, 0.0);
      for (std::size_t row = 0; row < transfer.rowI_values.size() and row < num_groups_; ++row)
        for (std::size_t k = 0; k < transfer.rowI_values[row].size(); ++k)
        {
          const std::size_t column = transfer.rowI_indices[row][k];
          if (column >= num_groups_)
            continue;
          const auto from = options_.adjoint ? row : column;
          const auto to = options_.adjoint ? column : row;
          misplaced[from] += aliasing[to] * std::abs(transfer.rowI_values[row][k]);
        }
      for (unsigned int g = 0; g < num_groups_ and g < sigma_t.size(); ++g)
      {
        if (misplaced[g] == 0.0)
          continue;
        const double ratio =
          sigma_t[g] > 0.0 ? misplaced[g] / sigma_t[g] : std::numeric_limits<double>::infinity();
        if (ratio > max_ratio)
        {
          max_ratio = ratio;
          max_ratio_ell = ell;
          max_ratio_group = g;
          max_ratio_block = block_id;
        }
      }
    }
  }
  if (max_ratio <= kMaxAliasedScattering)
    return;

  std::ostringstream message;
  message << "The angular quadrature does not represent the scattering source. The moments of "
          << "degree " << max_ratio_ell << " are aliased (largest |D^T M - I|) by";
  const char* separator = " ";
  for (const auto& groupset : groupsets_)
  {
    const double value =
      groupset.quadrature ? groupset.quadrature->MomentAliasing(max_ratio_ell) : 0.0;
    if (value <= AngularQuadrature::moment_operator_tolerance)
      continue;
    message << separator << value << " in groupset " << groupset.id;
    separator = ", ";
  }
  message << ". This misplaces a scattering source of up to " << max_ratio
          << " per collision in group " << max_ratio_group << " of block " << max_ratio_block
          << ". The limit is " << kMaxAliasedScattering
          << ". The solution can be wrong and the iteration can diverge. Refine the quadrature, "
             "reduce its scattering order, use a Galerkin operator_method, or set "
             "options.allow_quadrature_aliasing=True to solve with it anyway.";
  errors.push_back(message.str());
}

void
DiscreteOrdinatesProblem::CheckNonStreamingDirections(std::vector<std::string>& errors) const
{
  if (geometry_type_ != GeometryType::TWOD_CARTESIAN)
    return;
  for (const auto& groupset : groupsets_)
  {
    if (not groupset.quadrature)
      continue;
    const auto& omegas = groupset.quadrature->GetOmegas();
    if (std::none_of(omegas.begin(),
                     omegas.end(),
                     [](const auto& om)
                     {
                       // Same in-plane tolerance that LebedevQuadrature2DXY uses to report its
                       // pole.
                       constexpr double tol = 1.0e-12;
                       return std::fabs(om.x) < tol and std::fabs(om.y) < tol;
                     }))
      continue;

    auto invalid_block = std::numeric_limits<unsigned int>::max();
    for (const auto& cell : grid_->GetLocalCells())
    {
      const auto xs = block_id_to_xs_map_.find(cell->block_id);
      if (xs == block_id_to_xs_map_.end())
        continue;
      const auto& sigma_t = xs->second->GetSigmaTotal();
      for (auto g = groupset.first_group; g <= groupset.last_group and g < sigma_t.size(); ++g)
        if (sigma_t[g] <= 0.0)
          invalid_block = std::min(invalid_block, cell->block_id);
    }
    unsigned int global_invalid_block = 0;
    mpi_comm.all_reduce(invalid_block, global_invalid_block, mpi::op::min<unsigned int>());
    if (global_invalid_block != std::numeric_limits<unsigned int>::max())
      errors.emplace_back("block " + std::to_string(global_invalid_block) +
                          " has sigma_t <= 0, but the XY quadrature of groupset " +
                          std::to_string(groupset.id) +
                          " has a direction with no in-plane component, which requires a "
                          "positive sigma_t.");
  }
}

void
DiscreteOrdinatesProblem::CheckCSDA(std::vector<std::string>& errors) const
{
  if (not options_.csda_enabled)
    return;

  if (IsTimeDependent())
    errors.emplace_back("CSDA is only supported for steady-state source problems and cannot be "
                        "used in time-dependent mode.");
  if (options_.adjoint)
    errors.emplace_back("CSDA is not supported for adjoint problems.");
  if (use_gpus_)
    errors.emplace_back("CSDA is not supported on GPUs.");
  if (sweep_type_ == "CBC")
    errors.emplace_back("CSDA is not supported with CBC sweeps.");
  if (geometry_type_ == GeometryType::TWOD_CYLINDRICAL)
    errors.emplace_back("CSDA is not supported for RZ problems.");
  if (HasUncollidedFlux())
    errors.emplace_back("CSDA is not supported with an uncollided flux file.");
  // The two-grid operator and spectrum come from the total and transfer cross sections, without the
  // CSDA slowing-down operator. With CSDA data, whose transfer matrices count secondary particles,
  // that can make the two-grid collapse singular. WGDSA builds a CSDA operator instead.
  for (const auto& groupset : groupsets_)
  {
    if (groupset.apply_tgdsa)
      errors.emplace_back("Groupset " + std::to_string(groupset.id) +
                          ": apply_tgdsa is not supported with CSDA.");
  }

  const auto& xs_map = block_id_to_xs_map_;
  try
  {
    MultiGroupXS::ResolveEnergyGroupStructure(xs_map, num_groups_);
  }
  catch (const std::invalid_argument& error)
  {
    errors.emplace_back(error.what());
  }

  for (const auto& [block_id, xs] : xs_map)
  {
    const auto& stopping_power = xs->GetStoppingPower();
    if (stopping_power.empty())
      continue;

    if (stopping_power.size() != num_groups_)
      errors.emplace_back(
        "CSDA stopping power data is incompatible with the configured number of groups.");
    if (std::any_of(stopping_power.begin(),
                    stopping_power.end(),
                    [](const double value) { return not std::isfinite(value) or value < 0.0; }))
      errors.emplace_back("CSDA stopping power must contain finite, nonnegative values.");
    if (xs->GetStoppingPowerGroupRanges().size() > 2)
      errors.emplace_back("CSDA supports at most two disjoint nonzero-stopping-power ranges.");

    // The sweep, WGDSA and the cutoff rules split slowing down by the species of each material, so
    // a material cannot take the species of its charged groups from another material.
    const auto& types = xs->GetParticleTypes();
    bool reported = false;
    for (const auto& [g_begin, g_end] : xs->GetStoppingPowerGroupRanges())
      for (unsigned int g = g_begin; g < g_end and not reported; ++g)
        if (g >= types.size() or
            (types[g] != ParticleType::ELECTRON and types[g] != ParticleType::POSITRON))
        {
          errors.emplace_back("The material of block " + std::to_string(block_id) +
                              " has nonzero stopping power in group " + std::to_string(g) +
                              " but no electron or positron identity for it. Supply "
                              "particle_order when loading the CEPXS library.");
          reported = true;
        }
  }

  // The problem's particle-species map, as InitializeMaterials will store it. Materials that
  // disagree are reported by LBSProblem::CheckConfigurationErrors; their groups are left unknown
  // here, which leaves the charged ranges unsplit.
  std::vector<ParticleType> particle_types(num_groups_, ParticleType::UNKNOWN);
  try
  {
    particle_types = ResolveParticleTypes(xs_map, num_groups_);
  }
  catch (const std::invalid_argument&)
  {
    // Already reported by LBSProblem::CheckConfigurationErrors.
    particle_types.assign(num_groups_, ParticleType::UNKNOWN);
  }
  const auto charged_ranges =
    FindCSDAProblemChargedGroupRanges(xs_map, num_groups_, particle_types);
  if (charged_ranges.empty())
    errors.emplace_back("CSDA requires at least one charged-particle group with nonzero stopping "
                        "power. Load CSDA-format cross sections with LoadFromCEPXS(..., "
                        "csda_format=True).");
  if (charged_ranges.size() > 2)
    errors.emplace_back(
      "CSDA supports at most two disjoint nonzero-stopping-power ranges across all materials.");

  // CSDA needs the particle types of a material, when it has them, for exactly the simulated
  // groups.
  if (std::any_of(xs_map.begin(),
                  xs_map.end(),
                  [this](const auto& block_xs)
                  {
                    const auto& types = block_xs.second->GetParticleTypes();
                    return not types.empty() and types.size() != num_groups_;
                  }))
    errors.emplace_back(
      "CSDA particle metadata is incompatible with the configured number of groups.");
  // Each material identifies its charged groups (see above). LBSProblem::CheckConfigurationErrors
  // reports materials that disagree on the species of a group.

  for (const auto& [g_begin, g_end] : charged_ranges)
  {
    const bool covered_by_one_groupset =
      std::any_of(groupsets_.begin(),
                  groupsets_.end(),
                  [g_begin, g_end](const auto& groupset)
                  { return groupset.first_group <= g_begin and groupset.last_group + 1 >= g_end; });
    if (not covered_by_one_groupset)
      errors.emplace_back("CSDA charged-particle group range [" + std::to_string(g_begin) + ", " +
                          std::to_string(g_end - 1) +
                          "] is split across groupsets. Current CSDA implementation requires each "
                          "contiguous charged-particle block to be fully contained within a "
                          "single groupset.");
  }
}

void
DiscreteOrdinatesProblem::InitializeSpatialDiscretization()
{
  discretization_ = PieceWiseLinearDiscontinuous::New(grid_);
  LBSProblem::InitializeSpatialDiscretization();
}

void
DiscreteOrdinatesProblem::BuildRuntimeData()
{
  LBSProblem::BuildRuntimeData();
  if (use_gpus_)
    for (auto& groupset : groupsets_)
      groupset.InitializeQuadratureCarrier();
  if (options_.csda_enabled)
    phi_e_new_local_.assign(grid_->GetLocalCellCount() * static_cast<size_t>(num_groups_), 0.0);
  else
    phi_e_new_local_.clear();
  InitializeFCS();

  // The storage layout follows the angle sets, so it is configured once they are built and sorted
  // (UpdateAngularFluxStorage below).
  if (not psi_new_local_)
    psi_new_local_ = MakePsiLocalStorage(use_gpus_);
  InitializeSourceFunction();

  // Initialize groupsets for sweeping
  InitializeSweepDataStructures();
  dsa_time_absorption_scale_ = ComputeDSATimeAbsorptionScale();
  BuildDSAVoidDiffusionCoefficients();
  for (auto& groupset : groupsets_)
  {
    InitFluxDataStructures(groupset);

    WGDSA::Init(*this, groupset);
    TGDSA::Init(*this, groupset);
  }

  if (options_.verbose_inner_iterations)
    log.Log() << "Initialized angle aggregation";

  // Initialize runtime boundary data
  RebuildBoundaryRuntimeData();
  UpdateAngularFluxStorage();

  InitializeSolverSchemes();
  WarnIfGPUCBCThreadsExceedCores();
}

void
DiscreteOrdinatesProblem::WarnIfGPUCBCThreadsExceedCores() const
{
  if (not use_gpus_ or sweep_type_ != "CBC")
    return;
  std::size_t num_workers = 0;
  for (const auto& groupset : groupsets_)
    num_workers = std::max(
      num_workers,
      CBCD_NumSweepWorkers(groupset.angle_agg->GetNumAngleSets(), GetGPUCBCSweepWorkers()));
  // A rank that exchanges fluxes with other ranks also runs one MPI progress thread.
  const std::size_t num_threads = num_workers + (mpi_comm.size() > 1 ? 1 : 0);
  const auto num_cores = GetNumAvailableCores();
  if (num_cores and num_threads > *num_cores)
    log.Log0Warning() << GetName() << ": A GPU CBC sweep uses up to " << num_threads
                      << " threads on each rank, but rank 0 can run on only " << *num_cores
                      << (*num_cores == 1 ? " core" : " cores")
                      << ". Threads that share a core can slow the sweep. Reduce "
                         "gpu_cbc_sweep_workers or bind more cores to each rank.";
}

void
DiscreteOrdinatesProblem::RebuildRuntimeObjects()
{
  // Rebuilding the boundaries and sweep schedulers zeroes the lagged angular fluxes of reflecting
  // boundaries and sweep cycles. They are solution state (e.g. the steady state a transient starts
  // from). Restore them when the boundary types and the slot layouts are unchanged.
  const auto get_boundary_types = [this]
  {
    std::map<uint64_t, LBSBoundaryType> types;
    for (const auto& [bid, boundary] : sweep_boundaries_)
      types.emplace(bid, boundary->GetType());
    return types;
  };
  if (not pending_sweep_rebuild_)
  {
    auto saved = std::make_unique<PendingSweepRebuild>();
    saved->boundary_types = get_boundary_types();
    saved->delayed_psi = SaveOldDelayedPsi(groupsets_);
    pending_sweep_rebuild_ = std::move(saved);
  }

  LBSProblem::RebuildRuntimeObjects();
  InitializeSourceFunction();
  InitializeBoundaries();
  RebuildBoundaryRuntimeData();
  // After the boundaries, which can reorder the directions of the angle sets on GPUs.
  UpdateAngularFluxStorage();
  // Build the diffusion acceleration operators with the time absorption of the current mode.
  dsa_time_absorption_scale_ = ComputeDSATimeAbsorptionScale();
  BuildDSAVoidDiffusionCoefficients();
  for (auto& groupset : groupsets_)
  {
    WGDSA::CleanUp(groupset);
    TGDSA::CleanUp(groupset);
    WGDSA::Init(*this, groupset);
    TGDSA::Init(*this, groupset);
  }
  InitializeSolverSchemes();

  // New time-dependent boundaries are evaluated at time zero; evaluate them at the problem time.
  SetTime(time_);

  if (get_boundary_types() == pending_sweep_rebuild_->boundary_types)
    RestoreOldDelayedPsi(groupsets_, pending_sweep_rebuild_->delayed_psi);
  pending_sweep_rebuild_.reset();
}

void
DiscreteOrdinatesProblem::BuiltinSource::operator()(const LBSGroupset& groupset,
                                                    const GroupsetBlockedSpan<double>& q,
                                                    const GroupsetBlockedSpan<const double>& phi,
                                                    SourceFlags flags) const
{
  (*function)(groupset, q, phi, flags);
}

void
DiscreteOrdinatesProblem::InitializeSourceFunction()
{
  // The emission is solution state, like the flux it comes from: a rebuild keeps it unless the
  // couplings change.
  auto annihilations = options_.csda_enabled
                         ? FindCSDAAnnihilations(GetBlockID2XSMap(), num_groups_, particle_types_)
                         : std::vector<CSDAAnnihilation>{};
  if (annihilations != csda_annihilations_ or
      csda_annihilation_source_.size() != annihilations.size())
    csda_annihilation_source_.assign(annihilations.size(),
                                     std::vector<double>(discretization_->GetNumLocalNodes(), 0.0));
  csda_annihilations_ = std::move(annihilations);

  if (active_set_source_function_ and not IsBuiltinSource(active_set_source_function_))
    return;

  if (IsTimeDependent())
    SetActiveSetSourceFunction(BuiltinSource{std::make_shared<TransientSourceFunction>(*this)});
  else
    SetActiveSetSourceFunction(BuiltinSource{std::make_shared<SourceFunction>(*this)});
}

void
DiscreteOrdinatesProblem::UpdateCSDAAnnihilationSource(const LBSGroupset& groupset)
{
  for (size_t a = 0; a < csda_annihilations_.size(); ++a)
  {
    const auto& coupling = csda_annihilations_[a];
    const auto g_pos = coupling.positron_group;
    if (g_pos < groupset.first_group or g_pos > groupset.last_group)
      continue;

    auto& source = csda_annihilation_source_[a];
    const auto phi = std::as_const(phi_new_local_).Block(flux_moment_layout_.GetGroupBlock(g_pos));
    for (const auto& cell : grid_->GetLocalCells())
    {
      const auto& transport_view = cell_transport_views_[cell->local_id];
      const auto& stopping_power = block_id_to_xs_map_.at(cell->block_id)->GetStoppingPower();
      const auto& cutoffs = coupling.material_cutoffs.at(cell->block_id);
      for (int i = 0; i < transport_view.GetNumNodes(); ++i)
      {
        // Positrons leaving each cutoff of the cell's material, two photons each. The problem-wide
        // block lies in one groupset, so every cutoff group is in the flux block of g_pos.
        const auto node = discretization_->MapDOFLocal(*cell, i);
        double emission = 0.0;
        for (const auto& [g, width] : cutoffs)
        {
          const double phi_e = phi_e_new_local_[cell->local_id * num_groups_ + g];
          emission +=
            2.0 * stopping_power[g] * (phi[transport_view.MapBlockDOF(i, 0, g)] / width - phi_e);
        }
        source[node] = emission;
      }
    }
  }
}

void
DiscreteOrdinatesProblem::InitializeFCS()
{
  CALI_CXX_MARK_SCOPE("InitializeFCS");

  if (uncollided_flux_file_.empty())
    return;

  const auto& file_name = uncollided_flux_file_;
  log.Log0() << "Checking uncollided flux file \"" << file_name << "\"";

  // Each rank reads and checks the file on its own. A failure on any rank is raised on every rank,
  // so that none continues into the collective setup that follows, and the data is kept only when
  // every rank has read it. The cell count of the whole mesh is taken first, since the read must
  // make no MPI calls: a rank that fails before it would not reach the reduction of its peers.
  const auto global_cell_count = grid_->GetGlobalNumberOfCells();
  UncollidedFluxData data;
  RunWithCollectiveErrors<std::invalid_argument>(
    [&]
    {
      data = DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*this, file_name, global_cell_count);
      // A problem whose groups have particle types splits the uncollided rates by species, which
      // needs them per group.
      const bool typed =
        std::any_of(particle_types_.begin(),
                    particle_types_.end(),
                    [](const ParticleType type) { return type != ParticleType::UNKNOWN; });
      OpenSnInvalidArgumentIf(
        typed and (data.source_rate_by_group.empty() or data.outflow_rate_by_group.empty()),
        GetName() + ": the uncollided flux file \"" + file_name +
          "\" holds no source and outflow rates by group, which a problem "
          "whose groups have particle types needs to split them by species. "
          "Regenerate the file.");
      // The rates of a species are summed over its groups in group order, as ComputeBalanceTable
      // sums them. Each rate is finite, but the sum over the groups of one species can overflow
      // even when the sum over all groups does not.
      if (typed)
        for (const auto& [rates, dataset] :
             {std::pair{&data.source_rate_by_group, "production by group"},
              std::pair{&data.outflow_rate_by_group, "out-flow by group"}})
        {
          std::map<ParticleType, double> species_sums;
          for (unsigned int g = 0; g < num_groups_; ++g)
            species_sums[particle_types_[g]] += (*rates)[g];
          for (const auto& [type, sum] : species_sums)
            OpenSnInvalidArgumentIf(not std::isfinite(sum),
                                    GetName() + ": the uncollided \"" + dataset + "\" in \"" +
                                      file_name +
                                      "\" sums to a value that is not finite over the " +
                                      ParticleTypeName(type) + " groups.");
        }
    });
  uncollided_source_rate_ = data.source_rate;
  uncollided_outflow_rate_ = data.outflow_rate;
  uncollided_source_rate_by_group_ = std::move(data.source_rate_by_group);
  uncollided_outflow_rate_by_group_ = std::move(data.outflow_rate_by_group);
  // The later reads of the file stream the flux moments with this count, so that they make no MPI
  // calls either: the solvers read them inside rank-local work whose failure they report on every
  // rank.
  uncollided_global_cell_count_ = global_cell_count;
  // The sweeps apply no boundary source: the uncollided flux holds the particles that enter through
  // the boundaries. The steady-state solver passes the first-collision source in the source
  // moments, see AddFirstCollisionSourceToQMoments.
  options_.use_src_moments = true;

  log.Log0() << "Successfully checked uncollided flux file \"" << file_name << "\""
             << " (groups=" << data.num_groups << ", max moment order=" << data.max_moment_order
             << ", global cells=" << data.global_cell_count << ")";
}

void
DiscreteOrdinatesProblem::AddFirstCollisionSourceToQMoments()
{
  if (not HasUncollidedFlux())
    return;
  log.Log0() << "Building the first-collision source from \"" << uncollided_flux_file_ << "\"";
  const auto q = q_moments_local_.Data();
  DiscreteOrdinatesProblemIO::ReadUncollidedFlux(
    *this,
    uncollided_flux_file_,
    uncollided_global_cell_count_,
    [this, q](const unsigned int moment,
              const std::uint64_t cell_local_id,
              const unsigned int node,
              const std::span<const double> uncollided)
    {
      const auto& transport_view = cell_transport_views_[cell_local_id];
      for (const auto& groupset : groupsets_)
      {
        // The groups of a groupset are contiguous at a node and moment.
        const auto offset = transport_view.MapDOF(node, moment, groupset.first_group);
        AddFirstCollisionSource(cell_local_id,
                                moment,
                                uncollided,
                                groupset.first_group,
                                q.subspan(offset, groupset.GetNumGroups()));
      }
    });
}

void
DiscreteOrdinatesProblem::CheckUncollidedFluxComplete() const
{
  OpenSnLogicalErrorIf(uncollided_flux_partial_,
                       GetName() +
                         ": an earlier read of the uncollided flux file failed after it "
                         "had changed some flux moments on rank " +
                         std::to_string(opensn::mpi_comm.rank()) +
                         ", so the flux moments are not valid.");
}

void
DiscreteOrdinatesProblem::AddUncollidedFluxToPhi(const double sign)
{
  // The moments are added as the reader visits them. The flag stays set if a read fails, so that
  // later calls do not apply the moments again on top of a partial update.
  uncollided_flux_partial_ = true;
  const auto phi_new = phi_new_local_.Data();
  DiscreteOrdinatesProblemIO::ReadUncollidedFlux(
    *this,
    uncollided_flux_file_,
    uncollided_global_cell_count_,
    [this, phi_new, sign](const unsigned int moment,
                          const std::uint64_t cell_local_id,
                          const unsigned int node,
                          const std::span<const double> uncollided)
    {
      const auto& transport_view = cell_transport_views_[cell_local_id];
      for (unsigned int g = 0; g < num_groups_; ++g)
        phi_new[transport_view.MapDOF(node, moment, g)] += sign * uncollided[g];
    });
  uncollided_flux_partial_ = false;
}

void
DiscreteOrdinatesProblem::AddFirstCollisionSource(const std::uint64_t cell_local_id,
                                                  const unsigned int moment,
                                                  const std::span<const double> uncollided,
                                                  const unsigned int first_group,
                                                  const std::span<double> destination) const
{
  const auto ell = groupsets_.front().quadrature->GetMomentToHarmonicsIndexMap()[moment].ell;
  const auto& transport_view = cell_transport_views_[cell_local_id];
  const auto& xs = transport_view.GetXS();
  // In adjoint mode the first-collision source of the adjoint uncollided flux uses the transposed
  // transfer and production matrices, as the adjoint transport sweep does.
  const bool adjoint = options_.adjoint;
  const auto& transfer_matrices = xs.GetTransferMatrices(adjoint);
  const bool fission = ell == 0 and xs.IsFissionable();
  // The first-collision fission source includes delayed production as the transport fission
  // source does.
  const bool delayed = fission and UseDelayedNeutronProduction(*this);
  for (std::size_t k = 0; k < destination.size(); ++k)
  {
    const auto g = first_group + k;
    double rhs = 0.0;
    // A material can have more groups than the problem. Omitted groups have no flux.
    if (ell < transfer_matrices.size())
      for (const auto& [_, gp, sigma_sm] : transfer_matrices[ell].Row(g))
        if (gp < num_groups_)
          rhs += sigma_sm * uncollided[gp];

    if (fission)
    {
      const auto& production = xs.GetProductionMatrix(adjoint)[g];
      for (size_t gp = 0; gp < num_groups_; ++gp)
        rhs += production[gp] * uncollided[gp];

      if (delayed)
        for (size_t gp = 0; gp < num_groups_; ++gp)
          rhs += (adjoint ? ComputeDelayedFissionProduction(xs, gp, g)
                          : ComputeDelayedFissionProduction(xs, g, gp)) *
                 uncollided[gp];
    }
    destination[k] += rhs;
  }
}

bool
DiscreteOrdinatesProblem::RemoveUncollidedFlux()
{
  CheckUncollidedFluxComplete();
  if (not uncollided_flux_applied_)
    return false;

  AddUncollidedFluxToPhi(-1.0);
  uncollided_flux_applied_ = false;
  return true;
}

const AAHCellSweepData&
DiscreteOrdinatesProblem::GetAAHCellSweepData()
{
  if (not aah_cell_sweep_data_)
    aah_cell_sweep_data_ = std::make_unique<AAHCellSweepData>(
      *grid_, *discretization_, unit_cell_matrices_, cell_transport_views_);
  return *aah_cell_sweep_data_;
}

std::shared_ptr<MassWeightedSourceStorage>
DiscreteOrdinatesProblem::GetMassWeightedSourceStorage()
{
  if (not mass_weighted_source_storage_)
    mass_weighted_source_storage_ = std::make_shared<MassWeightedSourceStorage>(opensn_num_threads);
  return mass_weighted_source_storage_;
}

void
DiscreteOrdinatesProblem::FreeMassWeightedSource()
{
  if (mass_weighted_source_storage_)
    mass_weighted_source_storage_->Free();
}

void
DiscreteOrdinatesProblem::ComputeFluxFromUncollided()
{
  CheckUncollidedFluxComplete();
  if (uncollided_flux_applied_)
    return;

  AddUncollidedFluxToPhi(1.0);
  uncollided_flux_applied_ = true;
}

void
DiscreteOrdinatesProblem::SetSweepChunkMode(SweepChunkMode mode)
{
  const auto current_mode = sweep_chunk_mode_.value_or(SweepChunkMode::DEFAULT);
  if (current_mode == mode)
    return;

  sweep_chunk_mode_ = mode;
  if (discretization_)
    UpdateAngularFluxStorage();
}

void
DiscreteOrdinatesProblem::InitializeSolverSchemes()
{
  CALI_CXX_MARK_SCOPE("InitializeSolverSchemes");
  auto solver_scheme =
    BuildSolvers(*this,
                 active_set_source_function_,
                 [this](LBSGroupset& groupset) { return SetSweepChunk(groupset); });
  ags_solver_ = std::move(solver_scheme.ags_solver);
  wgs_contexts_ = std::move(solver_scheme.wgs_contexts);
  wgs_solvers_ = std::move(solver_scheme.wgs_solvers);
  max_groupset_size_ = solver_scheme.max_groupset_size;
  max_level_size_ = solver_scheme.max_level_size;
  max_angleset_size_ = solver_scheme.max_angleset_size;

  // The within-groupset solver of the groupset whose flux block is last views phi_old and phi_new
  // as its solution and right-hand-side vectors. Those vectors also hold the groupset's delayed
  // angular unknowns, which the tail after the last block provides. The sweep schedulers built
  // above allocate the delayed storage that the count reads. The count is collective on first use
  // and every rank calls it.
  const auto last_block = flux_moment_layout_.GetNumBlocks() - 1;
  for (const auto& groupset : groupsets_)
  {
    if (GetFluxBlock(groupset) != last_block or not groupset.angle_agg)
      continue;
    const auto num_delayed_psi = groupset.angle_agg->GetNumDelayedAngularDOFs().first;
    phi_old_local_.ReserveTail(num_delayed_psi);
    phi_new_local_.ReserveTail(num_delayed_psi);
  }
}

void
DiscreteOrdinatesProblem::SetWGSSolveSettings(const size_t groupset_id,
                                              const unsigned int max_iterations,
                                              const double residual_tolerance)
{
  auto& groupset = groupsets_.at(groupset_id);
  groupset.max_iterations = max_iterations;
  groupset.residual_tolerance = residual_tolerance;
  // Classic Richardson reads the groupset settings in each solve; a PETSc solver copies them at
  // construction.
  if (auto petsc_solver = std::dynamic_pointer_cast<PETScLinearSolver>(GetWGSSolver(groupset_id)))
  {
    auto& tolerance_options = petsc_solver->GetToleranceOptions();
    tolerance_options.maximum_iterations = static_cast<PetscInt>(max_iterations);
    tolerance_options.residual_absolute = residual_tolerance;
    petsc_solver->ApplyToleranceOptions();
  }
}

ScopedRestore
DiscreteOrdinatesProblem::PreserveTransportSolveSettings()
{
  std::vector<std::pair<unsigned int, double>> saved;
  saved.reserve(groupsets_.size());
  for (const auto& groupset : groupsets_)
    saved.emplace_back(groupset.max_iterations, groupset.residual_tolerance);
  return ScopedRestore(
    [this, saved]
    {
      for (std::size_t gs = 0; gs < saved.size(); ++gs)
        SetWGSSolveSettings(gs, saved[gs].first, saved[gs].second);
    });
}

void
DiscreteOrdinatesProblem::SetTimeDependentMode()
{
  SetTimeDependentMode(1.0);
}

void
DiscreteOrdinatesProblem::SetTimeDependentMode(double reconstruction_keff)
{
  OpenSnInvalidArgumentIf(not std::isfinite(reconstruction_keff) or reconstruction_keff <= 0.0,
                          GetName() + ": reconstruction keff must be finite and positive.");
  ResetMode(SweepChunkMode::TIME_DEPENDENT, reconstruction_keff);
}

void
DiscreteOrdinatesProblem::SetSteadyStateMode()
{
  ResetMode(SweepChunkMode::STEADY_STATE);
}

void
DiscreteOrdinatesProblem::ReconstructAngularFluxFromSteadyState(double reconstruction_keff)
{
  // Cache converged steady-state flux moments
  const auto CopyOf = [](std::span<const double> values)
  { return std::vector<double>(values.begin(), values.end()); };
  const auto phi_new_ref = CopyOf(phi_new_local_.Data());
  const auto phi_old_ref = CopyOf(phi_old_local_.Data());

  // Rebuilding the solver schemes resets the lagged angular fluxes. Keep the converged ones.
  const auto saved_delayed_psi_old = SaveOldDelayedPsi(groupsets_);

  // A stored psi is the initial transient state. Rebuilding it from phi with the current operator
  // would not reproduce it (e.g. after an XS change or a 1/k-scaled solve). Reconstruct only if
  // no psi is stored.
  std::vector<std::vector<double>> saved_psi_new(groupsets_.size());
  double local_psi_sum_sq = 0.0;
  for (size_t gs = 0; gs < groupsets_.size(); ++gs)
  {
    saved_psi_new[gs] = psi_new_local_->GetNodalVector(gs);
    const auto& psi_gs = saved_psi_new[gs];
    local_psi_sum_sq += std::inner_product(psi_gs.begin(), psi_gs.end(), psi_gs.begin(), 0.0);
  }
  double psi_sum_sq = 0.0;
  mpi_comm.all_reduce(local_psi_sum_sq, psi_sum_sq, mpi::op::sum<double>());
  const bool have_stored_psi = psi_sum_sq > 0.0;

  ReinitializeSolverSchemes();
  RestoreOldDelayedPsi(groupsets_, saved_delayed_psi_old);

  if (have_stored_psi)
  {
    for (size_t gs = 0; gs < groupsets_.size(); ++gs)
      psi_new_local_->SetNodalVector(gs, saved_psi_new[gs]);
    phi_new_local_.Assign(phi_new_ref);
    phi_old_local_.Assign(phi_old_ref);
    return;
  }

  // The reconstruction sweeps with the steady-state sources, which may include source moments.
  RequireSourceMoments();

  // Rebuild psi from the steady-state phi, iterating the lagged fluxes with phi/q fixed. The
  // transient time term uses this psi, so converge it tightly.
  constexpr int max_reconstruction_passes = 500;
  constexpr double lagged_psi_rel_tol = 1.0e-12;
  const auto q_moments_ref = CopyOf(q_moments_local_.Data());
  bool lagged_psi_converged = false;
  for (int pass = 0; pass < max_reconstruction_passes; ++pass)
  {
    double dpsi_local_sum_sq = 0.0;
    double psi_local_sum_sq = 0.0;

    for (size_t gsid = 0; gsid < GetNumWGSSolvers(); ++gsid)
    {
      auto wgs_solver = GetWGSSolver(gsid);
      OpenSnLogicalErrorIf(not wgs_solver,
                           GetName() +
                             ": Null WGS solver while reconstructing angular flux solution.");
      auto wgs_context = std::dynamic_pointer_cast<SweepWGSContext>(wgs_solver->GetContext());
      OpenSnLogicalErrorIf(
        not wgs_context,
        GetName() + ": Cast to SweepWGSContext failed while reconstructing angular flux solution.");

      const auto delayed_psi_old =
        wgs_context->groupset.angle_agg->GetOldDelayedAngularDOFsAsSTLVector();

      // Hold phi at the steady-state value. The source function accumulates, so start from zero.
      ZeroQMoments();
      phi_old_local_.Assign(phi_new_ref);
      // Add the 1/k-scaled fission source here if necessary and exclude fission below.
      const bool scale_fission = reconstruction_keff != 1.0;
      if (scale_fission)
      {
        active_set_source_function_(
          wgs_context->groupset,
          q_moments_local_.Blocks(),
          GroupsetBlockedSpan<const double>(phi_new_ref, flux_moment_layout_),
          APPLY_WGS_FISSION_SOURCES | APPLY_AGS_FISSION_SOURCES);
        ScaleQMoments(1.0 / reconstruction_keff);
      }
      try
      {
        const auto scopes =
          WGSContext::OverrideSourceScopes(*this,
                                           [scale_fission](SourceFlags& lhs, SourceFlags& rhs)
                                           {
                                             if (not scale_fission)
                                               return;
                                             for (auto* scope : {&lhs, &rhs})
                                             {
                                               scope->Unset(APPLY_WGS_FISSION_SOURCES);
                                               scope->Unset(APPLY_AGS_FISSION_SOURCES);
                                             }
                                           });
        wgs_context->RebuildAngularFluxFromConvergedPhi(false, false);
      }
      catch (...)
      {
        q_moments_local_.Assign(q_moments_ref);
        phi_new_local_.Assign(phi_new_ref);
        phi_old_local_.Assign(phi_old_ref);
        throw;
      }

      const auto delayed_psi_new =
        wgs_context->groupset.angle_agg->GetNewDelayedAngularDOFsAsSTLVector();
      OpenSnLogicalErrorIf(delayed_psi_new.size() != delayed_psi_old.size(),
                           GetName() + ": Lagged angular DOF size mismatch during reconstruction.");

      for (size_t i = 0; i < delayed_psi_new.size(); ++i)
      {
        const double dpsi = delayed_psi_new[i] - delayed_psi_old[i];
        dpsi_local_sum_sq += dpsi * dpsi;
        psi_local_sum_sq += delayed_psi_new[i] * delayed_psi_new[i];
      }

      // psi_old <- psi_new
      wgs_context->groupset.angle_agg->SetOldDelayedAngularDOFsFromSTLVector(delayed_psi_new);
    }

    double dpsi_sum_sq = 0.0;
    double psi_sum_sq = 0.0;
    mpi_comm.all_reduce(dpsi_local_sum_sq, dpsi_sum_sq, mpi::op::sum<double>());
    mpi_comm.all_reduce(psi_local_sum_sq, psi_sum_sq, mpi::op::sum<double>());
    const double dpsi_norm = std::sqrt(dpsi_sum_sq);
    const double psi_norm = std::sqrt(psi_sum_sq);
    const double rel_change = (psi_norm > 0.0) ? dpsi_norm / psi_norm : dpsi_norm;
    if (rel_change < lagged_psi_rel_tol)
    {
      lagged_psi_converged = true;
      break;
    }
  }
  if (not lagged_psi_converged)
    log.Log0Warning() << GetName()
                      << ": Lagged angular-flux reconstruction reached iteration limit ("
                      << max_reconstruction_passes << ") without converging " << lagged_psi_rel_tol;
  q_moments_local_.Assign(q_moments_ref);

  // If the operator changed, the rebuilt psi need not reproduce the saved phi. Rescale per node
  // and group to preserve it.
  double local_max_correction = 0.0;
  double local_max_phi = 0.0;
  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto& view = cell_transport_views_[cell->local_id];
    for (const auto& groupset : groupsets_)
    {
      auto& psi = *psi_new_local_;
      const auto gs = groupset.id;
      const auto& quad = *groupset.quadrature;
      const auto num_groups = groupset.GetNumGroups();
      const double weight_sum = quad.GetWeightSum();
      for (int i = 0; i < view.GetNumNodes(); ++i)
      {
        for (unsigned int g = 0; g < num_groups; ++g)
        {
          const double target = phi_new_ref[view.MapDOF(i, 0, groupset.first_group + g)];
          double reconstructed = 0.0;
          for (size_t n = 0; n < quad.GetNumAngles(); ++n)
            reconstructed += quad.GetWeight(n) * psi.Get(cell->local_id, n, gs, g, i);
          local_max_correction = std::max(local_max_correction, std::abs(target - reconstructed));
          local_max_phi = std::max(local_max_phi, std::abs(target));
          const double scale = reconstructed != 0.0 ? target / reconstructed : 0.0;
          for (size_t n = 0; n < quad.GetNumAngles(); ++n)
          {
            auto& value = psi.Get(cell->local_id, n, gs, g, i);
            value = std::isfinite(scale) and scale > 0.0 ? value * scale : target / weight_sum;
          }
        }
      }
    }
  }
  double max_correction = 0.0;
  double max_phi = 0.0;
  mpi_comm.all_reduce(local_max_correction, max_correction, mpi::op::max<double>());
  mpi_comm.all_reduce(local_max_phi, max_phi, mpi::op::max<double>());
  if (max_correction > 1.0e-8 * max_phi)
    log.Log0Warning() << GetName()
                      << ": Angular-flux reconstruction required a scalar-flux correction "
                         "(maximum correction / maximum saved scalar flux = "
                      << (max_phi > 0.0 ? max_correction / max_phi
                                        : std::numeric_limits<double>::infinity())
                      << "). The saved scalar flux is preserved at each node and group; "
                         "the angular distribution and higher moments are approximate.";

  // Restore the cached steady-state flux moments.
  phi_new_local_.Assign(phi_new_ref);
  phi_old_local_.Assign(phi_old_ref);
}

void
DiscreteOrdinatesProblem::ResetMode(SweepChunkMode target_mode, double reconstruction_keff)
{
  OpenSnInvalidArgumentIf(target_mode == SweepChunkMode::DEFAULT,
                          GetName() + ": The target sweep chunk mode cannot be the default mode.");

  // Current configured sweep mode (or Default if no explicit mode has been selected yet).
  const auto active_mode = sweep_chunk_mode_.value_or(SweepChunkMode::DEFAULT);

  ValidateChange(sweep_chunk_mode_, std::optional<SweepChunkMode>(target_mode));

  if (active_mode == target_mode)
    return;

  if (target_mode == SweepChunkMode::TIME_DEPENDENT)
    ReconstructAngularFluxFromSteadyState(reconstruction_keff);

  SetSweepChunkMode(target_mode);

  // The user's boundaries and sources are kept.
  if (active_mode != SweepChunkMode::DEFAULT or target_mode == SweepChunkMode::TIME_DEPENDENT)
    RebuildRuntimeObjects();
}

void
DiscreteOrdinatesProblem::SetSaveAngularFlux(bool save)
{
  ValidateChange(options_.save_angular_flux, save);
  options_.save_angular_flux = save;
  RebuildRuntimeObjects();
}

void
DiscreteOrdinatesProblem::SetTime(double time)
{
  LBSProblem::SetTime(time);
  if (has_time_dependent_boundaries_)
  {
    for (const auto& [_, boundary] : sweep_boundaries_)
    {
      boundary->SetEvaluationTime(time_);
      boundary->UpdateBoundaryFlux(groupsets_);
    }
    if (use_gpus_)
    {
      for (const auto& groupset : groupsets_)
        UploadDeviceBoundarySources(groupset.id);
    }
  }
}

void
DiscreteOrdinatesProblem::ReinitializeSolverSchemes()
{
  InitializeSolverSchemes();
}

double
DiscreteOrdinatesProblem::ComputeDSATimeAbsorptionScale() const
{
  return IsTimeDependent() ? 1.0 / (GetTheta() * GetTimeStep()) : 0.0;
}

std::vector<double>
DiscreteOrdinatesProblem::GetDSADiffusionCoefficient(const MultiGroupXS& xs) const
{
  auto diffusion_coeff = xs.GetDiffusionCoefficient(options_.adjoint);
  const auto it = dsa_void_length_.find(&xs);
  if (it == dsa_void_length_.end())
    return diffusion_coeff;
  // The void groups are taken from the current cross sections, which can change in place.
  const auto& sigma_tr = xs.GetSigmaTransport(options_.adjoint);
  for (size_t g = 0; g < diffusion_coeff.size(); ++g)
    if (std::fabs(sigma_tr[g]) < options_.dsa_void_sigma_tr)
      diffusion_coeff[g] = it->second;
  return diffusion_coeff;
}

void
DiscreteOrdinatesProblem::BuildDSAVoidDiffusionCoefficients()
{
  dsa_void_length_.clear();

  // The materials, numbered in the order of their first block id so that every rank agrees.
  std::vector<const MultiGroupXS*> materials;
  std::map<unsigned int, size_t> block_material;
  for (const auto& [block_id, xs] : block_id_to_xs_map_)
  {
    const auto it = std::find(materials.begin(), materials.end(), xs.get());
    block_material[block_id] = static_cast<size_t>(it - materials.begin());
    if (it == materials.end())
      materials.push_back(xs.get());
  }

  const size_t num_materials = materials.size();
  const double sigma_tr_min = options_.dsa_void_sigma_tr;
  std::vector<char> has_void_group(num_materials, 0);
  for (size_t m = 0; m < num_materials; ++m)
    for (const double sigma_tr : materials[m]->GetSigmaTransport(options_.adjoint))
      if (std::fabs(sigma_tr) < sigma_tr_min)
        has_void_group[m] = 1;
  // Every rank has the same materials, so every rank returns here or none does.
  if (std::none_of(has_void_group.begin(), has_void_group.end(), [](char v) { return v != 0; }))
    return;

  // Connected regions of the cells of each void material. Two cells of the same material that
  // share a face are in the same region. A region is labeled with the smallest global id of its
  // cells. The local cells are joined first, and the labels then cross partition boundaries, one
  // partition per round, until no label changes on any rank.
  const auto& local_cells = grid_->GetLocalCells();
  const auto material_of = [&](const Cell& cell) { return block_material.at(cell.block_id); };
  const auto is_void_cell = [&](const Cell& cell)
  { return has_void_group[material_of(cell)] != 0; };

  std::vector<std::uint32_t> parent(local_cells.size());
  std::iota(parent.begin(), parent.end(), 0);
  const auto find = [&parent](std::uint32_t i)
  {
    while (parent[i] != i)
    {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };

  // Faces to a ghost cell of the same material: (local cell id, ghost global id). The local cells
  // that the partition of each such ghost needs the labels of.
  std::vector<std::pair<std::uint32_t, uint64_t>> ghost_links;
  std::map<int, std::set<std::uint32_t>> cells_to_send;
  for (const auto& cell : local_cells)
  {
    if (not is_void_cell(*cell))
      continue;
    const size_t m = material_of(*cell);
    for (const auto& face : cell->faces)
    {
      if (not face.has_neighbor)
        continue;
      const auto& neighbor = grid_->GetGlobalCell(face.neighbor_id);
      if (material_of(neighbor) != m)
        continue;
      if (grid_->IsCellLocal(face.neighbor_id))
      {
        const auto a = find(cell->local_id);
        const auto b = find(neighbor.local_id);
        if (a != b)
          parent[std::max(a, b)] = std::min(a, b);
      }
      else
      {
        ghost_links.emplace_back(cell->local_id, face.neighbor_id);
        cells_to_send[neighbor.partition_id].insert(cell->local_id);
      }
    }
  }

  std::vector<uint64_t> label(local_cells.size(), std::numeric_limits<uint64_t>::max());
  for (const auto& cell : local_cells)
    if (is_void_cell(*cell))
    {
      auto& root_label = label[find(cell->local_id)];
      root_label = std::min(root_label, cell->global_id);
    }

  // The number of rounds grows with the number of partitions that a region crosses, so the rounds
  // exchange labels only with the neighboring partitions. One exchange of global ids first tells
  // each partition which ghost cells the labels from each neighbor belong to, in the order they
  // are sent.
  std::map<int, std::vector<uint64_t>> ids_to_send;
  for (const auto& [partition, cell_ids] : cells_to_send)
    for (const auto local_id : cell_ids)
      ids_to_send[partition].push_back(local_cells[local_id]->global_id);
  const auto ids_to_receive = MapAllToAll(ids_to_send);
  std::unordered_map<uint64_t, size_t> ghost_slot;
  std::vector<std::pair<int, size_t>> receive_ranges; // (partition, offset)
  size_t num_received = 0;
  for (const auto& [partition, ids] : ids_to_receive)
  {
    receive_ranges.emplace_back(static_cast<int>(partition), num_received);
    for (const auto id : ids)
      ghost_slot.emplace(id, num_received++);
  }
  // Every same-material face to a ghost cell has a matching face on the ghost's partition, which
  // therefore sends the ghost's label. The check is agreed on by all ranks, so that none of them
  // is left waiting in the rounds below.
  std::vector<std::pair<std::uint32_t, size_t>> ghost_link_slots;
  ghost_link_slots.reserve(ghost_links.size());
  int missing_ghost = 0;
  for (const auto& [local_id, ghost_id] : ghost_links)
  {
    const auto it = ghost_slot.find(ghost_id);
    if (it == ghost_slot.end())
      missing_ghost = 1;
    else
      ghost_link_slots.emplace_back(local_id, it->second);
  }
  int any_missing_ghost = 0;
  mpi_comm.all_reduce(missing_ghost, any_missing_ghost, mpi::op::max<int>());
  OpenSnLogicalErrorIf(any_missing_ghost != 0,
                       GetName() +
                         ": DSA void diffusion: a partition received no label for a ghost cell of "
                         "a void region. The face neighbors of the mesh are not symmetric.");

  const mpi::Tag label_tag(0);
  std::vector<uint64_t> ghost_labels(num_received);
  std::map<int, std::vector<uint64_t>> labels_to_send;
  std::vector<mpi::Request> requests;
  while (true)
  {
    requests.clear();
    for (size_t r = 0; r < receive_ranges.size(); ++r)
    {
      const auto [partition, offset] = receive_ranges[r];
      const size_t end =
        r + 1 < receive_ranges.size() ? receive_ranges[r + 1].second : ghost_labels.size();
      requests.push_back(mpi_comm.irecv(
        partition, label_tag, ghost_labels.data() + offset, static_cast<int>(end - offset)));
    }
    for (const auto& [partition, cell_ids] : cells_to_send)
    {
      auto& labels = labels_to_send[partition];
      labels.clear();
      for (const auto local_id : cell_ids)
        labels.push_back(label[find(local_id)]);
      requests.push_back(mpi_comm.isend(partition, label_tag, labels));
    }
    mpi::wait_all(requests);

    int changed = 0;
    for (const auto& [local_id, slot] : ghost_link_slots)
    {
      auto& root_label = label[find(local_id)];
      const auto received = ghost_labels[slot];
      if (received < root_label)
      {
        root_label = received;
        changed = 1;
      }
    }
    int any_changed = 0;
    mpi_comm.all_reduce(changed, any_changed, mpi::op::max<int>());
    if (any_changed == 0)
      break;
  }

  // Volume of each region, and the area of its faces that border another material or a boundary
  // that is not reflecting. Each rank adds the faces of its own cells, so every face of a material
  // interface is counted once for each side. The unit integrals carry the radial weight of the
  // coordinate system in both measures (the cell volume and face area of the mesh do not agree in
  // 1D spherical geometry), so V / S is the physical ratio in every geometry.
  const auto& unit_cell_matrices = GetUnitCellMatrices();
  std::map<uint64_t, std::array<double, 3>> local_regions; // label -> (material, V, S)
  for (const auto& cell : local_cells)
  {
    if (not is_void_cell(*cell))
      continue;
    const size_t m = material_of(*cell);
    auto& region = local_regions
                     .try_emplace(label[find(cell->local_id)],
                                  std::array<double, 3>{static_cast<double>(m), 0.0, 0.0})
                     .first->second;
    const auto& cell_matrices = unit_cell_matrices[cell->local_id];
    const size_t num_nodes = discretization_->GetCellMapping(*cell).GetNumNodes();
    for (size_t i = 0; i < num_nodes; ++i)
      region[1] += cell_matrices.intV_shapeI(i);
    for (size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      bool wall = false;
      if (face.has_neighbor)
        wall = material_of(grid_->GetGlobalCell(face.neighbor_id)) != m;
      else
      {
        const auto it = sweep_boundaries_.find(face.neighbor_id);
        wall = it == sweep_boundaries_.end() or not it->second->IsReflecting();
      }
      if (wall)
        for (size_t i = 0; i < num_nodes; ++i)
          region[2] += cell_matrices.intS_shapeI[f](i);
    }
  }

  // The parts of each region go to one rank, its owner, which adds them in rank order. Only the
  // number of regions and the extreme V / S of each material are then reduced over all ranks. The
  // labels are mixed (splitmix64 finalizer) before they are mapped to a rank, because the labels of
  // regularly placed regions on a structured mesh can share a stride with the number of ranks.
  const auto num_ranks = static_cast<uint64_t>(mpi_comm.size());
  const auto owner_of = [num_ranks](uint64_t x)
  {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27U)) * 0x94d049bb133111ebULL;
    x ^= x >> 31U;
    return static_cast<int>(x % num_ranks);
  };
  std::map<int, std::vector<uint64_t>> labels_to_owner;
  std::map<int, std::vector<double>> values_to_owner;
  for (const auto& [region_label, values] : local_regions)
  {
    const auto owner = owner_of(region_label);
    labels_to_owner[owner].push_back(region_label);
    auto& owner_values = values_to_owner[owner];
    owner_values.insert(owner_values.end(), values.begin(), values.end());
  }
  const auto received_labels = MapAllToAll(labels_to_owner);
  const auto received_values = MapAllToAll(values_to_owner);
  std::map<uint64_t, std::array<double, 3>> regions;
  for (const auto& [rank, labels] : received_labels)
  {
    const auto& values = received_values.at(rank);
    for (size_t i = 0; i < labels.size(); ++i)
    {
      auto& region = regions.try_emplace(labels[i], std::array<double, 3>{values[3 * i], 0.0, 0.0})
                       .first->second;
      region[1] += values[3 * i + 1];
      region[2] += values[3 * i + 2];
    }
  }

  // A material uses the largest V / S of its regions in all of them. A D well below a region's own
  // V / S can make the iteration diverge, while a larger D only slows it, so the smaller regions of
  // the material get a larger D rather than the large ones a smaller one.
  // Regions without walls (bounded only by reflecting boundaries) are ignored, and a material
  // whose regions all lack walls keeps its own D.
  std::vector<size_t> local_num_regions(num_materials, 0);
  std::vector<double> local_min_length(num_materials, std::numeric_limits<double>::max());
  std::vector<double> local_max_length(num_materials, 0.0);
  for (const auto& [region_label, region] : regions)
  {
    if (region[2] <= 0.0)
      continue;
    const auto m = static_cast<size_t>(region[0]);
    const double length = region[1] / region[2];
    ++local_num_regions[m];
    local_min_length[m] = std::min(local_min_length[m], length);
    local_max_length[m] = std::max(local_max_length[m], length);
  }
  std::vector<size_t> num_regions(num_materials, 0);
  std::vector<double> min_length(num_materials, 0.0);
  std::vector<double> max_length(num_materials, 0.0);
  const auto count = static_cast<int>(num_materials);
  mpi_comm.all_reduce(local_num_regions.data(), count, num_regions.data(), mpi::op::sum<size_t>());
  mpi_comm.all_reduce(local_min_length.data(), count, min_length.data(), mpi::op::min<double>());
  mpi_comm.all_reduce(local_max_length.data(), count, max_length.data(), mpi::op::max<double>());

  for (size_t m = 0; m < num_materials; ++m)
  {
    if (has_void_group[m] == 0 or num_regions[m] == 0)
      continue;
    const auto& xs = *materials[m];
    const double length = max_length[m];
    const auto& sigma_tr = xs.GetSigmaTransport(options_.adjoint);
    const auto num_void_groups =
      std::count_if(sigma_tr.begin(),
                    sigma_tr.end(),
                    [sigma_tr_min](double value) { return std::fabs(value) < sigma_tr_min; });
    log.Log0Verbose1() << "DSA void diffusion: material " << m << " (" << num_regions[m]
                       << " regions, V / S from " << min_length[m] << " to " << max_length[m]
                       << ") uses D = " << length << " in " << num_void_groups
                       << " groups with sigma_tr below " << sigma_tr_min;
    dsa_void_length_.emplace(&xs, length);
  }
}

void
DiscreteOrdinatesProblem::UpdateDSATimeAbsorption()
{
  const double scale = ComputeDSATimeAbsorptionScale();
  if (scale == dsa_time_absorption_scale_)
    return;
  // WGDSA::Init and TGDSA::Init read the scale from the problem, so it is set before the rebuild.
  dsa_time_absorption_scale_ = scale;

  try
  {
    for (auto& groupset : groupsets_)
    {
      if (not(groupset.apply_wgdsa or groupset.apply_tgdsa))
        continue;
      WGDSA::CleanUp(groupset);
      TGDSA::CleanUp(groupset);
      WGDSA::Init(*this, groupset);
      TGDSA::Init(*this, groupset);
    }
  }
  catch (...)
  {
    // Some operators may be rebuilt and others removed. Invalidate the scale (NaN compares unequal
    // to every scale) so that the next call rebuilds all of them.
    dsa_time_absorption_scale_ = std::numeric_limits<double>::quiet_NaN();
    throw;
  }
}

void
DiscreteOrdinatesProblem::UpdateAngularFluxStorage()
{
  // Before BuildRuntimeData has built the storage and the angle sets there is nothing to do.
  if (not psi_new_local_ or
      std::any_of(groupsets_.begin(),
                  groupsets_.end(),
                  [](const LBSGroupset& groupset) { return groupset.angle_agg == nullptr; }))
    return;

  // Keeps the stored values if the angle sets were reordered.
  psi_new_local_->Configure(*grid_, *discretization_, groupsets_);

  // Time-dependent sweeps read psi^n from the angular flux.
  const bool time_dependent =
    (sweep_chunk_mode_.value_or(SweepChunkMode::DEFAULT) == SweepChunkMode::TIME_DEPENDENT);

  for (const auto& groupset : groupsets_)
  {
    const auto gs = groupset.id;
    // Deterministic sweeps rebuild their destinations from the stored angular flux. Device sweeps
    // copy it to the host with the other sweep results.
    // A newly allocated or released angular flux no longer has the recorded boundary inflow.
    if (options_.save_angular_flux or time_dependent or options_.deterministic_sweeps)
    {
      if (not psi_new_local_->IsAllocated(gs))
      {
        psi_new_local_->Allocate(gs);
        ClearBoundaryInflow();
      }
    }
    else
    {
      psi_new_local_->Release(gs);
      ClearBoundaryInflow();
      angular_flux_mixed_ = false;
    }
  }
}

void
DiscreteOrdinatesProblem::ReorientAdjointSolution()
{
  if (not options_.adjoint or adjoint_solution_reoriented_)
    return;
  TransformAdjointSolutionOrientation();
  adjoint_solution_reoriented_ = true;
}

void
DiscreteOrdinatesProblem::RestoreAdjointSolutionOrientation()
{
  if (not options_.adjoint or not adjoint_solution_reoriented_)
    return;
  TransformAdjointSolutionOrientation();
  adjoint_solution_reoriented_ = false;
}

void
DiscreteOrdinatesProblem::NormalizeLoadedAdjointSolutionOrientation(const bool physical_orientation)
{
  adjoint_solution_reoriented_ = physical_orientation;
  RestoreAdjointSolutionOrientation();
}

void
DiscreteOrdinatesProblem::TransformAdjointSolutionOrientation()
{
  CALI_CXX_MARK_SCOPE("ReorientAdjointSolution");

  // Flux moments integrate the angular flux against the spherical harmonics. Evaluating them at
  // opposite directions uses Y_{ell,m}(-Omega) = (-1)^ell Y_{ell,m}(Omega).
  ReverseMomentDirections(phi_new_local_.Data());
  ReverseMomentDirections(phi_old_local_.Data());

  for (const auto& groupset : groupsets_)
  {
    int gs = groupset.id;

    // Angular flux info
    auto& psi = *psi_new_local_;
    const bool have_psi = psi.IsAllocated(gs);

    // Build reversed angle mapping. The angular flux is stored for save_angular_flux and for
    // deterministic sweeps.
    std::map<std::size_t, std::size_t> reversed_angle_map;
    if (have_psi)
    {
      const auto opposite = groupset.quadrature->MapOppositeDirections();
      for (std::size_t idir = 0; idir < opposite.size(); ++idir)
        if (idir < opposite[idir])
          reversed_angle_map[idir] = opposite[idir];
    } // if saving angular flux

    const auto num_gs_groups = groupset.GetNumGroups();

    for (const auto& cell : grid_->GetLocalCells())
    {
      const auto& transport_view = cell_transport_views_[cell->local_id];
      for (int i = 0; i < transport_view.GetNumNodes(); ++i)
      {
        // Reorient angular flux
        if (have_psi)
        {
          for (const auto& [idir, jdir] : reversed_angle_map)
            for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
              std::swap(psi.Get(cell->local_id, idir, gs, gsg, i),
                        psi.Get(cell->local_id, jdir, gs, gsg, i));
        }
      } // for node i
    } // for cell

  } // for groupset
}

void
DiscreteOrdinatesProblem::RecordBoundaryInflow()
{
  ClearBoundaryInflow();
  angular_flux_mixed_ = false;
  // A time step records at t^{n+theta} and stores psi^{n+1}.
  boundary_inflow_at_solution_time_ = not IsTimeDependent() or theta_ == 1.0;
  if (not psi_new_local_)
    return;
  for (size_t gs = 0; gs < groupsets_.size(); ++gs)
    if (not psi_new_local_->IsAllocated(gs))
      return;

  // The boundary types the solve used, which boundary options set later do not change.
  for (const auto& [bid, boundary] : sweep_boundaries_)
    boundary_inflow_types_[bid] = boundary->GetType();

  std::size_t num_slots = 0;
  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto& cell_mapping = discretization_->GetCellMapping(*cell);
    for (unsigned int f = 0; f < cell->faces.size(); ++f)
      if (not cell->faces[f].has_neighbor)
      {
        boundary_inflow_slots_[{cell->local_id, f}] = num_slots;
        num_slots += cell_mapping.GetNumFaceNodes(f);
      }
  }

  boundary_inflow_.resize(groupsets_.size());
  for (const auto& groupset : groupsets_)
  {
    const auto gs = groupset.id;
    const auto& quadrature = *groupset.quadrature;
    const auto num_dirs = quadrature.GetNumAngles();
    const auto num_gs_groups = groupset.GetNumGroups();
    const auto& psi = *psi_new_local_;
    auto& inflow = boundary_inflow_[gs];
    inflow.assign(num_slots * num_dirs * num_gs_groups, 0.0);
    if (sweep_type_ == "CBC" and not boundary_inflow_at_solution_time_)
      TransferDeviceBoundaryData(gs, false);

    std::map<uint64_t, std::vector<std::uint32_t>> reflected_maps;
    for (const auto& cell : grid_->GetLocalCells())
    {
      const auto& cell_mapping = discretization_->GetCellMapping(*cell);
      for (unsigned int f = 0; f < cell->faces.size(); ++f)
      {
        const auto& face = cell->faces[f];
        if (face.has_neighbor)
          continue;
        const auto bid = face.neighbor_id;
        auto& boundary = *sweep_boundaries_.at(bid);
        // After a time step with theta < 1, psi holds psi^{n+1}, while the sweeps used the
        // reflection of psi^{n+theta}. The reflecting boundary still holds that, as it does a
        // boundary source, so it is read like one.
        const std::vector<std::uint32_t>* reflected = nullptr;
        if (boundary.IsReflecting() and boundary_inflow_at_solution_time_)
        {
          auto [it, inserted] = reflected_maps.try_emplace(bid);
          if (inserted)
          {
            std::vector<std::vector<std::uint32_t>> maps;
            boundary.GetReflectedMap(static_cast<int>(gs), maps);
            OpenSnLogicalErrorIf(maps.size() != 1 or maps.front().size() != num_dirs,
                                 "Reflecting boundary " + std::to_string(bid) +
                                   " has no reflection map for groupset " + std::to_string(gs) +
                                   ".");
            it->second = std::move(maps.front());
          }
          reflected = &it->second;
        }

        const auto slot = boundary_inflow_slots_.at({cell->local_id, f});
        for (unsigned int fi = 0; fi < cell_mapping.GetNumFaceNodes(f); ++fi)
        {
          const auto i = cell_mapping.MapFaceNode(f, fi);
          for (unsigned int d = 0; d < num_dirs; ++d)
          {
            if (quadrature.GetOmega(d).Dot(face.normal) >= 0.0)
              continue;
            const auto base = ((slot + fi) * num_dirs + d) * num_gs_groups;
            for (unsigned int g = 0; g < num_gs_groups; ++g)
            {
              if (reflected != nullptr)
                inflow[base + g] = psi.Get(cell->local_id, (*reflected)[d], gs, g, i);
              // With source moments the sweep does not apply the incoming flux of the other
              // boundaries, so the solve used zero.
              else if (options_.use_src_moments and not boundary.IsReflecting())
                inflow[base + g] = 0.0;
              else
              {
                const double* incoming = boundary.PsiIncoming(cell->local_id, f, fi, d, gs, g);
                inflow[base + g] = incoming != nullptr ? *incoming : 0.0;
              }
            }
          }
        }
      }
    }
  }
}

void
DiscreteOrdinatesProblem::ClearBoundaryInflow()
{
  boundary_inflow_slots_.clear();
  boundary_inflow_.clear();
  boundary_inflow_types_.clear();
}

LBSBoundaryType
DiscreteOrdinatesProblem::GetBoundaryInflowType(const uint64_t boundary_id) const
{
  OpenSnLogicalErrorIf(not HasBoundaryInflow(), "No boundary inflow has been recorded.");
  const auto it = boundary_inflow_types_.find(boundary_id);
  OpenSnLogicalErrorIf(it == boundary_inflow_types_.end(),
                       "No boundary inflow has been recorded for boundary " +
                         std::to_string(boundary_id) + ".");
  return it->second;
}

double
DiscreteOrdinatesProblem::GetBoundaryInflow(const unsigned int groupset_id,
                                            const std::uint32_t cell_local_id,
                                            const unsigned int face,
                                            const unsigned int fi,
                                            const unsigned int direction,
                                            const unsigned int gsg) const
{
  OpenSnLogicalErrorIf(not HasBoundaryInflow(), "No boundary inflow has been recorded.");
  const auto& groupset = groupsets_.at(groupset_id);
  const auto num_dirs = groupset.quadrature->GetNumAngles();
  const auto num_gs_groups = groupset.GetNumGroups();
  const auto slot = boundary_inflow_slots_.at({cell_local_id, face});
  return boundary_inflow_.at(groupset_id)
    .at(((slot + fi) * num_dirs + direction) * num_gs_groups + gsg);
}

void
DiscreteOrdinatesProblem::ZeroOutflowBalanceVars(LBSGroupset& groupset)
{
  for (const auto& cell : grid_->GetLocalCells())
    for (int f = 0; f < cell->faces.size(); ++f)
      std::ranges::fill(cell_outflow_views_[cell->local_id].GetWritableFaceGroups(
                          f, groupset.first_group, groupset.GetNumGroups()),
                        0.0);
}

ScopedRestore
DiscreteOrdinatesProblem::OverrideDeviceWGSSweepFlux(std::size_t block, std::span<double> flux)
{
  OpenSnLogicalErrorIf(flux.size() != GetFluxMomentLayout().GetBlockSize(block),
                       "Device sweep flux block extent mismatch.");
  ScopedRestore restore(
    [this, previous = sweep_flux_block_on_device_, view = device_wgs_sweep_flux_]
    {
      sweep_flux_block_on_device_ = previous;
      device_wgs_sweep_flux_ = view;
    });
  sweep_flux_block_on_device_ = block;
  device_wgs_sweep_flux_ = flux;
  return restore;
}

void
DiscreteOrdinatesProblem::AssembleSourceForSweep(const LBSGroupset& groupset,
                                                 SourceFlags flags,
                                                 const SetSourceFunction& host_source,
                                                 bool has_moment_callbacks,
                                                 bool require_host_moments,
                                                 bool zero_base,
                                                 std::optional<double> fission_scale)
{
  const auto AssembleOnHost = [&]
  {
    if (zero_base)
      std::ranges::fill(q_moments_local_.Block(GetFluxBlock(groupset)), 0.0);
    CALI_CXX_MARK_SCOPE("Source");
    if (not fission_scale)
      host_source(groupset, q_moments_local_.Blocks(), phi_old_local_.ConstBlocks(), flags);
    else
    {
      SourceFlags fission_flags;
      for (const auto flag : {APPLY_AGS_FISSION_SOURCES, APPLY_WGS_FISSION_SOURCES})
        if (flags & flag)
        {
          fission_flags |= flag;
          flags.Unset(flag);
        }
      host_source(groupset, q_moments_local_.Blocks(), phi_old_local_.ConstBlocks(), fission_flags);
      for (auto& value : q_moments_local_.Block(GetFluxBlock(groupset)))
        value *= *fission_scale;
      host_source(groupset, q_moments_local_.Blocks(), phi_old_local_.ConstBlocks(), flags);
    }
  };
  if (not use_gpus_)
  {
    AssembleOnHost();
    return;
  }

  const auto* builtin = host_source.target<BuiltinSource>();
  if (builtin and not has_moment_callbacks and not require_host_moments and
      TryDeviceSource(groupset, flags, *builtin->function, zero_base, fission_scale.value_or(1.0)))
    return;

  AssembleOnHost();
}

ScopedRestore
DiscreteOrdinatesProblem::BeginPIFissionSource(std::span<const double> phi, double scale)
{
  CALI_CXX_MARK_SCOPE("Source");
  if (use_gpus_ and active_set_source_function_.target<BuiltinSource>())
    return BeginDevicePIFissionSource(phi, scale);

  ZeroQMoments();
  const GroupsetBlockedSpan<const double> phi_blocks(phi, flux_moment_layout_);
  for (const auto& groupset : groupsets_)
    active_set_source_function_(groupset,
                                q_moments_local_.Blocks(),
                                phi_blocks,
                                APPLY_AGS_FISSION_SOURCES | APPLY_WGS_FISSION_SOURCES);
  ScaleQMoments(scale);
  return ScopedRestore({});
}

void
DiscreteOrdinatesProblem::PublishOutflowForHost() const
{
  if (use_gpus_ and TalliesOutflowOnDevice())
    outflow_bank_.Publish();
}

#ifndef __OPENSN_WITH_GPU__
bool
DiscreteOrdinatesProblem::TryDeviceSource(const LBSGroupset& /*groupset*/,
                                          SourceFlags /*flags*/,
                                          SourceFunction& /*source*/,
                                          bool /*zero_base*/,
                                          double /*fission_scale*/)
{
  return false;
}

ScopedRestore
DiscreteOrdinatesProblem::BeginDevicePIFissionSource(std::span<const double> /*phi*/,
                                                     double /*scale*/)
{
  return ScopedRestore({});
}

void
DiscreteOrdinatesProblem::CheckPIFissionSource()
{
}

void
DiscreteOrdinatesProblem::PrepareDeviceSweep(const LBSGroupset& /*groupset*/)
{
}

void
DiscreteOrdinatesProblem::FinishDeviceSweep(const LBSGroupset& /*groupset*/)
{
}

void
DiscreteOrdinatesProblem::CopyDeviceSourceMomentsToHost(const LBSGroupset& /*groupset*/)
{
}

void
DiscreteOrdinatesProblem::WaitForDeviceSource(caribou::Stream& /*stream*/,
                                              std::uint64_t& /*waited*/)
{
}

#endif

void
DiscreteOrdinatesProblem::ZeroPsi()
{
  ClearBoundaryInflow();
  angular_flux_mixed_ = false;
  if (not psi_new_local_)
    return;
  for (size_t gs = 0; gs < psi_new_local_->GetNumGroupsets(); ++gs)
    psi_new_local_->Zero(gs);
}

void
DiscreteOrdinatesProblem::ZeroIncomingDelayedPsi()
{
  for (auto& groupset : groupsets_)
    if (groupset.angle_agg)
      groupset.angle_agg->ZeroIncomingDelayedPsi();
}

void
DiscreteOrdinatesProblem::ResetDerivedSolutionVectors()
{
  adjoint_solution_reoriented_ = false;
  ZeroPsi();
  ZeroPhiE();
  for (auto& source : csda_annihilation_source_)
    std::fill(source.begin(), source.end(), 0.0);
  ZeroIncomingDelayedPsi();
}

bool
DiscreteOrdinatesProblem::ReadProblemRestartData(hid_t file_id,
                                                 bool allow_transient_initialization_from_steady,
                                                 bool repartitioned,
                                                 std::optional<bool> layout)
{
  // The loaded angular flux has no record of the boundary inflow of the solve that produced it.
  ClearBoundaryInflow();
  restart_replaced_angular_flux_ = false;
  bool angular_flux_replaced = false;
  const bool success =
    DiscreteOrdinatesProblemIO::ReadRestartData(*this,
                                                file_id,
                                                allow_transient_initialization_from_steady,
                                                repartitioned,
                                                angular_flux_replaced,
                                                layout);
  // The ranks agree on it in the reader. RestartDataRead() acts on it once the rest of the restart,
  // the solver's restart data included, has been read on every rank.
  restart_replaced_angular_flux_ = angular_flux_replaced;
  return success;
}

std::vector<LBSProblem::RestartCellwiseVector>
DiscreteOrdinatesProblem::GetRestartCellwiseVectors()
{
  // Only the sweep computes these, so the flux moments do not determine them. The balances, the
  // CSDA field functions, and the source moments use them.
  // Every rank must list the same datasets, so the slope follows csda_enabled, which allocates it,
  // and not the local size.
  std::vector<RestartCellwiseVector> vectors;
  if (options_.csda_enabled)
    vectors.push_back({"csda_energy_slope", phi_e_new_local_, num_groups_, false});
  for (size_t a = 0; a < csda_annihilation_source_.size(); ++a)
    vectors.push_back(
      {"csda_annihilation_source" + std::to_string(a), csda_annihilation_source_[a], 1, true});
  return vectors;
}

void
DiscreteOrdinatesProblem::RestartDataRead()
{
  if (std::exchange(restart_replaced_angular_flux_, false))
    angular_flux_mixed_ = false;
}

bool
DiscreteOrdinatesProblem::WriteProblemRestartData(hid_t file_id) const
{
  return DiscreteOrdinatesProblemIO::WriteRestartData(*this, file_id);
}

bool
DiscreteOrdinatesProblem::IsAngularFluxMixedOnAnyRank() const
{
  bool mixed = angular_flux_mixed_;
  opensn::mpi_comm.all_reduce(mixed, mpi::op::logical_or<bool>());
  return mixed;
}

void
DiscreteOrdinatesProblem::CheckRestartWritable() const
{
  // Collective, so that every rank refuses the write when a failed step marked any of them.
  OpenSnLogicalErrorIf(IsAngularFluxMixedOnAnyRank(),
                       GetName() + ": a time step failed while it overwrote the stored angular "
                                   "flux with the state at the end of the step, so the angular "
                                   "flux mixes two time levels and is not written to a restart. "
                                   "Replace the state first, for example with "
                                   "TransientSolver.Initialize() and initial_state=\"zero\" or "
                                   "restart data.");
}

BalanceTable
DiscreteOrdinatesProblem::ComputeBalanceTable(double scaling_factor)
{
  return opensn::ComputeBalanceTable(*this, scaling_factor);
}

void
DiscreteOrdinatesProblem::ComputeBalance(double scaling_factor)
{
  opensn::ComputeBalance(*this, scaling_factor);
}

void
DiscreteOrdinatesProblem::ZeroPhiE()
{
  std::fill(phi_e_new_local_.begin(), phi_e_new_local_.end(), 0.0);
}
} // namespace opensn
