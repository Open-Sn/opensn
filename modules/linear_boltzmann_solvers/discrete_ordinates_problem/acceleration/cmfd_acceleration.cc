// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_vector_tools.h"
#include "framework/parameters/input_parameters.h"
#include "framework/logging/log.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mpi/mpi_utils.h"
#include "framework/runtime.h"
#include "framework/utils/timer.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/convergence.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iterator>
#include <limits>
#include <numeric>
#include <sstream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{
namespace
{

/// Consecutive skipped corrections after which CMFD warns that it is not accelerating.
constexpr unsigned int persistent_skip_warning_count = 5;
// A coarse-group flux sum within this fraction of the sum of its magnitudes is indistinguishable
// from roundoff, so homogenization falls back to volume weights for that coarse group.
constexpr double homogenization_cancellation_tolerance =
  64.0 * std::numeric_limits<double>::epsilon();
// A coarse linear solve is accepted if its true residual is at most this factor times the
// requested tolerance, max(l_rel_tol * |b|, l_abs_tol).
constexpr double true_residual_factor = 100.0;

// Collective check: throws on every rank if any rank reports a positive count for a failure.
void
ThrowIfAnyRankCounted(const std::vector<std::pair<std::size_t, std::string>>& local_failures)
{
  std::vector<std::size_t> local_counts;
  local_counts.reserve(local_failures.size());
  for (const auto& failure : local_failures)
    local_counts.push_back(failure.first);
  std::vector<std::size_t> counts(local_counts.size(), 0);
  opensn::mpi_comm.all_reduce(local_counts, counts, mpi::op::sum<std::size_t>());
  for (std::size_t i = 0; i < counts.size(); ++i)
    if (counts[i] > 0)
      throw std::logic_error("CMFD homogenization: " + std::to_string(counts[i]) + " " +
                             local_failures[i].second + ".");
}

// Whether an MPI all-to-all buffer of this many values fits the int counts MPI uses.
bool
FitsMPICount(const std::size_t count)
{
  return count <= static_cast<std::size_t>(std::numeric_limits<int>::max());
}

/**
 * Half transmissibility of a coarse cell to one of its faces, D A / |d|, with d the vector from the
 * cell centroid to the face centroid. It is the usual D A / (d.n) for a face the centroid projects
 * onto orthogonally. On irregular aggregates d can be nearly parallel to the face, where d.n would
 * make the coupling grow without bound; |d| keeps it bounded without weakening it on skewed faces.
 *
 * This is the orthogonal-correction decomposition of the face-normal gradient used by finite-volume
 * methods on non-orthogonal meshes (Jasak, PhD thesis, Imperial College, 1996; Moukalled, Mangani
 * and Darwish, The Finite Volume Method in Computational Fluid Dynamics, Springer, 2016, ch. 8).
 * The non-orthogonal remainder, which those methods add as an explicit correction, needs no
 * separate term here: the CMFD current correction (D-hat) makes the coarse currents reproduce the
 * transport currents for any coupling, so the coupling affects only the stability of the iteration.
 */
double
HalfTransmissibility(const double diffusion_coefficient,
                     const Vector3& cell_centroid,
                     const Vector3& face_centroid,
                     const double face_area)
{
  const double distance = (face_centroid - cell_centroid).Norm();
  OpenSnLogicalErrorIf(distance <= 0.0,
                       "CMFD coarse face centroid coincides with its cell centroid.");
  return diffusion_coefficient * face_area / distance;
}

/// Diffusion coupling of two coarse cells across a face: the harmonic combination of the two
/// half transmissibilities.
double
InterfaceDiffusionCoefficient(const double owner_half_transmissibility,
                              const double neighbor_half_transmissibility)
{
  const double sum = owner_half_transmissibility + neighbor_half_transmissibility;
  return sum > 0.0 ? owner_half_transmissibility * neighbor_half_transmissibility / sum : 0.0;
}

double
NowSeconds()
{
  return program_timer.GetTime() * 1.0e-3;
}

double
MaxAcrossRanks(const double local_value)
{
  double global_value = 0.0;
  opensn::mpi_comm.all_reduce(local_value, global_value, mpi::op::max<double>());
  return global_value;
}

void
LogCMFDAcceleratorMetric(const std::string& category,
                         const int iteration,
                         const std::string& metric,
                         const std::string& value)
{
  std::ostringstream out;
  out << program_timer.GetTimeString() << " CMFD_ACCEL category=" << category;
  if (iteration >= 0)
    out << " iteration=" << iteration;
  out << " metric=" << metric << " value=" << value;
  log.Log() << no_wrap << out.str();
}

std::string
MetricValue(const double value)
{
  std::ostringstream out;
  out << std::scientific << std::setprecision(6) << value;
  return out.str();
}

template <typename T>
std::string
MetricValue(const T value)
{
  std::ostringstream out;
  out << value;
  return out.str();
}

/**
 * Relative L2 change between two coarse scalar-flux iterates, each normalized by its fission
 * production so that the arbitrary eigenvector scale of power iteration does not enter.
 */
double
NormalizedCoarseFluxChange(const std::vector<double>& phi_old,
                           const double production_old,
                           const std::vector<double>& phi_new,
                           const double production_new)
{
  double local_sums[2] = {0.0, 0.0};
  for (std::size_t i = 0; i < phi_new.size(); ++i)
  {
    const double shape_new = phi_new[i] / production_new;
    const double difference = shape_new - phi_old[i] / production_old;
    local_sums[0] += difference * difference;
    local_sums[1] += shape_new * shape_new;
  }
  double global_sums[2] = {0.0, 0.0};
  opensn::mpi_comm.all_reduce(local_sums, 2, global_sums, mpi::op::sum<double>());
  return std::sqrt(global_sums[0] / std::max(global_sums[1], 1.0e-300));
}

double
RelativeL2Difference(const std::vector<double>& lhs, const std::vector<double>& rhs)
{
  OpenSnInvalidArgumentIf(lhs.size() != rhs.size(), "RelativeL2Difference vector size mismatch.");
  double numerator = 0.0;
  double denominator = 0.0;
  for (std::size_t i = 0; i < lhs.size(); ++i)
  {
    const double difference = lhs[i] - rhs[i];
    numerator += difference * difference;
    denominator += rhs[i] * rhs[i];
  }
  return std::sqrt(numerator / std::max(denominator, 1.0e-300));
}

} // namespace

InputParameters
CMFDAcceleration::GetInputParameters()
{
  auto params = DiscreteOrdinatesKEigenAcceleration::GetInputParameters();

  params.AddOptionalParameter(
    "coarse_mesh",
    "local_aggregation",
    "CMFD coarse-mesh construction method. The \"local_aggregation\" method builds rank-local "
    "aggregates. The \"global_aggregation\" method builds connected aggregates that may span MPI "
    "ranks. Both keep each aggregate within one mesh block unless "
    "allow_mixed_material_aggregation is true. The \"identity\" method creates one CMFD cell per "
    "transport cell and is intended mainly for debugging and method comparisons.");
  params.AddOptionalParameter(
    "current_closure",
    "partial",
    "CMFD face-current closure. Valid choices are \"partial\" and \"net\". The partial closure "
    "(the default) is the partial-current CMFD (pCMFD) closure. It is typically stable unrelaxed "
    "on both optically thin and thick coarse cells, whereas the net closure can oscillate or "
    "diverge on optically thick coarse cells.");
  params.AddOptionalParameter(
    "aggregation_size",
    32,
    "Target number of fine cells per aggregated CMFD coarse cell. Larger values "
    "reduce CMFD cost but coarsen the spatial correction; smaller values increase coarse-solve "
    "cost but can improve robustness.");
  params.AddOptionalParameter(
    "allow_mixed_material_aggregation",
    false,
    "Allow local_aggregation or global_aggregation coarse cells to cross material-block "
    "boundaries. Coarse-cell coefficients are always flux-volume homogenized from the "
    "constituent fine cells. This option only changes which fine cells may share a coarse "
    "cell. The default false keeps aggregates within one material block.");
  params.AddOptionalParameter(
    "group_aggregation_size",
    1,
    "Number of transport energy groups per CMFD coarse energy group, not the final number of "
    "coarse groups. Use (num_groups + target_coarse_groups - 1) / target_coarse_groups to target "
    "a desired number of CMFD energy groups.");
  params.AddOptionalParameter(
    "relaxation",
    1.0,
    "Strictly positive relaxation factor for the CMFD scalar-flux correction. The correction "
    "limiter may damp or skip an individual correction if the requested correction is not "
    "admissible.");
  params.AddOptionalParameter(
    "correction_max_attempts",
    10,
    "[developer/debug] Maximum CMFD correction damping attempts before skipping the "
    "correction for the current transport update. Each failed attempt halves the damping.");
  params.AddOptionalParameter(
    "correction_min_damping",
    1.0e-4,
    "[developer/debug] Minimum CMFD correction damping factor considered during correction "
    "limiting. If no admissible correction is found above this damping, the CMFD correction is "
    "skipped for the current transport update.");
  params.AddOptionalParameter(
    "inactive_iterations",
    0,
    "[developer/debug] Number of initial power iterations before applying CMFD corrections. "
    "These iterations keep the groupset WGS settings of the DiscreteOrdinatesProblem, not "
    "update_wgs_max_its and update_wgs_abs_tol. CMFD applies those two settings from the first "
    "active iteration, and the power iteration solver restores the problem's settings when its "
    "Execute() returns.");
  params.AddOptionalParameter(
    "update_wgs_max_its",
    1,
    "Maximum WGS iterations used for each transport update before applying the CMFD "
    "correction. The default is one transport update iteration per power iteration.");
  params.AddOptionalParameter(
    "update_wgs_abs_tol",
    1.0e-12,
    "WGS absolute tolerance used for each transport update. When update_wgs_max_its=1, "
    "this tolerance is normally not the stopping criterion because only one WGS iteration "
    "is allowed.");
  params.AddOptionalParameter(
    "balance_residual_tolerance",
    1.0e-6,
    "Restricted transport-current balance residual tolerance required before "
    "CMFD allows power-iteration convergence. This is a second convergence "
    "guard in addition to the outer k_eff tolerance, not an estimate of the "
    "k-eigenvalue error. Large 3D problems may need a looser value than the "
    "outer k_eff tolerance.");
  params.AddOptionalParameter(
    "coarse_solver_policy",
    "auto",
    "[developer/debug] CMFD coarse solver policy. The \"auto\" policy chooses direct PETSc LU "
    "below coarse_direct_solve_threshold global unknowns and iterative GMRES with hypre "
    "BoomerAMG otherwise. The \"direct\", \"iterative\", and \"petsc_options\" policies force a "
    "specific path. CMFD corrections from unconverged coarse linear solves are always "
    "skipped.");
  params.AddOptionalParameter("coarse_direct_solve_threshold",
                              150000,
                              "[developer/debug] Maximum global CMFD unknown count for using the "
                              "direct PETSc LU path when coarse_solver_policy is auto. Larger "
                              "values make auto use direct solves for larger coarse systems. "
                              "Choose values based on available host memory and acceptable "
                              "factorization cost.");
  params.ConstrainParameterRange(
    "coarse_mesh",
    AllowableRangeList::New({"identity", "local_aggregation", "global_aggregation"}));
  params.ConstrainParameterRange("current_closure", AllowableRangeList::New({"net", "partial"}));
  params.ConstrainParameterRange(
    "coarse_solver_policy",
    AllowableRangeList::New({"auto", "direct", "iterative", "petsc_options"}));
  params.ConstrainParameterRange("aggregation_size", AllowableRangeLowLimit::New(1));
  params.ConstrainParameterRange("group_aggregation_size", AllowableRangeLowLimit::New(1));
  params.ConstrainParameterRange("relaxation", AllowableRangeLowLimit::New(0.0, false));
  params.ConstrainParameterRange("pi_max_its", AllowableRangeLowLimit::New(1));
  params.ConstrainParameterRange("correction_max_attempts", AllowableRangeLowLimit::New(1));
  params.ConstrainParameterRange("correction_min_damping", AllowableRangeLowLimit::New(0.0));
  params.ConstrainParameterRange("inactive_iterations", AllowableRangeLowLimit::New(0));
  params.ConstrainParameterRange("update_wgs_max_its", AllowableRangeLowLimit::New(1));
  params.ConstrainParameterRange("update_wgs_abs_tol", AllowableRangeLowLimit::New(1.0e-18));
  params.ConstrainParameterRange("balance_residual_tolerance", AllowableRangeLowLimit::New(0.0));
  params.ConstrainParameterRange("coarse_direct_solve_threshold", AllowableRangeLowLimit::New(1));
  params.ChangeExistingParamToOptional("name", "CMFDAcceleration");
  params.ChangeExistingParamToOptional(
    "l_abs_tol", 1.0e-7, "[developer/debug] Absolute residual tolerance for CMFD coarse solves.");
  params.AddOptionalParameter("l_rel_tol",
                              1.0e-8,
                              "[developer/debug] Relative residual tolerance for iterative CMFD "
                              "coarse solves. An iterative solve converges when either l_rel_tol "
                              "or l_abs_tol is met.");
  params.ConstrainParameterRange("l_rel_tol", AllowableRangeLowLimit::New(0.0));
  params.ChangeExistingParamToOptional(
    "max_iters",
    100,
    "[developer/debug] Maximum iterations for each CMFD coarse linear solve. If a coarse "
    "linear solve does not converge within this limit, CMFD skips the correction rather than "
    "applying an untrusted low-order update. If this happens with an iterative coarse solve, "
    "use direct for modest systems, increase this limit, or provide stronger PETSc options.");
  params.ChangeExistingParamToOptional(
    "verbose", false, "[developer/debug] If true, prints detailed CMFD diagnostics and timings.");
  params.ChangeExistingParamToOptional(
    "petsc_options", std::string(""), "[developer/debug] Additional PETSc options.");
  params.ChangeExistingParamToOptional(
    "pi_max_its",
    50,
    "[developer/debug] Maximum inner power iterations for the CMFD coarse k solve.");
  params.ChangeExistingParamToOptional(
    "pi_k_tol",
    1.0e-8,
    "[developer/debug] Tolerance on the relative change of the coarse k-eigenvalue between CMFD "
    "coarse power iterations.");
  params.AddOptionalParameter(
    "pi_phi_tol",
    1.0e-6,
    "[developer/debug] Tolerance on the coarse scalar-flux error of the CMFD coarse power "
    "iteration, estimated as the relative L2 change of the production-normalized flux divided by "
    "(1 - rho), with the convergence rate rho estimated from successive changes. The coarse power "
    "iteration stops when both this tolerance and pi_k_tol are met, which takes at least two "
    "iterations, or after pi_max_its iterations.");
  params.ConstrainParameterRange("pi_phi_tol", AllowableRangeLowLimit::New(0.0, false));

  return params;
}

std::shared_ptr<CMFDAcceleration>
CMFDAcceleration::Create(const ParameterBlock& params)
{
  return CreateObject<CMFDAcceleration>("lbs::CMFDAcceleration", params);
}

CMFDAcceleration::CMFDAcceleration(const InputParameters& params)
  : DiscreteOrdinatesKEigenAcceleration(params),
    coarse_mesh_type_(params.GetParamValue<std::string>("coarse_mesh")),
    current_closure_(params.GetParamValue<std::string>("current_closure")),
    aggregation_size_(params.GetParamValue<int>("aggregation_size")),
    allow_mixed_material_aggregation_(
      params.GetParamValue<bool>("allow_mixed_material_aggregation")),
    group_aggregation_size_(
      static_cast<unsigned int>(params.GetParamValue<int>("group_aggregation_size"))),
    relaxation_(params.GetParamValue<double>("relaxation")),
    correction_max_attempts_(params.GetParamValue<unsigned int>("correction_max_attempts")),
    correction_min_damping_(params.GetParamValue<double>("correction_min_damping")),
    inactive_iterations_(params.GetParamValue<unsigned int>("inactive_iterations")),
    update_wgs_max_its_(params.GetParamValue<unsigned int>("update_wgs_max_its")),
    update_wgs_abs_tol_(params.GetParamValue<double>("update_wgs_abs_tol")),
    balance_residual_tolerance_(params.GetParamValue<double>("balance_residual_tolerance")),
    l_rel_tol_(params.GetParamValue<double>("l_rel_tol")),
    pi_phi_tol_(params.GetParamValue<double>("pi_phi_tol")),
    coarse_solver_policy_(params.GetParamValue<std::string>("coarse_solver_policy")),
    coarse_direct_solve_threshold_(
      static_cast<std::size_t>(params.GetParamValue<int>("coarse_direct_solve_threshold"))),
    num_groups_(do_problem_.GetNumGroups()),
    num_coarse_groups_((num_groups_ + group_aggregation_size_ - 1) / group_aggregation_size_)
{
}

CMFDAcceleration::~CMFDAcceleration()
{
  if (ksp_)
    OpenSnPETScCall(KSPDestroy(&ksp_));
  if (rhs_)
    OpenSnPETScCall(VecDestroy(&rhs_));
  if (A_)
    OpenSnPETScCall(MatDestroy(&A_));
}

const CMFDAcceleration::CoarseCellXS&
CMFDAcceleration::LocalHomogenizedXS(const uint64_t coarse_cell_global_id) const
{
  OpenSnLogicalErrorIf(coarse_mesh_.NumGlobalCells() == 0 or
                         homogenized_xs_.size() != coarse_mesh_.NumLocalCells(),
                       "CMFD homogenized coefficients are not available before the owning "
                       "solver's first Execute().");
  OpenSnInvalidArgumentIf(not coarse_mesh_.HasLocalCoarseCell(coarse_cell_global_id),
                          "CMFD coarse cell " + std::to_string(coarse_cell_global_id) +
                            " is not owned by rank " + std::to_string(opensn::mpi_comm.rank()) +
                            ".");
  return homogenized_xs_[coarse_mesh_.LocalCellFromGlobalID(coarse_cell_global_id).local_id];
}

std::vector<double>
CMFDAcceleration::GetHomogenizedRemovalXS(const uint64_t coarse_cell_global_id) const
{
  return LocalHomogenizedXS(coarse_cell_global_id).removal;
}

std::vector<double>
CMFDAcceleration::GetHomogenizedDiffusionCoefficient(const uint64_t coarse_cell_global_id) const
{
  return LocalHomogenizedXS(coarse_cell_global_id).diffusion;
}

std::vector<double>
CMFDAcceleration::GetHomogenizedScatteringXS(const uint64_t coarse_cell_global_id) const
{
  std::vector<double> matrix;
  ComputeCoarseScattering(LocalHomogenizedXS(coarse_cell_global_id), matrix);
  return matrix;
}

std::vector<double>
CMFDAcceleration::GetHomogenizedProductionXS(const uint64_t coarse_cell_global_id) const
{
  std::vector<double> matrix;
  ComputeCoarseProduction(LocalHomogenizedXS(coarse_cell_global_id), matrix);
  return matrix;
}

void
CMFDAcceleration::CheckRequirements(std::vector<std::string>& errors) const
{
  // The coarse balance uses mesh cell volumes and face areas. In 1D spherical geometry the face
  // areas are spherical (zero at r = 0) but the volumes are slab lengths, so the coarse system is
  // inconsistent: aggregated coarse meshes have a degenerate face and identity meshes do not
  // accelerate. Homogenized coefficients are ratios of integrals in one measure, so they do not
  // add a geometry restriction.
  if (do_problem_.GetGeometryType() == GeometryType::ONED_SPHERICAL)
    errors.emplace_back(GetName() + " is not supported in 1D spherical geometry.");

  if (allow_mixed_material_aggregation_ and coarse_mesh_type_ != "local_aggregation" and
      coarse_mesh_type_ != "global_aggregation")
    errors.emplace_back(GetName() + " accepts allow_mixed_material_aggregation=true only with "
                                    "local_aggregation or global_aggregation.");

  const bool adjoint = do_problem_.GetOptions().adjoint;
  for (const auto& [block_id, xs] : do_problem_.GetBlockID2XSMap())
  {
    if (not xs->DiffusionInitialized() or xs->GetSigmaTransport(adjoint).size() < num_groups_)
    {
      errors.emplace_back(GetName() + " requires diffusion data for material block " +
                          std::to_string(block_id) + ".");
      continue;
    }
    for (unsigned int g = 0; g < num_groups_; ++g)
      if (const double sigma_tr = xs->GetSigmaTransport(adjoint)[g];
          not std::isfinite(sigma_tr) or sigma_tr < 0.0)
      {
        errors.emplace_back(GetName() +
                            " requires finite non-negative transport cross sections; "
                            "material block " +
                            std::to_string(block_id) + ", group " + std::to_string(g) +
                            " is invalid.");
        break;
      }
  }
}

void
CMFDAcceleration::Initialize()
{
  do_problem_.ConfigureOutflowStorage(true);
  // Coarse vectors from an earlier Execute() are indexed by the previous coarse mesh.
  coarse_phi_old_.clear();
  coarse_phi_new_.clear();

  if (coarse_mesh_type_ == "identity")
    coarse_mesh_ = CMFDCoarseMesh::BuildIdentity(*do_problem_.GetGrid());
  else if (coarse_mesh_type_ == "local_aggregation")
    coarse_mesh_ = CMFDCoarseMesh::BuildLocalAggregation(
      *do_problem_.GetGrid(), aggregation_size_, allow_mixed_material_aggregation_);
  else if (coarse_mesh_type_ == "global_aggregation")
    coarse_mesh_ = CMFDCoarseMesh::BuildGlobalAggregation(
      *do_problem_.GetGrid(), aggregation_size_, allow_mixed_material_aggregation_);

  if (update_wgs_max_its_ > 1 and update_wgs_abs_tol_ > balance_residual_tolerance_)
    log.Log0Warning() << "CMFD update_wgs_abs_tol (" << update_wgs_abs_tol_
                      << ") is looser than balance_residual_tolerance ("
                      << balance_residual_tolerance_
                      << "). Transport updates that stop at this tolerance can keep the balance "
                         "residual from reaching its tolerance.";

  // update_wgs_max_its_/update_wgs_abs_tol_ are NOT applied here. PrePowerIteration applies them
  // for the first time exactly when outer_iteration_ reaches inactive_iterations_. Until then,
  // the groupsets keep whatever WGS settings the caller configured.
  InitializeLinearSystem();
  InitializeHomogenization();
  BuildHomogenizedXS({}, false);
  BuildCoarseFluxCache();
  AssembleOperator();

  CoarseMeshDiagnostics diagnostics;
  diagnostics.local_coarse_cells = coarse_mesh_.NumLocalCells();

  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    diagnostics.local_fine_cells += coarse_cell.fine_cell_ids.size();
    diagnostics.local_faces_per_coarse_cell_sum += static_cast<double>(coarse_cell.faces.size());
    if (coarse_cell.fine_cell_ids.size() < static_cast<std::size_t>(aggregation_size_))
      ++diagnostics.local_undersized_coarse_cells;
    diagnostics.local_max_fine_cells_per_coarse_cell =
      std::max(diagnostics.local_max_fine_cells_per_coarse_cell, coarse_cell.fine_cell_ids.size());
    diagnostics.local_max_faces_per_coarse_cell =
      std::max(diagnostics.local_max_faces_per_coarse_cell, coarse_cell.faces.size());
  }

  opensn::mpi_comm.all_reduce(
    diagnostics.local_fine_cells, diagnostics.global_fine_cells, mpi::op::sum<std::size_t>());
  opensn::mpi_comm.all_reduce(
    diagnostics.local_coarse_cells, diagnostics.global_coarse_cells, mpi::op::sum<std::size_t>());
  opensn::mpi_comm.all_reduce(diagnostics.local_max_fine_cells_per_coarse_cell,
                              diagnostics.global_max_fine_cells_per_coarse_cell,
                              mpi::op::max<std::size_t>());
  opensn::mpi_comm.all_reduce(diagnostics.local_max_faces_per_coarse_cell,
                              diagnostics.global_max_faces_per_coarse_cell,
                              mpi::op::max<std::size_t>());
  opensn::mpi_comm.all_reduce(diagnostics.local_undersized_coarse_cells,
                              diagnostics.global_undersized_coarse_cells,
                              mpi::op::sum<std::size_t>());
  opensn::mpi_comm.all_reduce(diagnostics.local_faces_per_coarse_cell_sum,
                              diagnostics.global_faces_per_coarse_cell_sum,
                              mpi::op::sum<double>());

  const double aggregation_ratio = diagnostics.global_coarse_cells > 0
                                     ? static_cast<double>(diagnostics.global_fine_cells) /
                                         static_cast<double>(diagnostics.global_coarse_cells)
                                     : 0.0;
  const double average_faces_per_coarse_cell =
    diagnostics.global_coarse_cells > 0 ? diagnostics.global_faces_per_coarse_cell_sum /
                                            static_cast<double>(diagnostics.global_coarse_cells)
                                        : 0.0;

  log.Log() << no_wrap << program_timer.GetTimeString() << " Initialized CMFD coarse mesh with "
            << diagnostics.global_coarse_cells << " global coarse cells from "
            << diagnostics.global_fine_cells << " fine cells"
            << " (avg fine/coarse=" << aggregation_ratio << ", coarse groups=" << num_coarse_groups_
            << ", global unknowns=" << GlobalUnknownCount() << ").";
  if (verbose_)
  {
    const auto LogMetric = [](const std::string& metric, const auto value)
    { LogCMFDAcceleratorMetric("coarse_mesh", -1, metric, MetricValue(value)); };
    LogMetric("global_fine_cells", diagnostics.global_fine_cells);
    LogMetric("global_coarse_cells", diagnostics.global_coarse_cells);
    LogMetric("group_aggregation_size", group_aggregation_size_);
    LogMetric("energy_coarse_groups", num_coarse_groups_);
    LogMetric("aggregation_ratio", aggregation_ratio);
    LogMetric("global_unknowns", GlobalUnknownCount());
    LogMetric("max_fine_cells_per_coarse_cell", diagnostics.global_max_fine_cells_per_coarse_cell);
    LogMetric("max_faces_per_coarse_cell", diagnostics.global_max_faces_per_coarse_cell);
    LogMetric("local_coarse_cells", diagnostics.local_coarse_cells);
    LogMetric("undersized_coarse_cells", diagnostics.global_undersized_coarse_cells);
    LogMetric("average_faces_per_coarse_cell", average_faces_per_coarse_cell);
  }
}

bool
CMFDAcceleration::EvaluateBalanceConvergence(
  const BalanceResidual& transport_current_balance_residual, const bool skipped_correction) const
{
  return transport_current_balance_residual.relative_l2 <= balance_residual_tolerance_ and
         not skipped_correction;
}

void
CMFDAcceleration::PreExecute()
{
  coarse_phi_old_.clear();
  coarse_phi_new_.clear();
  coarse_phi_cache_.clear();
  face_current_cache_.clear();
  outer_iteration_ = 0;
  num_applied_corrections_ = 0;
  num_skipped_corrections_ = 0;
  consecutive_skipped_corrections_ = 0;
  warned_persistent_skips_ = false;
  warned_homogenization_fallback_ = false;
  // The owning solver starts each Execute() with the caller's WGS settings and restores them
  // afterward, so the inactive phase leaves them untouched. PrePowerIteration switches to
  // update_wgs_max_its_/update_wgs_abs_tol_ when the active phase begins.
  last_restrict_old_time_ = 0.0;
  transport_start_time_ = 0.0;
  old_fission_production_ = 0.0;
}

void
CMFDAcceleration::PrePowerIteration()
{
  // Executes exactly once, immediately before the sweep for the first active iteration
  // (outer_iteration_ == inactive_iterations_ covers both inactive_iterations_ == 0, where this
  // is the very first call, and inactive_iterations_ > 0). Before this point the groupsets are
  // left exactly as the caller configured them.
  if (outer_iteration_ == inactive_iterations_)
  {
    ConfigureTransportSolve(update_wgs_max_its_, update_wgs_abs_tol_);
    log.Log() << no_wrap << program_timer.GetTimeString() << " CMFD switching " << groupsets_.size()
              << " groupset WGS solver(s) to max iterations = " << update_wgs_max_its_
              << ", absolute tolerance = " << update_wgs_abs_tol_
              << " (inactive_iterations = " << inactive_iterations_ << ").";
  }

  const double t0 = NowSeconds();
  // Fail fast if the pre-sweep flux is already degenerate, before paying for the sweep. This is
  // also the reference for an unaccelerated power update: WGS overwrites phi_old_local_.
  old_fission_production_ = ComputeFissionProduction(do_problem_, phi_old_local_.ConstBlocks());
  OpenSnLogicalErrorIf(old_fission_production_ == 0.0,
                       "CMFDAcceleration cannot update k with zero old production.");
  coarse_phi_old_ = CMFDRestrictScalarFlux(do_problem_,
                                           first_group_,
                                           num_groups_,
                                           group_aggregation_size_,
                                           coarse_mesh_,
                                           std::as_const(phi_old_local_).Data());
  last_restrict_old_time_ = NowSeconds() - t0;
  transport_start_time_ = NowSeconds();
}

double
CMFDAcceleration::PostPowerIteration()
{
  const double post_start_time = NowSeconds();
  const double transport_time =
    transport_start_time_ > 0.0 ? post_start_time - transport_start_time_ : 0.0;

  double t0 = NowSeconds();
  coarse_phi_new_ = CMFDRestrictScalarFlux(do_problem_,
                                           first_group_,
                                           num_groups_,
                                           group_aggregation_size_,
                                           coarse_mesh_,
                                           std::as_const(phi_new_local_).Data());
  const double restrict_new_time = NowSeconds() - t0;

  t0 = NowSeconds();
  const double F_transport_new =
    ComputeFissionProduction(do_problem_, phi_new_local_.ConstBlocks());
  const double raw_transport_k_eff =
    F_transport_new / old_fission_production_ * solver_->GetEigenvalue();
  // Active CMFD corrections use the post-WGS production for their normalization. Keep this
  // separate from the pre-sweep production used by inactive and rejected transport updates.
  const double cmfd_reference_fission_production =
    ComputeFissionProduction(do_problem_, phi_old_local_.ConstBlocks());
  OpenSnLogicalErrorIf(cmfd_reference_fission_production == 0.0,
                       "CMFDAcceleration cannot update k with zero CMFD reference production.");
  const double transport_k_eff =
    F_transport_new / cmfd_reference_fission_production * solver_->GetEigenvalue();
  const double fission_time = NowSeconds() - t0;

  if (outer_iteration_ < inactive_iterations_)
  {
    for (const auto& groupset : groupsets_)
      LBSVecOps::GSScopedCopyPrimarySTLvectors(
        do_problem_, groupset, phi_new_local_.ConstBlocks(), phi_old_local_.Blocks());
    last_update_allows_convergence_ = false;
    last_balance_residual_known_ = false;
    last_correction_skipped_ = false;
    last_correction_skip_reason_.clear();
    if (do_problem_.GetOptions().verbose_outer_iterations)
    {
      std::ostringstream iter_info;
      iter_info << program_timer.GetTimeString() << " CMFD iteration = " << outer_iteration_;
      AppendNumericField(iter_info, "k_eff", raw_transport_k_eff, Fixed(7));
      iter_info << ", status = inactive";
      AppendNumericField(iter_info, "inactive_iterations", inactive_iterations_);
      log.Log() << no_wrap << iter_info.str();
    }

    ++outer_iteration_;
    return raw_transport_k_eff;
  }

  t0 = NowSeconds();
  BuildHomogenizedXS(std::as_const(phi_new_local_).Data(), true);
  const double homogenization_time = NowSeconds() - t0;

  t0 = NowSeconds();
  BuildCoarseFluxCache();
  const double coarse_flux_cache_time = NowSeconds() - t0;

  t0 = NowSeconds();
  BuildFaceCurrentCache();
  const double face_current_cache_time = NowSeconds() - t0;

  t0 = NowSeconds();
  AssembleOperator();
  const double assemble_time = NowSeconds() - t0;

  t0 = NowSeconds();
  const auto transport_balance_residual =
    ComputeBalanceResidual(transport_k_eff, coarse_phi_new_, coarse_phi_old_);
  const auto transport_current_balance_residual =
    ComputeTransportCurrentBalanceResidual(transport_k_eff, coarse_phi_new_, coarse_phi_old_);
  last_balance_residual_known_ = true;
  last_transport_current_balance_relative_l2_ = transport_current_balance_residual.relative_l2;
  const double residual_time = NowSeconds() - t0;
  if (verbose_ and (outer_iteration_ < 5 or outer_iteration_ % 25 == 0))
    log.Log() << no_wrap << program_timer.GetTimeString()
              << " CMFD operator balance residual: max_abs = " << transport_balance_residual.max_abs
              << ", relative_l2 = " << transport_balance_residual.relative_l2;
  if (verbose_ and (outer_iteration_ < 5 or outer_iteration_ % 25 == 0))
    log.Log() << no_wrap << program_timer.GetTimeString()
              << " CMFD transport-current balance residual: max_abs = "
              << transport_current_balance_residual.max_abs
              << ", relative_l2 = " << transport_current_balance_residual.relative_l2;

  auto coarse_phi_m = coarse_phi_new_;
  auto coarse_phi = coarse_phi_new_;
  double k_eff = transport_k_eff;
  double coarse_production_old = ComputeCoarseFissionProduction(coarse_phi_m);
  // A signed transport iterate can make the coarse operator lose the M-matrix property, so that
  // its dominant eigenvector is not positive. The coarse power iteration then breaks down with a
  // production that is not positive, and its k and flux are unusable. The production sums are
  // global, so every rank agrees.
  bool coarse_eigensolve_breakdown =
    not std::isfinite(coarse_production_old) or coarse_production_old <= 0.0;
  int coarse_pi_iterations = 0;
  bool coarse_pi_converged = false;
  ConvergenceRateEstimator rate_estimator;
  int coarse_ksp_iterations = 0;
  bool coarse_linear_solves_converged = true;
  t0 = NowSeconds();
  for (int m = 0; m < pi_max_its_ and not coarse_eigensolve_breakdown; ++m)
  {
    coarse_phi = SolveCoarseSystem(k_eff, coarse_phi_m);
    coarse_ksp_iterations += last_ksp_iterations_;
    coarse_linear_solves_converged = coarse_linear_solves_converged and last_ksp_converged_;
    coarse_pi_iterations = m + 1;
    // The correction is skipped once any coarse linear solve fails, so further coarse power
    // iterations would be wasted. The converged flag is the same on every rank.
    if (not last_ksp_converged_)
      break;
    const double coarse_production_new = ComputeCoarseFissionProduction(coarse_phi);
    const double k_eff_new = coarse_production_new / coarse_production_old * k_eff;
    if (not std::isfinite(coarse_production_new) or coarse_production_new <= 0.0 or
        not std::isfinite(k_eff_new) or k_eff_new <= 0.0)
    {
      coarse_eigensolve_breakdown = true;
      break;
    }
    const double k_change = std::fabs(k_eff_new / k_eff - 1.0);
    // The eigenvalue settles much faster than the flux shape, and at a high dominance ratio rho
    // one power iteration changes the shape by only about (1 - rho) times its error. Stopping on
    // either change alone ends the coarse solve while the fundamental-mode shape is still
    // unconverged, so the change is compared with the tolerance scaled by (1 - rho), with rho
    // estimated from successive changes; the first change has no rate estimate yet.
    rate_estimator.Update(NormalizedCoarseFluxChange(
      coarse_phi_m, coarse_production_old, coarse_phi, coarse_production_new));

    k_eff = k_eff_new;
    coarse_phi_m = coarse_phi;
    coarse_production_old = coarse_production_new;

    if (m > 0 and k_change < pi_k_tol_ and rate_estimator.Converged(pi_phi_tol_))
    {
      coarse_pi_converged = true;
      break;
    }
  }
  const double coarse_pi_time = NowSeconds() - t0;
  const double coarse_phi_change = RelativeL2Difference(coarse_phi, coarse_phi_new_);
  const double coarse_k_eff = k_eff;

  t0 = NowSeconds();
  double applied_damping = 0.0;
  unsigned int correction_attempts = 0;
  FluxUpdateDiagnostics correction_diagnostics;
  bool skipped_correction = false;
  std::string correction_skip_reason;
  if (not coarse_linear_solves_converged)
  {
    skipped_correction = true;
    correction_skip_reason = "coarse_linear_solve_not_converged";
    correction_diagnostics =
      AnalyzeFluxUpdate(std::as_const(phi_new_local_).Data(), transport_k_eff);
    const bool can_switch_to_direct = coarse_solver_policy_ == "auto" and
                                      not using_direct_coarse_solver_ and
                                      GlobalUnknownCount() <= coarse_direct_solve_threshold_;
    if (can_switch_to_direct)
    {
      ConfigureCoarseLinearSolver(true);
      using_direct_coarse_solver_ = true;
    }
    if (verbose_ or outer_iteration_ < 5 or outer_iteration_ % 25 == 0)
    {
      std::ostringstream warning;
      warning << "CMFD correction skipped because one or more coarse linear solves did not "
                 "converge.";
      if (can_switch_to_direct)
        warning << " Switching auto coarse solver policy to direct for subsequent corrections.";
      log.Log0Warning() << no_wrap << warning.str();
    }
  }
  else if (coarse_eigensolve_breakdown)
  {
    skipped_correction = true;
    correction_skip_reason = "coarse_eigensolve_breakdown";
    correction_diagnostics =
      AnalyzeFluxUpdate(std::as_const(phi_new_local_).Data(), transport_k_eff);
    if (verbose_ or outer_iteration_ < 5 or outer_iteration_ % 25 == 0)
      log.Log0Warning() << no_wrap
                        << "CMFD correction skipped because the coarse power iteration broke "
                           "down with a coarse fission production or k that is not positive.";
  }
  else
    k_eff = ApplyFluxCorrectionWithDamping(std::as_const(phi_new_local_).Data(),
                                           coarse_phi,
                                           cmfd_reference_fission_production,
                                           transport_k_eff,
                                           applied_damping,
                                           correction_attempts,
                                           correction_diagnostics,
                                           skipped_correction,
                                           correction_skip_reason);
  if (skipped_correction)
    k_eff = raw_transport_k_eff;
  last_correction_skipped_ = skipped_correction;
  ++(skipped_correction ? num_skipped_corrections_ : num_applied_corrections_);
  consecutive_skipped_corrections_ = skipped_correction ? consecutive_skipped_corrections_ + 1 : 0;
  if (consecutive_skipped_corrections_ >= persistent_skip_warning_count and
      not warned_persistent_skips_)
  {
    warned_persistent_skips_ = true;
    std::ostringstream warning;
    warning << "CMFD skipped the last " << consecutive_skipped_corrections_
            << " corrections (last reason: " << correction_skip_reason
            << "); power iteration is proceeding without CMFD acceleration.";
    if (correction_skip_reason == "coarse_linear_solve_not_converged")
      warning << " Use coarse_solver_policy=\"direct\" for moderate coarse systems, increase "
                 "max_iters, or reduce the coarse system with aggregation_size or "
                 "group_aggregation_size.";
    else
      warning << " Reduce relaxation or use smaller aggregates.";
    log.Log0Warning() << no_wrap << warning.str();
  }
  last_correction_skip_reason_ = skipped_correction ? correction_skip_reason : std::string();
  const double accelerated_k_change = std::fabs(k_eff - solver_->GetEigenvalue()) / k_eff;
  last_update_allows_convergence_ =
    EvaluateBalanceConvergence(transport_current_balance_residual, skipped_correction);
  for (const auto& groupset : groupsets_)
    LBSVecOps::GSScopedCopyPrimarySTLvectors(
      do_problem_, groupset, phi_new_local_.ConstBlocks(), phi_old_local_.Blocks());
  const double update_time = NowSeconds() - t0;
  const double post_time = NowSeconds() - post_start_time;

  if (do_problem_.GetOptions().verbose_outer_iterations)
  {
    std::ostringstream iter_info;
    iter_info << program_timer.GetTimeString() << " CMFD iteration = " << outer_iteration_;
    AppendNumericField(iter_info, "k_eff", k_eff, Fixed(7));
    iter_info << ", status = " << (skipped_correction ? "skipped" : "applied");
    log.Log() << no_wrap << iter_info.str();
  }

  if (verbose_ and (outer_iteration_ < 5 or outer_iteration_ % 25 == 0))
  {
    const auto LogMetric = [this](const std::string& metric, const auto value)
    { LogCMFDAcceleratorMetric("correction", outer_iteration_, metric, MetricValue(value)); };
    LogMetric("relaxation", relaxation_);
    LogMetric("damping", applied_damping);
    LogMetric("attempts", correction_attempts);
    LogMetric("skipped", skipped_correction ? 1 : 0);
    LogMetric("min_scalar_flux", correction_diagnostics.min_scalar_flux);
    LogMetric("nonfinite_flux", correction_diagnostics.has_nonfinite_flux ? 1 : 0);
    LogMetric("invalid_k", correction_diagnostics.has_invalid_k ? 1 : 0);
    LogMetric("transport_k_eff", transport_k_eff);
    LogMetric("coarse_k_eff", coarse_k_eff);
    LogMetric("applied_k_eff", k_eff);
    LogMetric("coarse_phi_change", coarse_phi_change);
  }

  if (verbose_ and (outer_iteration_ < 5 or outer_iteration_ % 25 == 0))
  {
    const auto LogMetric = [this](const std::string& metric, const auto value)
    { LogCMFDAcceleratorMetric("timing", outer_iteration_, metric, MetricValue(value)); };
    LogMetric("transport_time", MaxAcrossRanks(transport_time));
    LogMetric("restrict_old_time", MaxAcrossRanks(last_restrict_old_time_));
    LogMetric("restrict_new_time", MaxAcrossRanks(restrict_new_time));
    LogMetric("homogenization_time", MaxAcrossRanks(homogenization_time));
    LogMetric("coarse_flux_cache_time", MaxAcrossRanks(coarse_flux_cache_time));
    LogMetric("face_current_cache_time", MaxAcrossRanks(face_current_cache_time));
    LogMetric("assemble_time", MaxAcrossRanks(assemble_time));
    LogMetric("residual_time", MaxAcrossRanks(residual_time));
    LogMetric("fission_time", MaxAcrossRanks(fission_time));
    LogMetric("coarse_pi_time", MaxAcrossRanks(coarse_pi_time));
    LogMetric("update_time", MaxAcrossRanks(update_time));
    LogMetric("post_time", MaxAcrossRanks(post_time));
    LogMetric("coarse_pi_iterations", coarse_pi_iterations);
    LogMetric("coarse_pi_converged", coarse_pi_converged ? 1 : 0);
    LogMetric("coarse_ksp_iterations", coarse_ksp_iterations);
    LogMetric("coarse_linear_solves_converged", coarse_linear_solves_converged ? 1 : 0);
    LogMetric("operator_balance_residual", transport_balance_residual.relative_l2);
    LogMetric("transport_current_balance_residual", transport_current_balance_residual.relative_l2);
    LogMetric("balance_residual_tolerance", balance_residual_tolerance_);
    LogMetric("balance_allows_convergence", last_update_allows_convergence_ ? 1 : 0);
    LogMetric("accelerated_k_change", accelerated_k_change);
  }

  ++outer_iteration_;
  return k_eff;
}

std::string
CMFDAcceleration::GetPowerIterationConvergenceInfo() const
{
  if (not last_balance_residual_known_)
    return {};

  std::ostringstream out;
  out << "CMFD convergence check = "
      << (last_update_allows_convergence_ ? "satisfied" : "not_satisfied")
      << ", transport-current balance residual = " << std::scientific << std::setprecision(6)
      << last_transport_current_balance_relative_l2_;
  out << std::defaultfloat;
  out << " (balance_residual_tolerance = " << std::scientific << std::setprecision(6)
      << balance_residual_tolerance_ << std::defaultfloat << ")";
  if (last_correction_skipped_)
  {
    out << ", correction = skipped";
    if (not last_correction_skip_reason_.empty())
      out << " (" << last_correction_skip_reason_ << ")";
  }
  return out.str();
}

std::size_t
CMFDAcceleration::LocalUnknownCount() const
{
  return coarse_mesh_.NumLocalCells() * num_coarse_groups_;
}

std::size_t
CMFDAcceleration::GlobalUnknownCount() const
{
  return coarse_mesh_.NumGlobalCells() * num_coarse_groups_;
}

PetscInt
CMFDAcceleration::MapDOF(const uint64_t coarse_cell_global_id,
                         const unsigned int coarse_group) const
{
  return static_cast<PetscInt>(coarse_cell_global_id * num_coarse_groups_ + coarse_group);
}

unsigned int
CMFDAcceleration::FineGroupBegin(const unsigned int coarse_group) const
{
  return coarse_group * group_aggregation_size_;
}

unsigned int
CMFDAcceleration::FineGroupEnd(const unsigned int coarse_group) const
{
  return std::min(num_groups_, (coarse_group + 1) * group_aggregation_size_);
}

void
CMFDAcceleration::InitializeHomogenization()
{
  const auto& grid = *do_problem_.GetGrid();
  const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();
  const auto& xs_map = do_problem_.GetBlockID2XSMap();
  const auto num_groups = static_cast<std::size_t>(num_groups_);

  // Each local fine cell contributes to one (coarse-cell owner, coarse cell, block) record. The
  // record pattern depends only on the meshes, so it is exchanged once here and every later
  // homogenization sends only flux integrals.
  using RecordKey = std::tuple<int, uint64_t, unsigned int>;
  std::map<RecordKey, double> record_volumes;
  std::vector<RecordKey> fine_cell_keys(grid.GetLocalCellCount());
  std::vector<bool> has_record(grid.GetLocalCellCount(), false);
  std::size_t local_invalid_volumes = 0;
  for (const auto& membership : coarse_mesh_.LocalFineCellMemberships())
  {
    const auto& cell = grid.GetGlobalCell(membership.fine_cell_id);
    const auto& intV_shapeI = unit_cell_matrices[cell.local_id].intV_shapeI;
    const double volume = std::accumulate(intV_shapeI.begin(), intV_shapeI.end(), 0.0);
    if (not std::isfinite(volume) or volume <= 0.0)
      ++local_invalid_volumes;
    const RecordKey key{
      membership.coarse_cell_partition_id, membership.coarse_cell_id, cell.block_id};
    fine_cell_keys[cell.local_id] = key;
    has_record[cell.local_id] = true;
    record_volumes[key] += volume;
  }

  std::map<RecordKey, std::size_t> record_index;
  homogenization_send_counts_.clear();
  std::map<int, std::vector<uint64_t>> pid_keys;
  std::map<int, std::vector<double>> pid_volumes;
  for (const auto& [key, volume] : record_volumes)
  {
    const auto pid = std::get<0>(key);
    record_index[key] = homogenization_send_counts_[pid]++;
    pid_keys[pid].push_back(std::get<1>(key));
    pid_keys[pid].push_back(std::get<2>(key));
    pid_volumes[pid].push_back(volume);
  }
  homogenization_send_records_.assign(grid.GetLocalCellCount(), {0, 0});
  std::size_t local_unassigned_cells = 0;
  for (std::size_t local_id = 0; local_id < fine_cell_keys.size(); ++local_id)
  {
    if (not has_record[local_id])
    {
      ++local_unassigned_cells;
      continue;
    }
    const auto& key = fine_cell_keys[local_id];
    homogenization_send_records_[local_id] = {std::get<0>(key), record_index.at(key)};
  }

  // Each iteration sends num_groups values per record (and the key exchange below sends two).
  // MapAllToAll sums the counts it receives in an int, so the record counts are exchanged first
  // and both the send and the receive sizes are checked before any keys are exchanged.
  const auto values_per_record = std::max<std::size_t>(num_groups, 2);
  std::vector<std::size_t> send_record_counts(opensn::mpi_comm.size(), 0);
  std::size_t total_send_records = 0;
  for (const auto& [pid, count] : homogenization_send_counts_)
  {
    send_record_counts[pid] = count;
    total_send_records += count;
  }
  std::vector<std::size_t> receive_record_counts(opensn::mpi_comm.size(), 0);
  opensn::mpi_comm.all_to_all(send_record_counts, receive_record_counts);
  std::size_t total_receive_records = 0;
  for (const auto count : receive_record_counts)
    total_receive_records += count;
  ThrowIfAnyRankCounted(
    {{local_invalid_volumes, "fine cells have a non-positive or non-finite volume"},
     {local_unassigned_cells, "local fine cells belong to no coarse cell"},
     {FitsMPICount(total_send_records * values_per_record) ? 0 : 1,
      "ranks would send more homogenization values than an MPI count can hold; use more ranks"},
     {FitsMPICount(total_receive_records * values_per_record) ? 0 : 1,
      "ranks would receive more homogenization values than an MPI count can hold; use more "
      "ranks"}});

  const auto received_keys = MapAllToAll(pid_keys);
  const auto received_volumes = MapAllToAll(pid_volumes);

  homogenized_xs_.assign(coarse_mesh_.NumLocalCells(), {});
  homogenization_receive_targets_.clear();
  std::size_t local_invalid_records = 0;
  for (const auto& [pid, keys] : received_keys)
  {
    const auto volumes_it = received_volumes.find(pid);
    if (volumes_it == received_volumes.end() or keys.size() != 2 * volumes_it->second.size())
    {
      ++local_invalid_records;
      continue;
    }
    auto& targets = homogenization_receive_targets_[pid];
    for (std::size_t r = 0; r < volumes_it->second.size(); ++r)
    {
      const auto coarse_cell_id = keys[2 * r];
      const auto block_id = static_cast<unsigned int>(keys[2 * r + 1]);
      if (not coarse_mesh_.HasLocalCoarseCell(coarse_cell_id) or
          xs_map.find(block_id) == xs_map.end())
      {
        ++local_invalid_records;
        continue;
      }
      const auto local_id = coarse_mesh_.LocalCellFromGlobalID(coarse_cell_id).local_id;
      auto& materials = homogenized_xs_[local_id].materials;
      auto material_it = std::find_if(materials.begin(),
                                      materials.end(),
                                      [block_id](const CoarseCellMaterial& material)
                                      { return material.block_id == block_id; });
      if (material_it == materials.end())
      {
        materials.push_back({block_id, 0.0, std::vector<double>(num_groups, 0.0)});
        material_it = std::prev(materials.end());
      }
      material_it->volume += volumes_it->second[r];
      targets.emplace_back(local_id,
                           static_cast<std::size_t>(std::distance(materials.begin(), material_it)));
    }
  }

  std::size_t local_empty_coarse_cells = 0;
  for (auto& coarse_xs : homogenized_xs_)
  {
    local_empty_coarse_cells += coarse_xs.materials.empty() ? 1 : 0;
    coarse_xs.removal.assign(num_coarse_groups_, 0.0);
    coarse_xs.diffusion.assign(num_coarse_groups_, 0.0);
  }
  ThrowIfAnyRankCounted(
    {{local_invalid_records, "received records reference an unknown coarse cell or block"},
     {local_empty_coarse_cells, "coarse cells received no fine-cell records"}});
}

void
CMFDAcceleration::BuildHomogenizedXS(std::span<const double> phi, const bool use_flux)
{
  // use_flux, not the size of phi, selects the weights: a rank without cells has an empty phi but
  // must still join the exchange and the reduction below.
  OpenSnInvalidArgumentIf(use_flux and phi.size() != do_problem_.GetPhiNewLocal().Size(),
                          "CMFD homogenization scalar flux vector size mismatch.");

  const auto num_groups = static_cast<std::size_t>(num_groups_);
  // The getters condense the scattering and production matrices on demand. They use the cross
  // sections and mode of this assembly, so that all four describe one operator even after the
  // problem's cross sections are replaced.
  assembled_xs_map_ = do_problem_.GetBlockID2XSMap();
  assembled_adjoint_ = do_problem_.GetOptions().adjoint;
  assembled_delayed_production_ = UseDelayedNeutronProduction(do_problem_);
  const bool adjoint = assembled_adjoint_;
  const auto& xs_map = assembled_xs_map_;
  for (auto& coarse_xs : homogenized_xs_)
    for (auto& material : coarse_xs.materials)
      std::fill(material.weights.begin(), material.weights.end(), 0.0);

  // Integrate the scalar flux of each (coarse cell, block) region and gather the integrals on the
  // coarse-cell owner. Without a flux every coarse group uses volume weights below.
  std::size_t local_invalid_buffers = 0;
  if (use_flux)
  {
    const auto& grid = *do_problem_.GetGrid();
    const auto& transport_views = do_problem_.GetCellTransportViews();
    const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();
    std::map<int, std::vector<double>> pid_values;
    for (const auto& [pid, count] : homogenization_send_counts_)
      pid_values[pid].assign(count * num_groups, 0.0);
    for (const auto& cell : grid.GetLocalCells())
    {
      const auto& [pid, record] = homogenization_send_records_[cell->local_id];
      auto& integrals = pid_values.at(pid);
      const auto offset = record * num_groups;
      const auto& view = transport_views[cell->local_id];
      const auto& intV_shapeI = unit_cell_matrices[cell->local_id].intV_shapeI;
      for (int i = 0; i < view.GetNumNodes(); ++i)
        for (std::size_t g = 0; g < num_groups; ++g)
          integrals[offset + g] += phi[view.MapDOF(i, 0, first_group_ + g)] * intV_shapeI(i);
    }

    const auto received_values = MapAllToAll(pid_values);
    for (const auto& [pid, values] : received_values)
    {
      const auto targets_it = homogenization_receive_targets_.find(pid);
      if (targets_it == homogenization_receive_targets_.end() or
          values.size() != targets_it->second.size() * num_groups)
      {
        ++local_invalid_buffers;
        continue;
      }
      for (std::size_t r = 0; r < targets_it->second.size(); ++r)
      {
        const auto& [local_id, material_index] = targets_it->second[r];
        auto& weights = homogenized_xs_[local_id].materials[material_index].weights;
        for (std::size_t g = 0; g < num_groups; ++g)
          weights[g] += values[r * num_groups + g];
      }
    }
  }

  // Normalize each coarse group's flux integrals into weights. Signed weights preserve the
  // transport reaction rates exactly, so the CMFD fixed point matches the transport solution;
  // volume weights are used only where the signed coarse-group flux is zero, non-finite, or lost
  // to cancellation.
  std::size_t local_fallback_groups = 0;
  for (auto& coarse_xs : homogenized_xs_)
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
    {
      const auto g_begin = FineGroupBegin(cg);
      const auto g_end = FineGroupEnd(cg);
      double signed_sum = 0.0;
      double absolute_sum = 0.0;
      for (const auto& material : coarse_xs.materials)
        for (auto g = g_begin; g < g_end; ++g)
        {
          signed_sum += material.weights[g];
          absolute_sum += std::fabs(material.weights[g]);
        }
      const bool flux_weighted =
        use_flux and std::isfinite(absolute_sum) and
        std::fabs(signed_sum) > homogenization_cancellation_tolerance * absolute_sum;
      if (flux_weighted)
        for (auto& material : coarse_xs.materials)
          for (auto g = g_begin; g < g_end; ++g)
            material.weights[g] /= signed_sum;
      else
      {
        local_fallback_groups += use_flux ? 1 : 0;
        double volume_sum = 0.0;
        for (const auto& material : coarse_xs.materials)
          volume_sum += material.volume * static_cast<double>(g_end - g_begin);
        for (auto& material : coarse_xs.materials)
          for (auto g = g_begin; g < g_end; ++g)
            material.weights[g] = material.volume / volume_sum;
      }

      // Removal is total interaction minus scattering that stays within the coarse group.
      double removal = 0.0;
      for (const auto& material : coarse_xs.materials)
      {
        const auto& xs = *xs_map.at(material.block_id);
        const auto& sigma_t = xs.GetSigmaTotal();
        const auto& scattering = xs.GetTransferMatrix(0, adjoint);
        for (auto g = g_begin; g < g_end; ++g)
        {
          removal += sigma_t[g] * material.weights[g];
          for (const auto& [_, gp, sigma_s] : scattering.Row(g))
            if (gp >= g_begin and gp < g_end)
              removal -= sigma_s * material.weights[gp];
        }
      }
      coarse_xs.removal[cg] = removal;

      // The diffusion coefficient only sets the coupling that the current correction completes,
      // so it uses weight magnitudes, which keep it positive. Each fine group's transport cross
      // section is homogenized in space before it is inverted.
      double diffusion_numerator = 0.0;
      double diffusion_denominator = 0.0;
      for (auto g = g_begin; g < g_end; ++g)
      {
        double group_weight = 0.0;
        double transport_rate = 0.0;
        for (const auto& material : coarse_xs.materials)
        {
          const double weight = std::fabs(material.weights[g]);
          group_weight += weight;
          transport_rate += xs_map.at(material.block_id)->GetSigmaTransport(adjoint)[g] * weight;
        }
        if (group_weight == 0.0)
          continue;
        const double sigma_tr = transport_rate / group_weight;
        const double diffusion = sigma_tr < MultiGroupXS::TRANSPORT_XS_TOLERANCE
                                   ? MultiGroupXS::MAX_DIFFUSION_COEFFICIENT
                                   : 1.0 / (3.0 * sigma_tr);
        diffusion_numerator += group_weight * diffusion;
        diffusion_denominator += group_weight;
      }
      coarse_xs.diffusion[cg] = diffusion_numerator / diffusion_denominator;
    }

  if (not use_flux)
    return;

  std::vector<std::size_t> local_counts = {local_fallback_groups, local_invalid_buffers};
  std::vector<std::size_t> counts(local_counts.size(), 0);
  opensn::mpi_comm.all_reduce(local_counts, counts, mpi::op::sum<std::size_t>());
  if (counts[1] > 0)
    throw std::logic_error("CMFD homogenization: " + std::to_string(counts[1]) +
                           " received flux-integral buffers do not match the exchange pattern.");
  if (counts[0] > 0 and not warned_homogenization_fallback_)
  {
    log.Log0Warning() << "CMFD used volume weights for " << counts[0]
                      << " coarse-cell energy groups whose scalar-flux sum was zero, non-finite, "
                         "or cancellation dominated. Their coarse rates do not match the "
                         "transport rates.";
    warned_homogenization_fallback_ = true;
  }
}

void
CMFDAcceleration::CheckAssembledGroupCount(const MultiGroupXS& xs,
                                           const unsigned int block_id) const
{
  // The cross-section objects of the last assembly are shared with the problem, so a caller can
  // change them in place after a solve. The condensation loops over the solver's groups.
  OpenSnLogicalErrorIf(xs.GetNumGroups() != num_groups_,
                       GetName() + ": the cross sections of block " + std::to_string(block_id) +
                         " no longer have the group count of the last CMFD assembly.");
}

void
CMFDAcceleration::ComputeCoarseScattering(const CoarseCellXS& coarse_xs,
                                          std::vector<double>& matrix) const
{
  const auto n = static_cast<std::size_t>(num_coarse_groups_);
  const bool adjoint = assembled_adjoint_;
  const auto& xs_map = assembled_xs_map_;
  matrix.assign(n * n, 0.0);
  for (const auto& material : coarse_xs.materials)
  {
    CheckAssembledGroupCount(*xs_map.at(material.block_id), material.block_id);
    const auto& scattering = xs_map.at(material.block_id)->GetTransferMatrix(0, adjoint);
    for (unsigned int g = 0; g < num_groups_; ++g)
    {
      const auto row = static_cast<std::size_t>(g / group_aggregation_size_) * n;
      for (const auto& [_, gp, sigma_s] : scattering.Row(g))
        matrix[row + gp / group_aggregation_size_] += sigma_s * material.weights[gp];
    }
  }
}

bool
CMFDAcceleration::ComputeCoarseProduction(const CoarseCellXS& coarse_xs,
                                          std::vector<double>& matrix) const
{
  const auto n = static_cast<std::size_t>(num_coarse_groups_);
  const bool adjoint = assembled_adjoint_;
  const auto& xs_map = assembled_xs_map_;
  matrix.assign(n * n, 0.0);
  bool fissionable = false;
  for (const auto& material : coarse_xs.materials)
  {
    const auto& xs = *xs_map.at(material.block_id);
    CheckAssembledGroupCount(xs, material.block_id);
    if (not xs.IsFissionable())
      continue;
    fissionable = true;
    // In adjoint mode the production matrix is transposed, and so is the delayed production.
    const auto& production = xs.GetProductionMatrix(adjoint);
    const bool include_delayed_production = assembled_delayed_production_;
    for (unsigned int g = 0; g < num_groups_; ++g)
    {
      const auto row = static_cast<std::size_t>(g / group_aggregation_size_) * n;
      for (unsigned int gp = 0; gp < num_groups_; ++gp)
      {
        double value = production[g][gp];
        if (include_delayed_production)
          value += adjoint ? ComputeDelayedFissionProduction(xs, gp, g)
                           : ComputeDelayedFissionProduction(xs, g, gp);
        matrix[row + gp / group_aggregation_size_] += value * material.weights[gp];
      }
    }
  }
  return fissionable;
}

void
CMFDAcceleration::InitializeLinearSystem()
{
  // Guard against leaking these if Initialize is called multiple times.
  if (ksp_)
    OpenSnPETScCall(KSPDestroy(&ksp_));
  if (rhs_)
    OpenSnPETScCall(VecDestroy(&rhs_));
  if (A_)
    OpenSnPETScCall(MatDestroy(&A_));

  const auto local_unknowns = static_cast<PetscInt>(LocalUnknownCount());
  const auto global_unknowns = static_cast<PetscInt>(GlobalUnknownCount());

  OpenSnPETScCall(MatCreate(opensn::mpi_comm, &A_));
  OpenSnPETScCall(MatSetType(A_, MATMPIAIJ));
  OpenSnPETScCall(
    MatSetSizes(A_, local_unknowns, local_unknowns, global_unknowns, global_unknowns));
  OpenSnPETScCall(MatMPIAIJSetPreallocation(A_, 16, nullptr, 16, nullptr));
  OpenSnPETScCall(MatSetOption(A_, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
  OpenSnPETScCall(MatSetOption(A_, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE));
  OpenSnPETScCall(MatSetUp(A_));

  OpenSnPETScCall(VecCreate(opensn::mpi_comm, &rhs_));
  OpenSnPETScCall(VecSetType(rhs_, VECMPI));
  OpenSnPETScCall(VecSetSizes(rhs_, local_unknowns, global_unknowns));

  // Accelerations of other problems can have the same name, so the coarse solver keeps its options
  // apart and puts them in the global database only while it uses them.
  petsc_options_db_ = std::make_unique<PETScOptionsDatabase>();
  OpenSnPETScCall(KSPCreate(opensn::mpi_comm, &ksp_));
  OpenSnPETScCall(KSPSetOperators(ksp_, A_, A_));
  OpenSnPETScCall(KSPSetOptionsPrefix(ksp_, GetName().c_str()));
  const bool petsc_options_policy = coarse_solver_policy_ == "petsc_options";
  using_direct_coarse_solver_ =
    coarse_solver_policy_ == "direct" or
    (coarse_solver_policy_ == "auto" and GlobalUnknownCount() <= coarse_direct_solve_threshold_);
  if (not petsc_options_policy)
    ConfigureCoarseLinearSolver(using_direct_coarse_solver_);
  OpenSnPETScCall(KSPSetTolerances(ksp_, l_rel_tol_, l_abs_tol_, PETSC_DEFAULT, max_iters_));
  if ((petsc_options_policy or petsc_options_ != "ssss") and not petsc_options_.empty())
    petsc_options_db_->Insert(petsc_options_);
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_db_);
  OpenSnPETScCall(KSPSetFromOptions(ksp_));
}

void
CMFDAcceleration::ConfigureCoarseLinearSolver(const bool direct)
{
  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(ksp_, &pc));
  if (direct)
  {
    OpenSnPETScCall(KSPSetType(ksp_, KSPPREONLY));
    OpenSnPETScCall(PCSetType(pc, PCLU));
  }
  else
  {
    // Jacobi-preconditioned GMRES rarely converges within max_iters for realistic coarse
    // systems, which makes every correction be skipped. Algebraic multigrid handles the
    // diffusion-like coarse operator.
    OpenSnPETScCall(KSPSetType(ksp_, KSPGMRES));
    OpenSnPETScCall(PCSetType(pc, PCHYPRE));
    OpenSnPETScCall(PCHYPRESetType(pc, "boomeramg"));
    const std::vector<std::string> pc_options = {"pc_hypre_boomeramg_coarsen_type HMIS",
                                                 "pc_hypre_boomeramg_interp_type ext+i",
                                                 "pc_hypre_boomeramg_strong_threshold 0.5"};
    for (const auto& option : pc_options)
      petsc_options_db_->Insert("-" + GetName() + option);
  }
}

void
CMFDAcceleration::ConfigureTransportSolve(const unsigned int max_iterations,
                                          const double residual_tolerance)
{
  for (std::size_t gsid = 0; gsid < do_problem_.GetNumGroupsets(); ++gsid)
    do_problem_.SetWGSSolveSettings(gsid, max_iterations, residual_tolerance);
}

void
CMFDAcceleration::BuildCoarseFluxCache()
{
  coarse_phi_cache_.clear();
  diffusion_coefficient_cache_.clear();
  const bool has_coarse_phi = not coarse_phi_new_.empty();
  const std::size_t values_per_key = has_coarse_phi ? 2 : 1;

  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    const auto offset = coarse_cell.local_id * num_coarse_groups_;
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
    {
      const auto key = std::make_tuple(coarse_cell.global_id, cg);
      diffusion_coefficient_cache_[key] = homogenized_xs_[coarse_cell.local_id].diffusion[cg];
      if (has_coarse_phi)
        coarse_phi_cache_[key] = coarse_phi_new_[offset + cg];
    }
  }

  std::map<int, std::set<std::pair<uint64_t, unsigned int>>> pid_request_sets;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    for (const auto& face : coarse_cell.faces)
    {
      if (not face.has_neighbor or face.neighbor_partition_id == opensn::mpi_comm.rank())
        continue;

      auto& requests = pid_request_sets[face.neighbor_partition_id];
      for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
        requests.emplace(face.neighbor_id, cg);
    }
  }

  std::map<int, std::vector<uint64_t>> pid_requests;
  for (const auto& [pid, request_set] : pid_request_sets)
  {
    auto& requests = pid_requests[pid];
    requests.reserve(2 * request_set.size());
    for (const auto& [coarse_cell_gid, g] : request_set)
    {
      requests.push_back(coarse_cell_gid);
      requests.push_back(g);
    }
  }

  const auto received_requests = MapAllToAll(pid_requests);

  std::map<int, std::vector<uint64_t>> pid_response_keys;
  std::map<int, std::vector<double>> pid_response_values;
  for (const auto& [pid, requests] : received_requests)
  {
    OpenSnLogicalErrorIf(requests.size() % 2 != 0, "Invalid CMFD coarse-flux request buffer.");
    auto& response_keys = pid_response_keys[pid];
    auto& response_values = pid_response_values[pid];
    response_keys.reserve(requests.size());
    response_values.reserve(values_per_key * requests.size() / 2);

    for (std::size_t r = 0; r < requests.size(); r += 2)
    {
      const auto coarse_cell_gid = requests[r];
      const auto cg = static_cast<unsigned int>(requests[r + 1]);
      OpenSnInvalidArgumentIf(not coarse_mesh_.HasLocalCoarseCell(coarse_cell_gid),
                              "CMFD coarse-flux request references a nonlocal coarse cell.");

      const auto coarse_local_id = coarse_mesh_.LocalCellFromGlobalID(coarse_cell_gid).local_id;
      response_keys.push_back(coarse_cell_gid);
      response_keys.push_back(cg);
      response_values.push_back(homogenized_xs_[coarse_local_id].diffusion[cg]);
      if (has_coarse_phi)
        response_values.push_back(coarse_phi_new_[coarse_local_id * num_coarse_groups_ + cg]);
    }
  }

  const auto received_response_keys = MapAllToAll(pid_response_keys);
  const auto received_response_values = MapAllToAll(pid_response_values);
  for (const auto& [pid, keys] : received_response_keys)
  {
    const auto values_it = received_response_values.find(pid);
    OpenSnLogicalErrorIf(values_it == received_response_values.end(),
                         "Missing CMFD coarse-flux response values.");
    const auto& values = values_it->second;
    OpenSnLogicalErrorIf(keys.size() % 2 != 0 or values.size() != values_per_key * keys.size() / 2,
                         "Invalid CMFD coarse-flux response buffer.");

    for (std::size_t r = 0; r < keys.size() / 2; ++r)
    {
      const auto key = std::make_tuple(keys[2 * r], static_cast<unsigned int>(keys[2 * r + 1]));
      diffusion_coefficient_cache_[key] = values[values_per_key * r];
      if (has_coarse_phi)
        coarse_phi_cache_[key] = values[values_per_key * r + 1];
    }
  }
}

void
CMFDAcceleration::BuildFaceCurrentCache()
{
  const auto& grid = *do_problem_.GetGrid();
  const auto& outflow_views = do_problem_.GetCellOutflowViews();

  std::map<int, std::set<std::tuple<uint64_t, std::size_t, uint64_t, unsigned int>>>
    pid_request_sets;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    for (const auto& face : coarse_cell.faces)
    {
      for (const auto& fine_face : face.fine_faces)
      {
        if (fine_face.cell_partition_id != opensn::mpi_comm.rank())
        {
          auto& requests = pid_request_sets[fine_face.cell_partition_id];
          for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
            requests.emplace(fine_face.cell_id,
                             fine_face.face_index,
                             fine_face.neighbor_id.value_or(std::numeric_limits<uint64_t>::max()),
                             cg);
        }

        const auto neighbor_id = fine_face.neighbor_id;
        if (neighbor_id.has_value() and fine_face.neighbor_partition_id != opensn::mpi_comm.rank())
        {
          auto& requests = pid_request_sets[fine_face.neighbor_partition_id];
          for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
            requests.emplace(
              *neighbor_id, std::numeric_limits<std::size_t>::max(), fine_face.cell_id, cg);
        }
      }
    }
  }

  std::map<int, std::vector<uint64_t>> pid_requests;
  for (const auto& [pid, request_set] : pid_request_sets)
  {
    auto& requests = pid_requests[pid];
    requests.reserve(4 * request_set.size());
    for (const auto& [owner_cell_gid, owner_face_index, neighbor_cell_gid, cg] : request_set)
    {
      requests.push_back(owner_cell_gid);
      requests.push_back(static_cast<uint64_t>(owner_face_index));
      requests.push_back(neighbor_cell_gid);
      requests.push_back(cg);
    }
  }

  const auto received_requests = MapAllToAll(pid_requests);

  std::map<int, std::vector<uint64_t>> pid_response_keys;
  std::map<int, std::vector<double>> pid_response_values;
  for (const auto& [pid, requests] : received_requests)
  {
    OpenSnLogicalErrorIf(requests.size() % 4 != 0, "Invalid CMFD face-current request buffer.");
    auto& response_keys = pid_response_keys[pid];
    auto& response_values = pid_response_values[pid];
    response_keys.reserve(requests.size());
    response_values.reserve(requests.size() / 4);

    for (std::size_t r = 0; r < requests.size(); r += 4)
    {
      const auto owner_cell_gid = requests[r];
      const auto requested_face_index = static_cast<std::size_t>(requests[r + 1]);
      const auto neighbor_cell_gid = requests[r + 2];
      const auto cg = static_cast<unsigned int>(requests[r + 3]);
      const auto& owner_cell = grid.GetGlobalCell(owner_cell_gid);
      OpenSnInvalidArgumentIf(owner_cell.partition_id != opensn::mpi_comm.rank(),
                              "CMFD face-current request references a nonlocal owner cell.");

      bool found_face = false;
      double outflow = 0.0;
      const auto& outflow_view = outflow_views[owner_cell.local_id];
      const auto wildcard_face_index = std::numeric_limits<std::size_t>::max();
      const std::size_t first_face =
        requested_face_index == wildcard_face_index ? 0 : requested_face_index;
      const std::size_t end_face = requested_face_index == wildcard_face_index
                                     ? owner_cell.faces.size()
                                     : requested_face_index + 1;
      for (std::size_t f = first_face; f < end_face; ++f)
      {
        const auto& face = owner_cell.faces[f];
        if ((face.has_neighbor and face.neighbor_id == neighbor_cell_gid) or
            (not face.has_neighbor and neighbor_cell_gid == std::numeric_limits<uint64_t>::max()))
        {
          for (unsigned int g = FineGroupBegin(cg); g < FineGroupEnd(cg); ++g)
            outflow += outflow_view.Get(f, first_group_ + g);
          found_face = true;
          break;
        }
      }

      OpenSnLogicalErrorIf(not found_face,
                           "Unable to satisfy CMFD face-current request for neighbor face.");
      response_keys.push_back(owner_cell_gid);
      response_keys.push_back(static_cast<uint64_t>(requested_face_index));
      response_keys.push_back(neighbor_cell_gid);
      response_keys.push_back(cg);
      response_values.push_back(outflow);
    }
  }

  const auto received_response_keys = MapAllToAll(pid_response_keys);
  const auto received_response_values = MapAllToAll(pid_response_values);
  face_current_cache_.clear();
  for (const auto& [pid, keys] : received_response_keys)
  {
    const auto values_it = received_response_values.find(pid);
    OpenSnLogicalErrorIf(values_it == received_response_values.end(),
                         "Missing CMFD face-current response values.");
    const auto& values = values_it->second;
    OpenSnLogicalErrorIf(keys.size() != 4 * values.size(),
                         "Invalid CMFD face-current response buffer.");

    for (std::size_t r = 0; r < values.size(); ++r)
    {
      const auto key_offset = 4 * r;
      const auto owner_cell_gid = keys[key_offset];
      const auto owner_face_index = static_cast<std::size_t>(keys[key_offset + 1]);
      const auto neighbor_cell_gid = keys[key_offset + 2];
      const auto cg = static_cast<unsigned int>(keys[key_offset + 3]);
      face_current_cache_[std::make_tuple(
        owner_cell_gid, owner_face_index, neighbor_cell_gid, cg)] = values[r];
    }
  }
}

void
CMFDAcceleration::AssembleOperator()
{
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_db_);
  OpenSnPETScCall(MatZeroEntries(A_));

  std::vector<double> scattering;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    const auto& xs = homogenized_xs_.at(coarse_cell.local_id);
    ComputeCoarseScattering(xs, scattering);

    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
    {
      const auto row = MapDOF(coarse_cell.global_id, cg);
      double diag = xs.removal[cg] * coarse_cell.volume;

      for (std::size_t f = 0; f < coarse_cell.faces.size(); ++f)
      {
        const auto& face = coarse_cell.faces[f];
        if (face.has_neighbor)
        {
          // Diffusion coupling (D-tilde). The transport closure term reproduces the transport
          // currents whatever the coupling, so a face without a usable two-point coupling is closed
          // by that term alone.
          const double coeff = InterfaceDiffusionCoefficient(
            HalfTransmissibility(xs.diffusion[cg], coarse_cell.centroid, face.centroid, face.area),
            HalfTransmissibility(diffusion_coefficient_cache_.at({face.neighbor_id, cg}),
                                 face.neighbor_centroid,
                                 face.centroid,
                                 face.area));
          const bool partial_closure = current_closure_ == "partial";
          bool partial_current_closure_available = false;
          double partial_diag = 0.0;
          double partial_offdiag = 0.0;
          double current_correction = 0.0;
          if (not coarse_phi_new_.empty())
          {
            const auto neighbor_coarse_gid = face.neighbor_id;
            const auto phi_owner = coarse_phi_new_[coarse_cell.local_id * num_coarse_groups_ + cg];
            const auto phi_neighbor_it =
              coarse_phi_cache_.find(std::make_tuple(neighbor_coarse_gid, cg));
            if (phi_neighbor_it != coarse_phi_cache_.end())
            {
              const auto phi_neighbor = phi_neighbor_it->second;
              // pCMFD closure: each partial current carries half of the diffusion coupling,
              // J+ = D/2 (phi_owner - phi_neighbor) + Dhat+ phi_owner and
              // J- = D/2 (phi_neighbor - phi_owner) + Dhat- phi_neighbor, with Dhat+- chosen so
              // that J+- reproduce the transport partial currents.
              if (partial_closure and std::fabs(phi_owner) > 1.0e-14 and
                  std::fabs(phi_neighbor) > 1.0e-14)
              {
                const auto [owner_partial_current, neighbor_partial_current] =
                  ComputePartialOutwardCurrents(coarse_cell, f, cg);
                const double half_coeff = 0.5 * coeff;
                const double owner_dhat =
                  (owner_partial_current - half_coeff * (phi_owner - phi_neighbor)) / phi_owner;
                const double neighbor_dhat =
                  (neighbor_partial_current - half_coeff * (phi_neighbor - phi_owner)) /
                  phi_neighbor;
                if (std::isfinite(owner_dhat) and std::isfinite(neighbor_dhat))
                {
                  partial_diag = coeff + owner_dhat;
                  partial_offdiag = -coeff - neighbor_dhat;
                  partial_current_closure_available = true;
                }
              }

              if (not partial_closure)
              {
                const auto phi_sum = phi_owner + phi_neighbor;
                if (std::fabs(phi_sum) > 1.0e-14)
                {
                  const double transport_current = ComputeOutwardCurrent(coarse_cell, f, cg);
                  current_correction =
                    (transport_current - coeff * (phi_owner - phi_neighbor)) / phi_sum;
                }
              }
            }
          }

          const double net_diag = coeff + current_correction;
          const double net_offdiag = -coeff + current_correction;
          double face_diag = net_diag;
          double face_offdiag = net_offdiag;
          if (partial_current_closure_available)
          {
            face_diag = partial_diag;
            face_offdiag = partial_offdiag;
          }

          diag += face_diag;
          const auto col = MapDOF(face.neighbor_id, cg);
          OpenSnPETScCall(MatSetValue(A_, row, col, face_offdiag, ADD_VALUES));
        }
        else
        {
          const auto bc_it = do_problem_.GetBoundaryDefinitions().find(face.neighbor_id);
          const bool reflective = bc_it != do_problem_.GetBoundaryDefinitions().end() and
                                  bc_it->second.type == LBSBoundaryType::REFLECTING;
          if (not reflective)
          {
            double boundary_coeff = 0.5 * face.area;
            if (not coarse_phi_new_.empty())
            {
              const auto phi_owner =
                coarse_phi_new_[coarse_cell.local_id * num_coarse_groups_ + cg];
              if (std::fabs(phi_owner) > 1.0e-14)
                boundary_coeff = ComputeOutwardCurrent(coarse_cell, f, cg) / phi_owner;
            }
            diag += boundary_coeff;
          }
        }
      }

      for (unsigned int cgp = 0; cgp < num_coarse_groups_; ++cgp)
        if (cgp != cg)
        {
          const auto sigma_s = scattering[cg * num_coarse_groups_ + cgp];
          const auto col = MapDOF(coarse_cell.global_id, cgp);
          OpenSnPETScCall(MatSetValue(A_, row, col, -sigma_s * coarse_cell.volume, ADD_VALUES));
        }

      OpenSnPETScCall(MatSetValue(A_, row, row, diag, ADD_VALUES));
    }
  }

  OpenSnPETScCall(MatAssemblyBegin(A_, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(MatAssemblyEnd(A_, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(KSPSetOperators(ksp_, A_, A_));
  OpenSnPETScCall(KSPSetUp(ksp_));
}

double
CMFDAcceleration::ComputeOutwardCurrent(const CMFDCoarseCell& coarse_cell,
                                        const std::size_t face_index,
                                        const unsigned int coarse_group) const
{
  const auto [owner_partial_current, neighbor_partial_current] =
    ComputePartialOutwardCurrents(coarse_cell, face_index, coarse_group);
  return owner_partial_current - neighbor_partial_current;
}

std::pair<double, double>
CMFDAcceleration::ComputePartialOutwardCurrents(const CMFDCoarseCell& coarse_cell,
                                                const std::size_t face_index,
                                                const unsigned int coarse_group) const
{
  const auto& grid = *do_problem_.GetGrid();
  const auto& coarse_face = coarse_cell.faces.at(face_index);
  const auto& outflow_views = do_problem_.GetCellOutflowViews();

  double owner_partial_current = 0.0;
  double neighbor_partial_current = 0.0;
  for (const auto& fine_face : coarse_face.fine_faces)
  {
    double owner_outflow = 0.0;
    if (fine_face.cell_partition_id == opensn::mpi_comm.rank())
    {
      const auto& fine_cell = grid.GetGlobalCell(fine_face.cell_id);
      for (unsigned int g = FineGroupBegin(coarse_group); g < FineGroupEnd(coarse_group); ++g)
        owner_outflow +=
          outflow_views[fine_cell.local_id].Get(fine_face.face_index, first_group_ + g);
    }
    else
    {
      const auto key =
        std::make_tuple(fine_face.cell_id,
                        fine_face.face_index,
                        fine_face.neighbor_id.value_or(std::numeric_limits<uint64_t>::max()),
                        coarse_group);
      const auto cached_outflow = face_current_cache_.find(key);
      OpenSnLogicalErrorIf(cached_outflow == face_current_cache_.end(),
                           "Unable to find matching remote owner face for CMFD current.");
      owner_outflow = cached_outflow->second;
    }
    owner_partial_current += owner_outflow;

    const auto neighbor_id = fine_face.neighbor_id;
    if (not neighbor_id.has_value())
    {
      continue;
    }

    if (fine_face.neighbor_partition_id == opensn::mpi_comm.rank())
    {
      const auto& neighbor_cell = grid.GetGlobalCell(*neighbor_id);
      bool found_face = false;
      for (std::size_t nf = 0; nf < neighbor_cell.faces.size(); ++nf)
      {
        const auto& neighbor_face = neighbor_cell.faces[nf];
        if (neighbor_face.has_neighbor and neighbor_face.neighbor_id == fine_face.cell_id)
        {
          double neighbor_outflow = 0.0;
          for (unsigned int g = FineGroupBegin(coarse_group); g < FineGroupEnd(coarse_group); ++g)
            neighbor_outflow += outflow_views[neighbor_cell.local_id].Get(nf, first_group_ + g);
          neighbor_partial_current += neighbor_outflow;
          found_face = true;
          break;
        }
      }
      OpenSnLogicalErrorIf(not found_face,
                           "Unable to find matching local neighbor face for CMFD current.");
    }
    else
    {
      const auto key = std::make_tuple(
        *neighbor_id, std::numeric_limits<std::size_t>::max(), fine_face.cell_id, coarse_group);
      const auto neighbor_outflow = face_current_cache_.find(key);
      OpenSnLogicalErrorIf(neighbor_outflow == face_current_cache_.end(),
                           "Unable to find matching remote neighbor face for CMFD current.");
      neighbor_partial_current += neighbor_outflow->second;
    }
  }

  return {owner_partial_current, neighbor_partial_current};
}

std::vector<double>
CMFDAcceleration::SolveCoarseSystem(const double k_eff,
                                    const std::vector<double>& coarse_source_phi) const
{
  OpenSnInvalidArgumentIf(coarse_source_phi.size() !=
                            coarse_mesh_.NumLocalCells() * num_coarse_groups_,
                          "Coarse source scalar flux vector size mismatch.");
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_db_);

  AssembleRHS(rhs_, k_eff, coarse_source_phi);

  Vec x = nullptr;
  OpenSnPETScCall(VecDuplicate(rhs_, &x));
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    const auto coarse_offset = coarse_cell.local_id * num_coarse_groups_;
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
      OpenSnPETScCall(VecSetValue(x,
                                  MapDOF(coarse_cell.global_id, cg),
                                  coarse_source_phi[coarse_offset + cg],
                                  INSERT_VALUES));
  }
  OpenSnPETScCall(VecAssemblyBegin(x));
  OpenSnPETScCall(VecAssemblyEnd(x));

  KSPType ksp_type = nullptr;
  OpenSnPETScCall(KSPGetType(ksp_, &ksp_type));
  const bool use_nonzero_initial_guess =
    ksp_type == nullptr or std::string(ksp_type) != std::string(KSPPREONLY);
  OpenSnPETScCall(
    KSPSetInitialGuessNonzero(ksp_, use_nonzero_initial_guess ? PETSC_TRUE : PETSC_FALSE));
  OpenSnPETScCall(KSPSolve(ksp_, rhs_, x));
  PetscInt ksp_iterations = 0;
  OpenSnPETScCall(KSPGetIterationNumber(ksp_, &ksp_iterations));
  last_ksp_iterations_ = static_cast<int>(ksp_iterations);
  KSPConvergedReason ksp_reason = KSP_CONVERGED_ITERATING;
  OpenSnPETScCall(KSPGetConvergedReason(ksp_, &ksp_reason));

  // PETSc reports success for every direct solve and tests the preconditioned residual of
  // iterative ones, so a near-singular coarse operator can pass with a useless solution. The
  // solve is accepted only if the true residual is within true_residual_factor of the requested
  // tolerance. The factor allows for the gap between preconditioned and true residual norms.
  Vec residual = nullptr;
  OpenSnPETScCall(VecDuplicate(rhs_, &residual));
  OpenSnPETScCall(MatMult(A_, x, residual));
  OpenSnPETScCall(VecAYPX(residual, -1.0, rhs_));
  PetscReal residual_norm = 0.0;
  PetscReal rhs_norm = 0.0;
  OpenSnPETScCall(VecNorm(residual, NORM_2, &residual_norm));
  OpenSnPETScCall(VecNorm(rhs_, NORM_2, &rhs_norm));
  OpenSnPETScCall(VecDestroy(&residual));
  const double true_residual_tolerance =
    true_residual_factor * std::max(l_rel_tol_ * static_cast<double>(rhs_norm), l_abs_tol_);
  last_ksp_converged_ = ksp_reason > 0 and std::isfinite(static_cast<double>(residual_norm)) and
                        static_cast<double>(residual_norm) <= true_residual_tolerance;

  std::vector<int64_t> indices;
  indices.reserve(coarse_phi_new_.size());
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
      indices.push_back(MapDOF(coarse_cell.global_id, cg));

  std::vector<double> coarse_phi;
  CopyGlobalVecToSTLvector(x, indices, coarse_phi);

  OpenSnPETScCall(VecDestroy(&x));
  return coarse_phi;
}

void
CMFDAcceleration::AssembleRHS(Vec rhs,
                              const double k_eff,
                              const std::vector<double>& coarse_source_phi) const
{
  OpenSnInvalidArgumentIf(coarse_source_phi.size() !=
                            coarse_mesh_.NumLocalCells() * num_coarse_groups_,
                          "Coarse source scalar flux vector size mismatch.");

  OpenSnPETScCall(VecSet(rhs, 0.0));
  std::vector<double> production;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    if (not ComputeCoarseProduction(homogenized_xs_.at(coarse_cell.local_id), production))
      continue;

    const auto coarse_offset = coarse_cell.local_id * num_coarse_groups_;
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
    {
      double rhs_value = 0.0;
      for (unsigned int cgp = 0; cgp < num_coarse_groups_; ++cgp)
        rhs_value +=
          production[cg * num_coarse_groups_ + cgp] * coarse_source_phi[coarse_offset + cgp];
      rhs_value *= coarse_cell.volume / k_eff;
      const auto row = MapDOF(coarse_cell.global_id, cg);
      OpenSnPETScCall(VecSetValue(rhs, row, rhs_value, ADD_VALUES));
    }
  }
  OpenSnPETScCall(VecAssemblyBegin(rhs));
  OpenSnPETScCall(VecAssemblyEnd(rhs));
}

CMFDAcceleration::BalanceResidual
CMFDAcceleration::ComputeBalanceResidual(const double k_eff,
                                         const std::vector<double>& coarse_phi,
                                         const std::vector<double>& coarse_source_phi) const
{
  OpenSnInvalidArgumentIf(coarse_phi.size() != coarse_mesh_.NumLocalCells() * num_coarse_groups_,
                          "Coarse scalar flux vector size mismatch.");

  Vec x = nullptr;
  Vec rhs = nullptr;
  Vec residual = nullptr;
  OpenSnPETScCall(VecDuplicate(rhs_, &x));
  OpenSnPETScCall(VecDuplicate(rhs_, &rhs));
  OpenSnPETScCall(VecDuplicate(rhs_, &residual));

  OpenSnPETScCall(VecSet(x, 0.0));
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    const auto coarse_offset = coarse_cell.local_id * num_coarse_groups_;
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
      OpenSnPETScCall(VecSetValue(
        x, MapDOF(coarse_cell.global_id, cg), coarse_phi[coarse_offset + cg], INSERT_VALUES));
  }
  OpenSnPETScCall(VecAssemblyBegin(x));
  OpenSnPETScCall(VecAssemblyEnd(x));

  AssembleRHS(rhs, k_eff, coarse_source_phi);
  OpenSnPETScCall(MatMult(A_, x, residual));
  OpenSnPETScCall(VecAXPY(residual, -1.0, rhs));

  PetscReal max_abs = 0.0;
  PetscReal residual_l2 = 0.0;
  PetscReal rhs_l2 = 0.0;
  OpenSnPETScCall(VecNorm(residual, NORM_INFINITY, &max_abs));
  OpenSnPETScCall(VecNorm(residual, NORM_2, &residual_l2));
  OpenSnPETScCall(VecNorm(rhs, NORM_2, &rhs_l2));

  OpenSnPETScCall(VecDestroy(&residual));
  OpenSnPETScCall(VecDestroy(&rhs));
  OpenSnPETScCall(VecDestroy(&x));

  return {static_cast<double>(max_abs),
          rhs_l2 > 0.0 ? static_cast<double>(residual_l2 / rhs_l2)
                       : std::numeric_limits<double>::infinity()};
}

CMFDAcceleration::BalanceResidual
CMFDAcceleration::ComputeTransportCurrentBalanceResidual(
  const double k_eff,
  const std::vector<double>& coarse_phi,
  const std::vector<double>& coarse_source_phi) const
{
  OpenSnInvalidArgumentIf(coarse_phi.size() != coarse_mesh_.NumLocalCells() * num_coarse_groups_,
                          "Coarse scalar flux vector size mismatch.");
  OpenSnInvalidArgumentIf(coarse_source_phi.size() !=
                            coarse_mesh_.NumLocalCells() * num_coarse_groups_,
                          "Coarse source scalar flux vector size mismatch.");

  double local_max_abs = 0.0;
  std::vector<std::pair<double, double>> residual_rhs;
  residual_rhs.reserve(LocalUnknownCount());

  std::vector<double> scattering;
  std::vector<double> production;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    const auto& xs = homogenized_xs_.at(coarse_cell.local_id);
    ComputeCoarseScattering(xs, scattering);
    ComputeCoarseProduction(xs, production);
    const auto coarse_offset = coarse_cell.local_id * num_coarse_groups_;

    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
    {
      const double phi = coarse_phi[coarse_offset + cg];
      double lhs = xs.removal[cg] * coarse_cell.volume * phi;

      for (std::size_t f = 0; f < coarse_cell.faces.size(); ++f)
      {
        const auto& face = coarse_cell.faces[f];
        if (face.has_neighbor)
          lhs += ComputeOutwardCurrent(coarse_cell, f, cg);
        else
        {
          const auto bc_it = do_problem_.GetBoundaryDefinitions().find(face.neighbor_id);
          const bool reflective = bc_it != do_problem_.GetBoundaryDefinitions().end() and
                                  bc_it->second.type == LBSBoundaryType::REFLECTING;
          if (not reflective)
            lhs += ComputeOutwardCurrent(coarse_cell, f, cg);
        }
      }

      for (unsigned int cgp = 0; cgp < num_coarse_groups_; ++cgp)
        if (cgp != cg)
        {
          const auto sigma_s = scattering[cg * num_coarse_groups_ + cgp];
          lhs -= sigma_s * coarse_cell.volume * coarse_phi[coarse_offset + cgp];
        }

      double rhs = 0.0;
      for (unsigned int cgp = 0; cgp < num_coarse_groups_; ++cgp)
        rhs += production[cg * num_coarse_groups_ + cgp] * coarse_source_phi[coarse_offset + cgp];
      rhs *= coarse_cell.volume / k_eff;

      const double residual = lhs - rhs;
      local_max_abs = std::max(local_max_abs, std::fabs(residual));
      residual_rhs.emplace_back(residual, rhs);
    }
  }

  double global_max_abs = 0.0;
  mpi_comm.all_reduce(local_max_abs, global_max_abs, mpi::op::max<double>());
  return {global_max_abs, CMFDRelativeBalanceResidual(residual_rhs)};
}

double
CMFDAcceleration::ComputeCoarseFissionProduction(const std::vector<double>& coarse_phi) const
{
  OpenSnInvalidArgumentIf(coarse_phi.size() != coarse_mesh_.NumLocalCells() * num_coarse_groups_,
                          "Coarse scalar flux vector size mismatch.");

  double local_production = 0.0;
  std::vector<double> production;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    if (not ComputeCoarseProduction(homogenized_xs_.at(coarse_cell.local_id), production))
      continue;

    const auto coarse_offset = coarse_cell.local_id * num_coarse_groups_;
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
      for (unsigned int cgp = 0; cgp < num_coarse_groups_; ++cgp)
        local_production += production[cg * num_coarse_groups_ + cgp] *
                            coarse_phi[coarse_offset + cgp] * coarse_cell.volume;
  }

  double global_production = 0.0;
  mpi_comm.all_reduce(local_production, global_production, mpi::op::sum<double>());
  return global_production;
}

CMFDAcceleration::FluxUpdateDiagnostics
CMFDAcceleration::AnalyzeFluxUpdate(std::span<const double> phi, const double k_eff) const
{
  const auto& transport_views = do_problem_.GetCellTransportViews();
  const auto& grid = *do_problem_.GetGrid();
  double local_min_phi = std::numeric_limits<double>::max();
  bool local_nonfinite = false;
  for (const auto& cell : grid.GetLocalCells())
  {
    const auto& transport_view = transport_views[cell->local_id];
    for (int i = 0; i < transport_view.GetNumNodes(); ++i)
    {
      for (unsigned int g = 0; g < num_groups_; ++g)
      {
        const auto value = phi[transport_view.MapDOF(i, 0, first_group_ + g)];
        local_nonfinite = local_nonfinite or not std::isfinite(value);
        local_min_phi = std::min(local_min_phi, value);
      }
    }
  }

  FluxUpdateDiagnostics diagnostics;
  int global_nonfinite = 0;
  int global_invalid_k = 0;
  opensn::mpi_comm.all_reduce(local_min_phi, diagnostics.min_scalar_flux, mpi::op::min<double>());
  opensn::mpi_comm.all_reduce(local_nonfinite ? 1 : 0, global_nonfinite, mpi::op::max<int>());
  opensn::mpi_comm.all_reduce(
    k_eff <= 0.0 or not std::isfinite(k_eff) ? 1 : 0, global_invalid_k, mpi::op::max<int>());
  diagnostics.has_nonfinite_flux = global_nonfinite != 0;
  diagnostics.has_invalid_k = global_invalid_k != 0;
  return diagnostics;
}

double
CMFDAcceleration::ApplyFluxCorrectionWithDamping(std::span<const double> transport_phi_new,
                                                 const std::vector<double>& coarse_phi,
                                                 const double old_fission_production,
                                                 const double transport_k_eff,
                                                 double& applied_damping,
                                                 unsigned int& attempts,
                                                 FluxUpdateDiagnostics& diagnostics,
                                                 bool& skipped_correction,
                                                 std::string& skip_reason)
{
  std::vector<double> unrelaxed_coarse_delta_phi(coarse_phi.size(), 0.0);
  for (size_t i = 0; i < coarse_phi.size(); ++i)
    unrelaxed_coarse_delta_phi[i] = coarse_phi[i] - coarse_phi_new_[i];

  double damping = relaxation_;
  attempts = 0;
  skipped_correction = false;
  skip_reason.clear();
  applied_damping = 0.0;
  std::string rejection_reason = "correction_damping_exhausted";
  const auto transport_diagnostics = AnalyzeFluxUpdate(transport_phi_new, transport_k_eff);
  OpenSnLogicalErrorIf(transport_diagnostics.has_invalid_k,
                       "CMFD input transport update has an invalid k-eigenvalue.");
  OpenSnLogicalErrorIf(transport_diagnostics.has_nonfinite_flux,
                       "CMFD input transport update has non-finite scalar flux values.");

  for (; attempts < correction_max_attempts_; ++attempts)
  {
    if (attempts > 0 and damping < correction_min_damping_)
      break;

    std::vector<double> coarse_delta_phi(unrelaxed_coarse_delta_phi.size(), 0.0);
    for (size_t i = 0; i < unrelaxed_coarse_delta_phi.size(); ++i)
      coarse_delta_phi[i] = damping * unrelaxed_coarse_delta_phi[i];
    std::vector<double> candidate_coarse_phi(coarse_phi_new_.size(), 0.0);
    for (size_t i = 0; i < candidate_coarse_phi.size(); ++i)
      candidate_coarse_phi[i] = coarse_phi_new_[i] + coarse_delta_phi[i];

    // The correction scales the fine flux by these coarse ratios. A ratio that is not finite and
    // positive would change the sign of the transport flux, so damp the correction instead. Signs
    // the transport update already has are kept: the ratios only rescale them.
    std::size_t sign_changing_ratios = 0;
    opensn::mpi_comm.all_reduce(CMFDCountSignChangingRatios(coarse_phi_new_, candidate_coarse_phi),
                                sign_changing_ratios,
                                mpi::op::sum<std::size_t>());
    if (sign_changing_ratios > 0)
    {
      rejection_reason = "sign_change_guard";
      damping *= 0.5;
      continue;
    }

    std::vector<double> candidate_phi_new(transport_phi_new.begin(), transport_phi_new.end());
    CMFDProlongateScalarFluxRatio(do_problem_,
                                  first_group_,
                                  num_groups_,
                                  group_aggregation_size_,
                                  coarse_mesh_,
                                  coarse_phi_new_,
                                  candidate_coarse_phi,
                                  candidate_phi_new);
    const double candidate_fission_production =
      ComputeFissionProduction(do_problem_, candidate_phi_new);
    const double candidate_k_eff =
      candidate_fission_production / old_fission_production * solver_->GetEigenvalue();
    diagnostics = AnalyzeFluxUpdate(candidate_phi_new, candidate_k_eff);
    if (not diagnostics.has_invalid_k and not diagnostics.has_nonfinite_flux)
    {
      phi_new_local_.Assign(candidate_phi_new);
      applied_damping = damping;
      ++attempts;
      return candidate_k_eff;
    }

    rejection_reason = diagnostics.has_invalid_k ? "invalid_k" : "nonfinite_flux";

    damping *= 0.5;
  }

  diagnostics = transport_diagnostics;
  phi_new_local_.Assign(transport_phi_new);
  skipped_correction = true;
  skip_reason = rejection_reason;
  if (verbose_ or outer_iteration_ < 5 or outer_iteration_ % 25 == 0)
    log.Log0Warning() << no_wrap << "CMFD correction rejected after " << attempts
                      << " damping attempts; using the unaccelerated transport update. "
                      << "Transport minimum scalar flux = " << diagnostics.min_scalar_flux << ".";
  return transport_k_eff;
}

} // namespace opensn
