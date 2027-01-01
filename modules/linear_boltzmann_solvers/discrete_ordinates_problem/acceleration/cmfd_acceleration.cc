// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_vector_tools.h"
#include "framework/parameters/input_parameters.h"
#include "framework/logging/log.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/mesh/logical_volume/logical_volume.h"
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
#include <array>
#include <cmath>
#include <iomanip>
#include <iterator>
#include <limits>
#include <numeric>
#include <sstream>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace opensn
{
namespace
{

/// Consecutive skipped corrections after which CMFD warns that it is not accelerating.
constexpr unsigned int persistent_skip_warning_count = 5;
// Updates whose changes the owning power iteration's convergence test uses: three changes give the
// two ratios of successive changes from which ConvergenceRateEstimator estimates the rate.
constexpr unsigned int updates_per_convergence_test = 3;
// A coarse-group flux sum within this fraction of the sum of its magnitudes is indistinguishable
// from roundoff, so homogenization falls back to volume weights for that coarse group.
constexpr double homogenization_cancellation_tolerance =
  64.0 * std::numeric_limits<double>::epsilon();
// Tolerances and iteration limit of the coarse linear solves. A solve is accepted when its
// normwise backward error is within the relative tolerance in effect after petsc_options (see
// SolveCoarseSystem).
constexpr double coarse_linear_rel_tol = 1.0e-10;
constexpr double coarse_linear_abs_tol = 1.0e-200;
constexpr int coarse_linear_max_its = 1000;
// The coarse eigensolve is an inner iteration of the power iteration. Its flux and k tolerances
// are this fraction eta (the forcing term) of the change the transport sweep made to the
// restricted flux, so that its error perturbs each outer update by at most eta times the update's
// change (Dembo, Eisenstat and Steihaug, Inexact Newton methods, SIAM J. Numer. Anal. 19, 1982,
// for inner tolerances proportional to the outer change). The outer iteration converges linearly
// with some rate rho, and a change is at most (1 + rho) times the error, so the perturbed rate is
// at most rho + eta (1 + rho). With eta = 1e-2 that stays below one while rho < (1 - eta) /
// (1 + eta) = 0.98, coarse cells up to about 13 mean free paths. Measured rates agree with the
// Fourier rates of exact coarse solves up to 0.988, so the bound is not reached in practice. A
// forcing term scaled with the margin, eta = kappa (1 - rho) / 2, would keep the bound below one
// for every rho, at the cost of an estimate of rho.
constexpr double coarse_pi_relative_tol = 1.0e-2;
// Iteration limit of the coarse eigensolve. It bounds cost, not accuracy: 1000 iterations reduce
// an error by 1e-12 at any convergence rate up to 0.97, and a slower coarse iteration means a
// nearly degenerate coarse eigenproblem. A solve that reaches the limit is not used: its correction
// is skipped with a warning, so the limit never changes a result.
constexpr int coarse_pi_max_its = 1000;
// Within-group tolerance of a transport update. Small enough that each update runs its full
// number of sweeps.
constexpr double transport_update_abs_tol = 1.0e-12;
// Largest reactor_lattice shape value. It bounds the edge array of an axis to 128 MiB on every
// rank, far beyond any lattice of transport cells.
constexpr int max_lattice_cells_per_axis = 1 << 24;
// Number of coarse groups the automatic coarse_groups choice targets. It sets the cost of the
// coarse problem, not its fixed point: the partial-current closure makes the coarse balance
// consistent with the transport iterate for any grouping, so every grouping converges to the
// transport eigenpair. Fewer groups make each coarse solve cheaper, and more groups resolve more of
// the energy coupling and can need fewer updates. Users set coarse_groups to change it.
constexpr unsigned int auto_coarse_groups = 16;
// An LU factorization of the coarse operator is used while its estimated memory is at most this
// many bytes per MPI rank, and FGMRES with an additive Schwarz preconditioner otherwise. It is a
// memory budget: both solvers are accepted by the same backward-error test, so the choice changes
// cost, not results. petsc_options override it.
constexpr double coarse_direct_bytes_per_rank = 1.0 * 1024 * 1024 * 1024;
// Convergence rate per update of the power iteration with CMFD and one sweep per update against
// the coarse-cell thickness in transport mean free paths: the spectral radius of the update
// linearized about the critical infinite medium, from the Fourier analysis
// tools/analysis/cmfd_fourier_analysis.py --study keigen, with one transport cell per coarse cell
// and 16 directions. The sweep's lagged scattering and fission sources together have the ratio
// one, so the rate does not depend on the scattering ratio. It depends on the coarse-cell
// thickness and hardly on the number of transport cells in it.
constexpr std::array<double, 11> fourier_thickness = {
  0.25, 0.5, 1.0, 1.35, 2.0, 3.0, 4.0, 5.4, 8.0, 16.0, 22.0};
constexpr std::array<double, 11> fourier_rate = {
  0.295, 0.397, 0.576, 0.660, 0.761, 0.847, 0.893, 0.929, 0.961, 0.988, 0.993};
// Coarse cells thicker than this many transport mean free paths in some direction get a warning:
// CMFD then converges by 0.85 or more per update, 14 or more updates per decade of error. The
// threshold only selects when to warn.
constexpr double optically_thick_mfp = 3.0;
// The warning suggests coarse cells of at most this many mean free paths, which converge by 0.76
// per update, 8 updates per decade. It only sets the cell size the warning suggests.
constexpr double recommended_coarse_mfp = 2.0;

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

std::vector<double>
BuildUniformEdges(const double origin, const double pitch, const int count)
{
  const auto num_edges = static_cast<std::size_t>(count) + 1;
  std::vector<double> edges(num_edges);
  for (std::size_t i = 0; i < num_edges; ++i)
    edges[i] = origin + static_cast<double>(i) * pitch;
  return edges;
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
 *
 * The centroid of a nonconvex coarse cell can lie on one of its faces. That half has no resistance,
 * so its transmissibility is infinite and the interface coupling is the neighbor's half.
 */
double
HalfTransmissibility(const double diffusion_coefficient,
                     const Vector3& cell_centroid,
                     const Vector3& face_centroid,
                     const double face_area)
{
  const double distance = (face_centroid - cell_centroid).Norm();
  if (distance <= 0.0)
    return std::numeric_limits<double>::infinity();
  return diffusion_coefficient * face_area / distance;
}

/**
 * Diffusion coupling of two coarse cells across a face: the harmonic combination of the two half
 * transmissibilities. An infinite half leaves the other half.
 */
double
InterfaceDiffusionCoefficient(const double owner_half_transmissibility,
                              const double neighbor_half_transmissibility)
{
  const bool owner_infinite = std::isinf(owner_half_transmissibility);
  const bool neighbor_infinite = std::isinf(neighbor_half_transmissibility);
  OpenSnLogicalErrorIf(owner_infinite and neighbor_infinite,
                       "The centroids of two neighboring CMFD coarse cells both lie on their "
                       "common face.");
  if (owner_infinite)
    return neighbor_half_transmissibility;
  if (neighbor_infinite)
    return owner_half_transmissibility;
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
  out << "CMFD_ACCEL category=" << category;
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

} // namespace

InputParameters
CMFDAcceleration::GetInputParameters()
{
  auto params = DiscreteOrdinatesKEigenAcceleration::GetInputParameters();

  params.AddOptionalParameter(
    "coarse_mesh",
    std::string("local_aggregation"),
    "CMFD coarse mesh. A string selects a type with its defaults, which only \"identity\" and "
    "the aggregation types have, and a dict selects a type with its parameters. The type "
    "\"local_aggregation\" (dict key \"size\", the target number of fine cells per coarse cell, "
    "default 32) builds aggregates within each MPI rank. The type \"global_aggregation\" (key "
    "\"size\") builds connected aggregates that may span ranks. The overlay types assign each "
    "transport cell by its centroid and give one coarse cell per face-connected part of the "
    "transport cells of each region, so an empty region gives none. Their regions are the lattice "
    "cells and axial layers of \"reactor_lattice\" (keys \"origin\" [x, y], \"pitch\" [px, py], "
    "\"shape\" [nx, ny] and optional \"axial_edges\"), the boxes of \"cartesian\" (keys "
    "\"x_edges\", \"y_edges\", \"z_edges\", each optional but not all empty) and the volumes "
    "of \"logical_volumes\" (key \"volumes\"). The type "
    "\"identity\" gives one coarse cell per transport cell and is meant for testing. Coarse "
    "cells may contain several materials. The coarse-cell coefficients are homogenized from "
    "the transport flux.");
  params.SetParameterTypeMismatchAllowed("coarse_mesh");
  params.AddOptionalParameter(
    "coarse_groups",
    std::string("auto"),
    "Number of CMFD energy groups, or \"auto\". The transport groups are split into consecutive "
    "coarse groups of ceil(G / coarse_groups) fine groups each, which may give fewer coarse "
    "groups than requested. The choice \"auto\" keeps every group when G <= 16 and targets 16 "
    "coarse groups otherwise.");
  params.SetParameterTypeMismatchAllowed("coarse_groups");

  params.ChangeExistingParamToOptional("name", "CMFDAcceleration");
  params.ChangeExistingParamToOptional(
    "verbose", false, "If true, prints CMFD coarse-mesh, correction and timing diagnostics.");
  params.ChangeExistingParamToOptional(
    "petsc_options",
    std::string(""),
    "PETSc options for the coarse linear solver, without the options prefix, which is the "
    "accelerator name followed by \"_\". Options that set the KSP or PC type replace the "
    "automatic choice of the coarse linear solver.");

  return params;
}

std::shared_ptr<CMFDAcceleration>
CMFDAcceleration::Create(const ParameterBlock& params)
{
  return CreateObject<CMFDAcceleration>("CMFDAcceleration", params);
}

namespace
{

/**
 * The numbers of an optional array parameter as doubles. Python stores an integer element such as
 * 0 in [0, 1.5] as an integer, so each element is converted on its own.
 */
std::vector<double>
OptionalDoubles(const ParameterBlock& block, const std::string& key)
{
  std::vector<double> values;
  if (not block.Has(key))
    return values;
  const auto& array = block.GetParam(key);
  if (array.GetType() != ParameterBlockType::ARRAY)
    throw std::invalid_argument("CMFDAcceleration coarse_mesh: \"" + key + "\" must be a list.");
  for (const auto& element : array.GetParameters())
  {
    if (element.GetType() == ParameterBlockType::INTEGER)
      values.push_back(static_cast<double>(element.GetValue().GetIntegerValue()));
    else if (element.GetType() == ParameterBlockType::FLOAT)
      values.push_back(element.GetValue().GetFloatValue());
    else
      throw std::invalid_argument("CMFDAcceleration coarse_mesh: \"" + key +
                                  "\" must hold numbers.");
  }
  return values;
}

} // namespace

CMFDAcceleration::CoarseMeshSpec
CMFDAcceleration::ParseCoarseMeshSpec(const InputParameters& params)
{
  CoarseMeshSpec spec;
  const auto& coarse_mesh = params.GetParam("coarse_mesh");
  const auto Fail = [](const std::string& message)
  { throw std::invalid_argument("CMFDAcceleration coarse_mesh: " + message); };

  if (coarse_mesh.GetType() == ParameterBlockType::STRING)
    spec.type = coarse_mesh.GetValue().GetStringValue();
  else if (coarse_mesh.GetType() == ParameterBlockType::BLOCK)
  {
    if (not coarse_mesh.Has("type"))
      Fail("a dict needs a \"type\" key.");
    spec.type = coarse_mesh.GetParamValue<std::string>("type");
  }
  else
    Fail("expected a string or a dict.");

  const std::map<std::string, std::set<std::string>> allowed_keys = {
    {"identity", {"type"}},
    {"local_aggregation", {"type", "size"}},
    {"global_aggregation", {"type", "size"}},
    {"reactor_lattice", {"type", "origin", "pitch", "shape", "axial_edges"}},
    {"cartesian", {"type", "x_edges", "y_edges", "z_edges"}},
    {"logical_volumes", {"type", "volumes"}}};
  const auto allowed = allowed_keys.find(spec.type);
  if (allowed == allowed_keys.end())
    Fail("unknown type \"" + spec.type +
         "\". Valid types are identity, local_aggregation, global_aggregation, "
         "reactor_lattice, cartesian, and logical_volumes.");

  if (coarse_mesh.GetType() == ParameterBlockType::BLOCK)
  {
    for (const auto& entry : coarse_mesh.GetParameters())
      if (allowed->second.count(entry.GetName()) == 0)
        Fail("type \"" + spec.type + "\" does not take the key \"" + entry.GetName() + "\".");
    if (coarse_mesh.Has("size"))
      spec.size = coarse_mesh.GetParamValue<int>("size");
    spec.x_edges = OptionalDoubles(coarse_mesh, "x_edges");
    spec.y_edges = OptionalDoubles(coarse_mesh, "y_edges");
    spec.z_edges = OptionalDoubles(coarse_mesh, "z_edges");
    spec.lattice_origin = OptionalDoubles(coarse_mesh, "origin");
    spec.lattice_pitch = OptionalDoubles(coarse_mesh, "pitch");
    spec.lattice_axial_edges = OptionalDoubles(coarse_mesh, "axial_edges");
    if (coarse_mesh.Has("shape"))
      spec.lattice_shape = coarse_mesh.GetParamVectorValue<int>("shape");
    if (coarse_mesh.Has("volumes"))
      spec.logical_volumes =
        coarse_mesh.GetParamVectorValue<std::shared_ptr<LogicalVolume>>("volumes");
    if (spec.type == "reactor_lattice" and
        (spec.lattice_origin.empty() or spec.lattice_pitch.empty() or spec.lattice_shape.empty()))
      Fail(R"(type "reactor_lattice" needs "origin", "pitch", and "shape".)");
    if (spec.type == "logical_volumes" and spec.logical_volumes.empty())
      Fail(R"(type "logical_volumes" needs a nonempty "volumes" list.)");
    if (spec.type == "cartesian" and spec.x_edges.empty() and spec.y_edges.empty() and
        spec.z_edges.empty())
      Fail(R"(type "cartesian" needs at least one of "x_edges", "y_edges", "z_edges".)");
  }
  else if (spec.type == "reactor_lattice" or spec.type == "cartesian" or
           spec.type == "logical_volumes")
    Fail("type \"" + spec.type + "\" needs a dict with its geometry.");

  if (spec.size < 1)
    Fail("the aggregation \"size\" must be at least 1.");
  return spec;
}

unsigned int
CMFDAcceleration::ParseGroupAggregationSize(const InputParameters& params,
                                            const unsigned int num_groups)
{
  const auto& coarse_groups = params.GetParam("coarse_groups");
  unsigned int target = 0;
  if (coarse_groups.GetType() == ParameterBlockType::STRING)
  {
    if (coarse_groups.GetValue().GetStringValue() != "auto")
      throw std::invalid_argument(
        "CMFDAcceleration coarse_groups: expected a positive integer or \"auto\".");
    target = num_groups <= auto_coarse_groups ? num_groups : auto_coarse_groups;
  }
  else if (coarse_groups.GetType() == ParameterBlockType::INTEGER)
  {
    const auto value = coarse_groups.GetValue().GetIntegerValue();
    if (value < 1)
      throw std::invalid_argument("CMFDAcceleration coarse_groups: must be at least 1.");
    target = static_cast<unsigned int>(std::min<int64_t>(value, num_groups));
  }
  else
    throw std::invalid_argument(
      "CMFDAcceleration coarse_groups: expected a positive integer or \"auto\".");
  return (num_groups + target - 1) / target;
}

CMFDAcceleration::CMFDAcceleration(const InputParameters& params)
  : DiscreteOrdinatesKEigenAcceleration(params),
    coarse_mesh_spec_(ParseCoarseMeshSpec(params)),
    num_groups_(do_problem_.GetNumGroups()),
    group_aggregation_size_(ParseGroupAggregationSize(params, num_groups_)),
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
  if (A_shift_)
    OpenSnPETScCall(MatDestroy(&A_shift_));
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

  const auto& spec = coarse_mesh_spec_;
  const auto CheckEdges = [&](const std::vector<double>& edges, const std::string& name)
  {
    if (edges.empty())
      return;
    if (edges.size() < 2)
    {
      errors.emplace_back(GetName() + " requires at least two " + name + " values.");
      return;
    }
    for (std::size_t i = 0; i < edges.size(); ++i)
    {
      if (not std::isfinite(edges[i]))
      {
        errors.emplace_back(GetName() + " requires finite " + name + " values.");
        return;
      }
      if (i > 0 and edges[i] <= edges[i - 1])
      {
        errors.emplace_back(GetName() + " requires strictly increasing " + name + ".");
        return;
      }
    }
  };
  if (spec.type == "cartesian")
  {
    CheckEdges(spec.x_edges, "x_edges");
    CheckEdges(spec.y_edges, "y_edges");
    CheckEdges(spec.z_edges, "z_edges");
  }
  else if (spec.type == "reactor_lattice")
  {
    if (spec.lattice_origin.size() != 2)
      errors.emplace_back(GetName() + " requires two reactor_lattice origin values (x and y).");
    if (spec.lattice_pitch.size() != 2 or
        std::any_of(spec.lattice_pitch.begin(),
                    spec.lattice_pitch.end(),
                    [](const double value) { return not std::isfinite(value) or value <= 0.0; }))
      errors.emplace_back(GetName() + " requires two finite positive reactor_lattice pitches.");
    if (spec.lattice_shape.size() != 2 or std::any_of(spec.lattice_shape.begin(),
                                                      spec.lattice_shape.end(),
                                                      [](const int value) { return value <= 0; }))
      errors.emplace_back(GetName() + " requires two positive reactor_lattice shape values.");
    // Each shape value sets the length of an edge array that every rank builds, so it is bounded.
    // Lattice cells may be empty, so the bound is not tied to the number of transport cells.
    if (std::any_of(spec.lattice_shape.begin(),
                    spec.lattice_shape.end(),
                    [](const int value) { return value > max_lattice_cells_per_axis; }))
      errors.emplace_back(GetName() + " reactor_lattice shape values must not exceed " +
                          std::to_string(max_lattice_cells_per_axis) + ".");
    if (std::any_of(spec.lattice_origin.begin(),
                    spec.lattice_origin.end(),
                    [](const double value) { return not std::isfinite(value); }))
      errors.emplace_back(GetName() + " requires finite reactor_lattice origin values.");
    if (spec.lattice_origin.size() == 2 and spec.lattice_pitch.size() == 2 and
        spec.lattice_shape.size() == 2)
      for (std::size_t d = 0; d < 2; ++d)
        if (not std::isfinite(spec.lattice_origin[d] +
                              spec.lattice_pitch[d] * static_cast<double>(spec.lattice_shape[d])))
          errors.emplace_back(GetName() + " reactor_lattice extent must be finite.");
    CheckEdges(spec.lattice_axial_edges, "reactor_lattice axial_edges");
  }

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

  // The coarse balance models scattering with the zeroth moment only. It is the restriction of the
  // transport balance only if the angular integral of the discrete source, row 0 of D^T M applied
  // to the source moments, is its zeroth moment. A quadrature that does not integrate a harmonic
  // of the scattering source over the sphere adds that moment's scattering source to the
  // transport balance, so the CMFD fixed point is not a transport eigenpair. ZerothMomentAliasing
  // tests only the moments the quadrature has, so the order checked is the smaller of the cross
  // section and quadrature orders. Transport truncates the source to the quadrature's order, so
  // that is the order of the source. The check does not rely on the threshold alone: aliasing below
  // it that moves the CMFD fixed point beyond the solver's tolerances fails the power iteration's
  // final check without acceleration.
  unsigned int xs_scattering_order = 0;
  for (const auto& [block_id, xs] : do_problem_.GetBlockID2XSMap())
    xs_scattering_order = std::max(xs_scattering_order, xs->GetScatteringOrder());
  const auto& groupsets = do_problem_.GetGroupsets();
  for (std::size_t gs = 0; gs < groupsets.size(); ++gs)
  {
    const auto& quadrature = groupsets[gs].quadrature;
    if (quadrature == nullptr)
      continue;
    const double aliasing = quadrature->ZerothMomentAliasing(xs_scattering_order);
    if (aliasing > AngularQuadrature::moment_operator_tolerance)
    {
      std::ostringstream message;
      message << GetName() << " requires an angular quadrature that integrates the spherical "
              << "harmonics of the scattering source over the unit sphere exactly. The quadrature "
              << "of groupset " << gs << " does not (largest |(D^T M)_0j| = " << aliasing
              << " through scattering order "
              << std::min(xs_scattering_order, quadrature->GetScatteringOrder())
              << "), so the transport balance contains higher-order scattering sources that the "
                 "coarse balance omits. Increase the polar order of the quadrature or reduce its "
                 "scattering order.";
      errors.emplace_back(message.str());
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

  // Every coarse-mesh type may combine materials in one coarse cell. Homogenization weights each
  // material by its transport flux, so that the coarse cell preserves the reaction rates.
  const auto& spec = coarse_mesh_spec_;
  const auto& grid = *do_problem_.GetGrid();
  if (spec.type == "identity")
    coarse_mesh_ = CMFDCoarseMesh::BuildIdentity(grid);
  else if (spec.type == "local_aggregation")
    coarse_mesh_ = CMFDCoarseMesh::BuildLocalAggregation(grid, spec.size, true);
  else if (spec.type == "global_aggregation")
    coarse_mesh_ = CMFDCoarseMesh::BuildGlobalAggregation(grid, spec.size, true);
  else if (spec.type == "logical_volumes")
    coarse_mesh_ = CMFDCoarseMesh::BuildLogicalVolumeOverlay(grid, spec.logical_volumes);
  else if (spec.type == "cartesian")
    coarse_mesh_ =
      CMFDCoarseMesh::BuildCartesianOverlay(grid, spec.x_edges, spec.y_edges, spec.z_edges);
  else if (spec.type == "reactor_lattice")
    coarse_mesh_ = CMFDCoarseMesh::BuildCartesianOverlay(
      grid,
      BuildUniformEdges(
        spec.lattice_origin.at(0), spec.lattice_pitch.at(0), spec.lattice_shape.at(0)),
      BuildUniformEdges(
        spec.lattice_origin.at(1), spec.lattice_pitch.at(1), spec.lattice_shape.at(1)),
      spec.lattice_axial_edges);
  else
    OpenSnLogicalError("Unknown CMFD coarse mesh type " + spec.type + ".");

  if (const auto& diagnostics = coarse_mesh_.OverlayDiagnostics())
  {
    const double area_fraction = diagnostics->interface_area > 0.0
                                   ? diagnostics->nonconforming_area / diagnostics->interface_area
                                   : 0.0;
    log.Log() << "CMFD overlay: " << coarse_mesh_.NumGlobalCells() << " coarse cells. "
              << diagnostics->num_nonconforming_faces << " of " << diagnostics->num_interface_faces
              << " coarse-interface fine faces do not lie on an overlay plane (area fraction "
              << area_fraction << ").";
    if (diagnostics->num_thin_intervals > 0)
      log.Log0Warning() << "CMFD overlay has " << diagnostics->num_thin_intervals
                        << " occupied intervals narrower than "
                        << CMFDCoarseMesh::overlay_sliver_fraction
                        << " of the median occupied width of their axis (smallest ratio "
                        << diagnostics->min_interval_width_ratio
                        << "). Thin coarse cells give poorly scaled coarse-operator rows.";
  }

  // The centroid of a nonconvex coarse cell can lie on one of its faces. The diffusion coupling
  // then uses the neighbor's half alone, but a face on which both centroids lie has no coupling.
  // The geometry is rejected here on every rank, before the collective operator assembly.
  if (const auto degenerate_faces = coarse_mesh_.CountFacesWithBothCentroidsOnFace();
      degenerate_faces > 0)
    throw std::invalid_argument(
      "CMFDAcceleration coarse_mesh: " + std::to_string(degenerate_faces) +
      " coarse-face sides lie between two coarse cells whose centroids are both on the face, so "
      "the face has no diffusion coupling. Split the nonconvex coarse regions.");

  InitializeLinearSystem();
  InitializeHomogenization();
  BuildHomogenizedXS({}, false);
  DetermineActiveGroups();
  BuildCoarseFluxCache(false);
  AssembleOperator(false);

  CoarseMeshDiagnostics diagnostics;
  diagnostics.local_coarse_cells = coarse_mesh_.NumLocalCells();

  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    diagnostics.local_fine_cells += coarse_cell.fine_cell_ids.size();
    diagnostics.local_faces_per_coarse_cell_sum += static_cast<double>(coarse_cell.faces.size());
    // Only the aggregation types have a target size.
    if ((spec.type == "local_aggregation" or spec.type == "global_aggregation") and
        coarse_cell.fine_cell_ids.size() < static_cast<std::size_t>(spec.size))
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

  log.Log() << no_wrap << "Initialized CMFD coarse mesh with " << diagnostics.global_coarse_cells
            << " global coarse cells from " << diagnostics.global_fine_cells << " fine cells"
            << " (avg fine/coarse=" << aggregation_ratio << ", coarse groups=" << num_coarse_groups_
            << ", global unknowns=" << GlobalUnknownCount() << ")";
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
    if (spec.type == "local_aggregation" or spec.type == "global_aggregation")
      LogMetric("undersized_coarse_cells", diagnostics.global_undersized_coarse_cells);
    LogMetric("average_faces_per_coarse_cell", average_faces_per_coarse_cell);
  }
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
  consecutive_applied_corrections_ = 0;
  warned_persistent_skips_ = false;
  warned_homogenization_fallback_ = false;
  warned_coarse_pi_limit_ = false;
  warned_not_m_matrix_ = false;
  checked_optical_thickness_ = false;
  sweeps_per_update_ = solver_->GetSweepsPerUpdate();
  last_restrict_old_time_ = 0.0;
  transport_start_time_ = 0.0;
  old_fission_production_ = 0.0;
}

void
CMFDAcceleration::ResetConvergenceHistory()
{
  consecutive_skipped_corrections_ = 0;
  consecutive_applied_corrections_ = 0;
  last_update_allows_convergence_ = false;
}

void
CMFDAcceleration::PrePowerIteration()
{
  // The owning solver starts each Execute() with the caller's WGS settings and restores them
  // when Execute() returns. Each groupset makes at most sweeps_per_update_ within-group iterations
  // in each AGS pass of a transport update.
  if (outer_iteration_ == 0)
  {
    ConfigureTransportSolve(sweeps_per_update_, transport_update_abs_tol);
    log.Log() << no_wrap << "CMFD switching " << groupsets_.size() << " groupset WGS solver(s) to "
              << sweeps_per_update_ << " within-group iteration(s) per groupset in each AGS pass";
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
  // A transport iterate whose fission production is not positive and finite, or whose flux is not
  // finite, is not a valid power iterate, and no correction can be built from it. CMFD returns a
  // k that is not valid, and the power iteration stops (see PowerIterationKEigenSolver). Both
  // tests are global, so every rank returns here.
  const bool nonfinite_transport_flux =
    AnalyzeFluxUpdate(std::as_const(phi_new_local_).Data(), solver_->GetEigenvalue())
      .has_nonfinite_flux;
  if (nonfinite_transport_flux or not(F_transport_new > 0.0) or not std::isfinite(F_transport_new))
  {
    log.Log0Error() << no_wrap << "CMFD cannot correct the transport update of power iteration "
                    << outer_iteration_ + 1 << ": "
                    << (nonfinite_transport_flux
                          ? std::string("its flux has non-finite values")
                          : "its fission production is " + std::to_string(F_transport_new));
    last_correction_skipped_ = true;
    ++num_skipped_corrections_;
    ++outer_iteration_;
    return std::numeric_limits<double>::quiet_NaN();
  }
  // A skipped correction keeps the unaccelerated power update, whose k compares the production of
  // the transport iterate with that before the sweep.
  const double raw_transport_k_eff =
    F_transport_new / old_fission_production_ * solver_->GetEigenvalue();
  // A correction is normalized to the production of the transport iterate, which keeps the k of the
  // previous update.
  const double transport_k_eff = solver_->GetEigenvalue();
  const double fission_time = NowSeconds() - t0;

  t0 = NowSeconds();
  BuildHomogenizedXS(std::as_const(phi_new_local_).Data(), true);
  const double homogenization_time = NowSeconds() - t0;

  t0 = NowSeconds();
  BuildCoarseFluxCache(true);
  const double coarse_flux_cache_time = NowSeconds() - t0;

  t0 = NowSeconds();
  BuildFaceCurrentCache();
  const double face_current_cache_time = NowSeconds() - t0;

  if (not checked_optical_thickness_)
  {
    CheckOpticalThickness();
    checked_optical_thickness_ = true;
  }

  t0 = NowSeconds();
  CoarseOperatorCertificate certificate;
  std::tie(certificate.nonpositive_coarse_fluxes, certificate.undefined_closures) =
    AssembleOperator(true);
  CertifyCoarseOperator(certificate);
  {
    std::size_t local_negative_production = 0;
    std::vector<double> production;
    for (const auto& coarse_cell : coarse_mesh_.LocalCells())
      if (ComputeCoarseProduction(homogenized_xs_.at(coarse_cell.local_id), production))
        local_negative_production += static_cast<std::size_t>(
          std::count_if(production.begin(),
                        production.end(),
                        [](double v) { return not std::isfinite(v) or v < 0.0; }));
    opensn::mpi_comm.all_reduce(local_negative_production,
                                certificate.negative_production_entries,
                                mpi::op::sum<std::size_t>());
  }
  const bool operator_certified = certificate.IsCertified();
  const double assemble_time = NowSeconds() - t0;
  if (verbose_ and (outer_iteration_ < 5 or outer_iteration_ % 25 == 0 or not operator_certified))
    log.Log() << no_wrap << "CMFD coarse operator: nonpositive_coarse_fluxes = "
              << certificate.nonpositive_coarse_fluxes
              << ", undefined_closures = " << certificate.undefined_closures
              << ", nonpositive_diagonals = " << certificate.nonpositive_diagonals
              << ", positive_off_diagonals = " << certificate.positive_off_diagonals
              << ", witness_failures = " << certificate.witness_failures
              << ", witness_solve_accepted = " << certificate.witness_solve_accepted
              << ", negative_production_entries = " << certificate.negative_production_entries
              << ", rows = " << GlobalUnknownCount();

  t0 = NowSeconds();
  BalanceResidual transport_balance_residual;
  BalanceResidual transport_current_balance_residual;
  if (verbose_)
  {
    transport_balance_residual =
      ComputeBalanceResidual(transport_k_eff, coarse_phi_new_, coarse_phi_old_);
    transport_current_balance_residual =
      ComputeTransportCurrentBalanceResidual(transport_k_eff, coarse_phi_new_, coarse_phi_old_);
    last_balance_residual_known_ = true;
    last_transport_current_balance_relative_l2_ = transport_current_balance_residual.relative_l2;
    if (outer_iteration_ < 5 or outer_iteration_ % 25 == 0)
    {
      log.Log() << no_wrap << "CMFD operator balance residual: max_abs = "
                << transport_balance_residual.max_abs
                << ", relative_l2 = " << transport_balance_residual.relative_l2;
      log.Log() << no_wrap << "CMFD transport-current balance residual: max_abs = "
                << transport_current_balance_residual.max_abs
                << ", relative_l2 = " << transport_current_balance_residual.relative_l2;
    }
  }
  const double residual_time = NowSeconds() - t0;

  // The flux of an inactive group is zero in the coarse solution, so the eigensolve starts there.
  auto coarse_phi_m = coarse_phi_new_;
  for (std::size_t i = 0; i < coarse_phi_m.size(); ++i)
    if (not active_groups_[i % num_coarse_groups_])
      coarse_phi_m[i] = 0.0;
  auto coarse_phi = coarse_phi_new_;
  double k_eff = transport_k_eff;
  double coarse_production_old = ComputeCoarseFissionProduction(coarse_phi_m);
  // The amplitude of the correction is relative to the production of the complete transport
  // iterate, including the inactive groups, because the k of the corrected flux is.
  const double initial_coarse_production = ComputeCoarseFissionProduction(coarse_phi_new_);
  // The production of the restricted iterate before the sweep, under the coarse data of this
  // update, normalizes the change that sets the tolerances below.
  const double coarse_production_before_sweep = ComputeCoarseFissionProduction(coarse_phi_old_);
  // The coarse eigensolve breaks down when the coarse production or k of an iterate is not a
  // positive finite number, and it is not attempted with an operator that is not certified. It is
  // also not attempted when the production of the iterate before the sweep is not a positive
  // finite number: the change of the normalized coarse flux, and so the tolerances, are then
  // undefined. The correction is then skipped. The productions and the certificate are global, so
  // every rank takes the same branch.
  bool coarse_eigensolve_failed =
    not operator_certified or not std::isfinite(coarse_production_old) or
    coarse_production_old <= 0.0 or not std::isfinite(coarse_production_before_sweep) or
    coarse_production_before_sweep <= 0.0;
  // Tolerances of this coarse eigensolve: the forcing term times the change the transport sweep
  // made to the production-normalized coarse flux. A fixed tolerance alone would add an error of
  // its size to every correction, so the outer iteration would stall once its own error reached
  // that level.
  const double transport_coarse_change = NormalizedFluxChange(
    coarse_phi_old_, coarse_production_before_sweep, coarse_phi_new_, initial_coarse_production);
  const double coarse_phi_tolerance = coarse_pi_relative_tol * transport_coarse_change;
  const double coarse_k_tolerance = coarse_pi_relative_tol * transport_coarse_change;
  int coarse_pi_iterations = 0;
  bool coarse_pi_converged = false;
  ConvergenceRateEstimator rate_estimator;
  int coarse_ksp_iterations = 0;
  bool coarse_linear_solves_converged = true;
  t0 = NowSeconds();
  // The coarse eigenproblem is A phi = F phi / k on the active groups. The flux of an inactive
  // group is zero in every coarse iterate. With A a nonsingular M-matrix, A^-1 >= 0, and
  // with F >= 0 the operator B = A^-1 F is nonnegative. By the Perron-Frobenius theorem its
  // spectral radius is the fundamental eigenvalue k_0, with a nonnegative eigenvector, and by the
  // Collatz-Wielandt bounds every positive x gives min_i (B x)_i / x_i <= k_0 <= max_i (B x)_i /
  // x_i (Varga, Matrix Iterative Analysis, 2nd ed., Springer 2000, ch. 2).
  //
  // Wielandt-shifted power iteration: each iterate solves (A - F / k_s) x = (1/k - 1/k_s) F phi.
  // It converges to the mode whose 1/k is nearest 1/k_s, at the ratio
  // (1/k_0 - 1/k_s) / (1/k_1 - 1/k_s) instead of the dominance ratio k_1 / k_0. For k_s > k_0 the
  // spectral radius of B / k_s is below one, so (A - F / k_s)^-1 = (I - B / k_s)^-1 A^-1 is the
  // convergent Neumann series sum_n (B / k_s)^n A^-1 of nonnegative terms. Every iterate then
  // stays nonnegative, and the iteration converges to the fundamental mode. The first iteration
  // is unshifted, B applied to the restricted transport flux of the active groups, which the
  // certificate makes positive. Its Collatz-Wielandt upper bound, raised by the round-off allowance
  // kRoundoffRelativeChange, is the shift of all further iterations. The bound can equal k_0 to
  // round-off: for a start that is already an eigenvector, for fission in a single coarse value,
  // and for a reducible B (A = I, F = diag(2, 1), x = (1, 1)). A shift at such a bound would make
  // the operator singular, exactly or to round-off. The allowance keeps the shift above k_0 there.
  // An inexact solve can still put the computed bound below k_0 by more than the allowance. The
  // shifted iteration then still converges to the eigenvalue nearest the shift, which is k_0 unless
  // the gap to k_1 is as small as the error of that solve, but its iterates need not stay
  // nonnegative. An iterate whose production is not positive fails the eigensolve, and a coarse
  // value that is not positive skips the correction (nonpositive_coarse_ratio), so such a shift
  // never gives a correction with a negative ratio. The closer the transport iterate is to the
  // fundamental mode, the closer the bound is to k_0 and the faster the shifted iteration
  // converges. A shifted operator near singularity does not spoil the iterates: inverse iteration
  // with a backward stable solver gives an accurate eigenvector direction however close the shift
  // is (Peters and Wilkinson, Inverse iteration, ill-conditioned equations and Newton's method,
  // SIAM Review 21, 1979; Ipsen, Computing an eigenvector with inverse iteration, SIAM Review 39,
  // 1997).
  //
  // The iteration carries the gap 1/k - 1/k_s, whose update is a ratio of productions. The
  // difference of the two rounded values can be zero once k agrees with k_s to round-off, and the
  // next source would then divide by zero.
  double k_shift = std::numeric_limits<double>::infinity();
  double inverse_k_gap = 1.0 / k_eff;
  int shifted_iterations = 0;
  if (not coarse_eigensolve_failed)
    SetShiftedOperator(k_shift);
  for (int m = 0; m < coarse_pi_max_its and not coarse_eigensolve_failed; ++m)
  {
    const double k_source = 1.0 / inverse_k_gap;
    coarse_phi = SolveCoarseSystem(k_source, coarse_phi_m);
    coarse_ksp_iterations += last_ksp_iterations_;
    coarse_pi_iterations = m + 1;
    // The correction is skipped once a coarse linear solve fails, so further coarse power
    // iterations would be wasted. The acceptance test is the same on every rank.
    coarse_linear_solves_converged = last_ksp_converged_;
    if (not last_ksp_converged_)
      break;
    // A nonnegative iteration operator keeps the production positive. A production that is not
    // positive means the solve was not accurate enough to keep that property.
    const double coarse_production_new = ComputeCoarseFissionProduction(coarse_phi);
    if (not std::isfinite(coarse_production_new) or coarse_production_new <= 0.0)
    {
      coarse_eigensolve_failed = true;
      break;
    }
    inverse_k_gap *= coarse_production_old / coarse_production_new;
    const double k_eff_new = 1.0 / (1.0 / k_shift + inverse_k_gap);
    if (not std::isfinite(k_eff_new) or k_eff_new <= 0.0)
    {
      coarse_eigensolve_failed = true;
      break;
    }
    const double k_change = std::fabs(k_eff_new / k_eff - 1.0);
    // The eigenvalue settles much faster than the flux shape, and at a high dominance ratio rho
    // one power iteration changes the shape by only about (1 - rho) times its error. Stopping on
    // either change alone ends the coarse solve while the fundamental-mode shape is still
    // unconverged, so the change is compared with the tolerance scaled by (1 - rho), with rho
    // estimated from successive changes; the first change has no rate estimate yet.
    rate_estimator.Update(
      NormalizedFluxChange(coarse_phi_m, coarse_production_old, coarse_phi, coarse_production_new));

    if (std::isinf(k_shift))
    {
      // Collatz-Wielandt upper bound of the start: (B x)_i / x_i = k_source coarse_phi_i / x_i.
      // The start is positive on the active groups by the certificate.
      // A ratio that is not finite, from a zero value of a later unshifted iterate, gives no
      // bound, and the iteration stays unshifted.
      double local_bound = 0.0;
      int local_bounded = 1;
      for (std::size_t i = 0; i < coarse_phi.size(); ++i)
      {
        if (not active_groups_[i % num_coarse_groups_])
          continue;
        const double ratio = k_source * coarse_phi[i] / coarse_phi_m[i];
        if (not std::isfinite(ratio))
          local_bounded = 0;
        local_bound = std::max(local_bound, ratio);
      }
      int bounded = 0;
      double upper_bound = 0.0;
      opensn::mpi_comm.all_reduce(local_bounded, bounded, mpi::op::min<int>());
      opensn::mpi_comm.all_reduce(local_bound, upper_bound, mpi::op::max<double>());
      if (bounded != 0)
      {
        k_shift = upper_bound * (1.0 + ConvergenceRateEstimator::kRoundoffRelativeChange);
        inverse_k_gap = 1.0 / k_eff_new - 1.0 / k_shift;
        SetShiftedOperator(k_shift);
        // The shifted iteration converges at another rate.
        rate_estimator = ConvergenceRateEstimator();
      }
    }
    else
      ++shifted_iterations;

    k_eff = k_eff_new;
    coarse_phi_m = coarse_phi;
    coarse_production_old = coarse_production_new;

    // Both changes are compared with their tolerance scaled by (1 - rho). The tolerances vanish
    // with the transport change, so a change at round-off level passes. The shifted iteration
    // needs two iterates for a change of its own.
    if ((std::isinf(k_shift) ? m > 0 : shifted_iterations > 1) and
        rate_estimator.Passes(k_change, coarse_k_tolerance) and
        rate_estimator.Converged(coarse_phi_tolerance))
    {
      coarse_pi_converged = true;
      break;
    }
  }
  // The correction and the k handed to the next sweep depend on the amplitude of the coarse
  // solution. The unshifted power iteration ends with production P_0 k / k_0, so that the
  // corrected flux reproduces the coarse k. The shifted iteration scales differently on the way,
  // so restore that amplitude.
  if (coarse_linear_solves_converged and not coarse_eigensolve_failed)
  {
    const double target = initial_coarse_production * k_eff / transport_k_eff;
    const double scale = target / coarse_production_old;
    for (auto& value : coarse_phi)
      value *= scale;
  }
  // A coarse eigensolve that has not converged gives no valid correction.
  if (not coarse_pi_converged and coarse_linear_solves_converged and not coarse_eigensolve_failed)
  {
    coarse_eigensolve_failed = true;
    if (not warned_coarse_pi_limit_)
    {
      warned_coarse_pi_limit_ = true;
      log.Log0Warning() << no_wrap << "CMFD coarse power iteration stopped after "
                        << coarse_pi_max_its << " iterations before meeting its tolerances (flux "
                        << coarse_phi_tolerance << ", k " << coarse_k_tolerance << ") at update "
                        << outer_iteration_
                        << ", so its correction is skipped. This warning is not repeated.";
    }
  }
  const double coarse_pi_time = NowSeconds() - t0;
  const double coarse_k_eff = k_eff;

  t0 = NowSeconds();
  FluxUpdateDiagnostics correction_diagnostics;
  bool skipped_correction = false;
  std::string correction_skip_reason;
  // A failed witness whose own linear solve was not accepted is reported as a failed coarse linear
  // solve. The reason names the solve, not the cause: the operator may or may not be an M-matrix.
  if (certificate.IsUndecided())
    coarse_linear_solves_converged = false;
  if (not operator_certified and not certificate.IsUndecided())
  {
    skipped_correction = true;
    correction_skip_reason = "coarse_operator_not_certified";
    correction_diagnostics =
      AnalyzeFluxUpdate(std::as_const(phi_new_local_).Data(), transport_k_eff);
    if (not warned_not_m_matrix_)
    {
      warned_not_m_matrix_ = true;
      log.Log0Warning()
        << no_wrap << "CMFD correction skipped at update " << outer_iteration_
        << " because the coarse eigenproblem is not certified to have a positive fundamental "
           "mode: "
        << certificate.nonpositive_coarse_fluxes
        << " coarse values have a restricted transport flux that is not positive, "
        << certificate.undefined_closures << " face closures are not finite, "
        << certificate.nonpositive_diagonals << " diagonal and "
        << certificate.positive_off_diagonals
        << " off-diagonal operator entries have the wrong sign for an M-matrix, "
        << certificate.witness_failures
        << " entries of the computed y = A^-1 1 or A y are not positive, so that the operator A "
           "is not shown to be a nonsingular M-matrix, and "
        << certificate.negative_production_entries
        << " production entries are negative or not finite. A discontinuous transport "
           "discretization gives "
           "negative fluxes and partial currents in optically thick transport cells. The "
           "unaccelerated transport update is used instead. This warning is not repeated.";
    }
  }
  else if (not coarse_linear_solves_converged)
  {
    skipped_correction = true;
    correction_skip_reason = "coarse_linear_solve_not_converged";
    correction_diagnostics =
      AnalyzeFluxUpdate(std::as_const(phi_new_local_).Data(), transport_k_eff);
    if (verbose_ or outer_iteration_ < 5 or outer_iteration_ % 25 == 0)
      log.Log0Warning() << no_wrap
                        << "CMFD correction skipped because a coarse linear solve did not "
                           "converge";
  }
  else if (coarse_eigensolve_failed)
  {
    skipped_correction = true;
    correction_skip_reason = "coarse_eigensolve_failed";
    correction_diagnostics =
      AnalyzeFluxUpdate(std::as_const(phi_new_local_).Data(), transport_k_eff);
    if (verbose_ or outer_iteration_ < 5 or outer_iteration_ % 25 == 0)
      log.Log0Warning() << no_wrap
                        << "CMFD correction skipped because the coarse eigensolve broke down "
                           "with a coarse production or k that is not positive and finite, or "
                           "did not converge";
  }
  else
    k_eff = ApplyFluxCorrection(std::as_const(phi_new_local_).Data(),
                                coarse_phi,
                                F_transport_new,
                                transport_k_eff,
                                correction_diagnostics,
                                skipped_correction,
                                correction_skip_reason);
  if (skipped_correction)
    k_eff = raw_transport_k_eff;
  last_correction_skipped_ = skipped_correction;
  ++(skipped_correction ? num_skipped_corrections_ : num_applied_corrections_);
  consecutive_skipped_corrections_ = skipped_correction ? consecutive_skipped_corrections_ + 1 : 0;
  consecutive_applied_corrections_ = skipped_correction ? 0 : consecutive_applied_corrections_ + 1;
  if (consecutive_skipped_corrections_ >= persistent_skip_warning_count and
      not warned_persistent_skips_)
  {
    warned_persistent_skips_ = true;
    std::ostringstream warning;
    warning << "CMFD skipped the last " << consecutive_skipped_corrections_
            << " corrections (last reason: " << correction_skip_reason
            << "). Power iteration is proceeding without CMFD acceleration.";
    if (correction_skip_reason == "coarse_linear_solve_not_converged")
      warning << " Configure a stronger coarse linear solver with petsc_options, or reduce the "
                 "coarse system with a coarser coarse_mesh or fewer coarse_groups.";
    else if (correction_skip_reason == "coarse_operator_not_certified")
      warning << " Refine the transport mesh where its cells are optically thick, so that its "
                 "fluxes and partial currents are positive, or use larger coarse cells there.";
    else
      warning << " Use smaller coarse cells.";
    log.Log0Warning() << no_wrap << warning.str();
  }
  last_correction_skip_reason_ = skipped_correction ? correction_skip_reason : std::string();
  const double accelerated_k_change = std::fabs(k_eff - solver_->GetEigenvalue()) / k_eff;
  // A corrected update and a skipped one are steps of different fixed-point maps, the accelerated
  // and the unaccelerated power iteration. The owning solver's convergence tests estimate the
  // error from the changes of the last three updates (two ratios of successive changes, see
  // ConvergenceRateEstimator), which measure one map only if those updates were all corrected or
  // all skipped. Convergence is allowed only then, so an iteration whose every correction is
  // skipped converges as the unaccelerated power iteration does.
  last_update_allows_convergence_ =
    std::max(consecutive_skipped_corrections_, consecutive_applied_corrections_) >=
    updates_per_convergence_test;
  for (const auto& groupset : groupsets_)
    LBSVecOps::GSScopedCopyPrimarySTLvectors(
      do_problem_, groupset, phi_new_local_.ConstBlocks(), phi_old_local_.Blocks());
  const double update_time = NowSeconds() - t0;
  const double post_time = NowSeconds() - post_start_time;

  if (do_problem_.GetOptions().verbose_outer_iterations)
  {
    std::ostringstream iter_info;
    iter_info << "CMFD iteration = " << outer_iteration_;
    AppendNumericField(iter_info, "k_eff", k_eff, Fixed(7));
    iter_info << ", status = " << (skipped_correction ? "skipped" : "applied");
    log.Log() << no_wrap << iter_info.str();
  }

  if (verbose_ and (outer_iteration_ < 5 or outer_iteration_ % 25 == 0))
  {
    const auto LogMetric = [this](const std::string& metric, const auto value)
    { LogCMFDAcceleratorMetric("correction", outer_iteration_, metric, MetricValue(value)); };
    LogMetric("skipped", skipped_correction ? 1 : 0);
    LogMetric("min_scalar_flux", correction_diagnostics.min_scalar_flux);
    LogMetric("nonfinite_flux", correction_diagnostics.has_nonfinite_flux ? 1 : 0);
    LogMetric("invalid_k", correction_diagnostics.has_invalid_k ? 1 : 0);
    LogMetric("transport_k_eff", transport_k_eff);
    LogMetric("coarse_k_eff", coarse_k_eff);
    LogMetric("applied_k_eff", k_eff);
    LogMetric("coarse_phi_change", NormalizedFluxChange(coarse_phi, 1.0, coarse_phi_new_, 1.0));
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
    LogMetric("accelerated_k_change", accelerated_k_change);
  }

  ++outer_iteration_;
  return k_eff;
}

std::string
CMFDAcceleration::GetPowerIterationConvergenceInfo() const
{
  std::ostringstream out;
  if (last_balance_residual_known_)
    out << "CMFD transport-current balance residual = " << std::scientific << std::setprecision(6)
        << last_transport_current_balance_relative_l2_ << std::defaultfloat;
  if (last_correction_skipped_)
  {
    if (last_balance_residual_known_)
      out << ", ";
    out << "CMFD correction = skipped";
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

  ThrowIfAnyRankCounted(
    {{local_invalid_volumes, "fine cells have a non-positive or non-finite volume"},
     {local_unassigned_cells, "local fine cells belong to no coarse cell"}});

  // The static patterns also bound the reverse exchanges. Restriction sends one record per
  // fine cell, including the volume. Homogenization combines records by coarse cell and block.
  CMFDCheckExchangeSize(
    homogenization_send_counts_, std::max<std::size_t>(num_groups, 2), "homogenization");
  std::map<int, std::size_t> restriction_counts;
  for (const auto& membership : coarse_mesh_.LocalFineCellMemberships())
    ++restriction_counts[membership.coarse_cell_partition_id];
  CMFDCheckExchangeSize(
    restriction_counts, static_cast<std::size_t>(num_coarse_groups_) + 1, "restriction");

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
  assembled_group_counts_.clear();
  for (const auto& [block_id, xs] : assembled_xs_map_)
    assembled_group_counts_.emplace(block_id, xs->GetNumGroups());
  assembled_adjoint_ = do_problem_.GetOptions().adjoint;
  assembled_delayed_production_ = UseDelayedNeutronProduction(do_problem_);
  const bool adjoint = assembled_adjoint_;
  const auto& xs_map = assembled_xs_map_;
  const double void_sigma_tr = do_problem_.GetOptions().dsa_void_sigma_tr;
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

  // The diffusion coefficients of the acceleration methods, which are V / S in void groups. They
  // follow the current cross sections, so they are evaluated for every assembly.
  std::map<const MultiGroupXS*, std::vector<double>> dsa_diffusion_coeff;
  for (const auto& [block_id, xs] : xs_map)
    if (not dsa_diffusion_coeff.contains(xs.get()))
      dsa_diffusion_coeff.emplace(xs.get(), do_problem_.GetDSADiffusionCoefficient(*xs));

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
        // Corrections set the flux of an inactive group to zero, which makes any weights exact.
        local_fallback_groups += use_flux and active_groups_[cg] ? 1 : 0;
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
        // A material without transfer matrices does not scatter.
        const auto& transfer_matrices = xs.GetTransferMatrices(adjoint);
        for (auto g = g_begin; g < g_end; ++g)
        {
          removal += sigma_t[g] * material.weights[g];
          if (transfer_matrices.empty())
            continue;
          for (const auto& [_, gp, sigma_s] : transfer_matrices.front().Row(g))
            if (gp >= g_begin and gp < g_end)
              removal -= sigma_s * material.weights[gp];
        }
      }
      coarse_xs.removal[cg] = removal;

      // The diffusion coefficient only sets the coupling that the current correction completes,
      // so it uses weight magnitudes, which keep it positive. Each fine group's transport cross
      // section is homogenized in space before it is inverted. Below the void threshold
      // (dsa_void_sigma_tr), the group uses the weighted diffusion coefficients of the acceleration
      // methods instead, which are V / S in void materials
      // (DiscreteOrdinatesProblem::GetDSADiffusionCoefficient).
      double diffusion_numerator = 0.0;
      double diffusion_denominator = 0.0;
      for (auto g = g_begin; g < g_end; ++g)
      {
        double group_weight = 0.0;
        double transport_rate = 0.0;
        double dsa_diffusion_rate = 0.0;
        for (const auto& material : coarse_xs.materials)
        {
          const auto& xs = *xs_map.at(material.block_id);
          const double weight = std::fabs(material.weights[g]);
          group_weight += weight;
          transport_rate += xs.GetSigmaTransport(adjoint)[g] * weight;
          dsa_diffusion_rate += dsa_diffusion_coeff.at(&xs)[g] * weight;
        }
        if (group_weight == 0.0)
          continue;
        const double sigma_tr = transport_rate / group_weight;
        const double diffusion =
          sigma_tr < void_sigma_tr
            ? dsa_diffusion_rate / group_weight
            : 1.0 / (3.0 * std::max(sigma_tr, MultiGroupXS::TRANSPORT_XS_TOLERANCE));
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
  OpenSnLogicalErrorIf(xs.GetNumGroups() != assembled_group_counts_.at(block_id),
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
    // A material without transfer matrices does not scatter.
    const auto& transfer_matrices = xs_map.at(material.block_id)->GetTransferMatrices(adjoint);
    if (transfer_matrices.empty())
      continue;
    const auto& scattering = transfer_matrices.front();
    for (unsigned int g = 0; g < num_groups_; ++g)
    {
      const auto row = static_cast<std::size_t>(g / group_aggregation_size_) * n;
      for (const auto& [_, gp, sigma_s] : scattering.Row(g))
        if (gp < num_groups_)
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
CMFDAcceleration::DetermineActiveGroups()
{
  // Streaming does not change energy, so a group has a source only through the energy couplings.
  // Take the union of all couplings on the mesh, ignoring spatial separation. This may keep extra
  // groups active, but a small, negative or cancelling iterate can never remove a source path. Use
  // the same orientation as the transport solve.
  const auto n = static_cast<std::size_t>(num_coarse_groups_);
  OpenSnInvalidArgumentIf(n > static_cast<std::size_t>(std::numeric_limits<int>::max()) / (2 * n),
                          "CMFD energy graph exceeds the MPI count limit.");
  // Entry (from, to) of the scattering couplings, followed by those of the production couplings.
  std::vector<int> edges(2 * n * n, 0);
  const std::size_t production_begin = n * n;
  std::set<const MultiGroupXS*> materials;
  for (const auto& cell : homogenized_xs_)
    for (const auto& material : cell.materials)
      materials.insert(assembled_xs_map_.at(material.block_id).get());

  const bool adjoint = assembled_adjoint_;
  for (const auto* xs : materials)
  {
    const auto& transfer = xs->GetTransferMatrices(adjoint);
    for (std::size_t ell = 0; ell < transfer.size() and ell <= do_problem_.GetScatteringOrder();
         ++ell)
      for (unsigned int g = 0; g < num_groups_; ++g)
        for (const auto& [_, gp, value] : transfer[ell].Row(g))
          if (gp < num_groups_ and value != 0.0)
            edges[(gp / group_aggregation_size_) * n + g / group_aggregation_size_] = 1;

    if (not xs->IsFissionable())
      continue;
    const auto& production = xs->GetProductionMatrix(adjoint);
    for (unsigned int g = 0; g < num_groups_; ++g)
      for (unsigned int gp = 0; gp < num_groups_; ++gp)
        if (production[g][gp] != 0.0 or
            (assembled_delayed_production_ and
             (adjoint ? ComputeDelayedFissionProduction(*xs, gp, g)
                      : ComputeDelayedFissionProduction(*xs, g, gp)) != 0.0))
          edges[production_begin + (gp / group_aggregation_size_) * n +
                g / group_aggregation_size_] = 1;
  }
  opensn::mpi_comm.all_reduce(edges, mpi::op::max<int>());

  // Start with every group active. Each pass keeps the groups that production by the active groups
  // reaches, directly or through scattering. The set can only shrink, so at most n passes change
  // it. The flux of a removed group is zero in every eigenvector with a nonzero k.
  active_groups_.assign(n, true);
  for (bool changed = true; changed;)
  {
    std::vector<bool> reached(n, false);
    std::vector<std::size_t> pending;
    const auto Reach = [&](const std::size_t from, const std::size_t begin)
    {
      for (std::size_t to = 0; to < n; ++to)
        if (edges[begin + from * n + to] != 0 and not reached[to])
        {
          reached[to] = true;
          pending.push_back(to);
        }
    };
    for (std::size_t from = 0; from < n; ++from)
      if (active_groups_[from])
        Reach(from, production_begin);
    while (not pending.empty())
    {
      const auto from = pending.back();
      pending.pop_back();
      Reach(from, 0);
    }
    changed = reached != active_groups_;
    active_groups_ = std::move(reached);
  }
  OpenSnLogicalErrorIf(std::find(active_groups_.begin(), active_groups_.end(), true) ==
                         active_groups_.end(),
                       GetName() + ": fission neutrons cannot cause further fission through any "
                                   "chain of energy groups, so the problem has no k-eigenvalue.");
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
  if (A_shift_)
    OpenSnPETScCall(MatDestroy(&A_shift_));

  const auto local_unknowns = static_cast<PetscInt>(LocalUnknownCount());
  const auto global_unknowns = static_cast<PetscInt>(GlobalUnknownCount());

  OpenSnPETScCall(MatCreate(opensn::mpi_comm, &A_));
  // MATAIJ is sequential on one rank, where PETSc's own LU factors it. That LU does not take an
  // MPI matrix, even on one rank.
  OpenSnPETScCall(MatSetType(A_, MATAIJ));
  OpenSnPETScCall(
    MatSetSizes(A_, local_unknowns, local_unknowns, global_unknowns, global_unknowns));
  OpenSnPETScCall(MatSeqAIJSetPreallocation(A_, 16, nullptr));
  OpenSnPETScCall(MatMPIAIJSetPreallocation(A_, 16, nullptr, 16, nullptr));
  OpenSnPETScCall(MatSetOption(A_, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
  OpenSnPETScCall(MatSetOption(A_, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE));
  OpenSnPETScCall(MatSetUp(A_));

  OpenSnPETScCall(VecCreate(opensn::mpi_comm, &rhs_));
  OpenSnPETScCall(VecSetType(rhs_, VECMPI));
  OpenSnPETScCall(VecSetSizes(rhs_, local_unknowns, global_unknowns));

  // The options prefix is the accelerator name followed by `_`. Accelerations of other problems can
  // have the same name, so the coarse solver keeps its options apart and puts them in the global
  // database only while it uses them.
  const std::string options_prefix = GetName() + "_";
  petsc_options_db_ = std::make_unique<PETScOptionsDatabase>(options_prefix);
  OpenSnPETScCall(KSPCreate(opensn::mpi_comm, &ksp_));
  OpenSnPETScCall(KSPSetOperators(ksp_, A_, A_));
  OpenSnPETScCall(KSPSetOptionsPrefix(ksp_, options_prefix.c_str()));
  ConfigureCoarseLinearSolver();
  OpenSnPETScCall(KSPSetTolerances(
    ksp_, coarse_linear_rel_tol, coarse_linear_abs_tol, PETSC_DEFAULT, coarse_linear_max_its));
  // The options are in the global database only while a scope of petsc_options_db_ exists, around
  // the calls of the coarse solver that read them: KSPSetFromOptions, KSPSetUp and KSPSolve.
  coarse_solver_from_options_ = not petsc_options_.empty();
  if (coarse_solver_from_options_)
    petsc_options_db_->Insert(petsc_options_);
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_db_);
  OpenSnPETScCall(KSPSetFromOptions(ksp_));
  // petsc_options can change the tolerances, and the true-residual acceptance uses those in effect.
  PetscReal rel_tol = 0.0;
  PetscReal abs_tol = 0.0;
  OpenSnPETScCall(KSPGetTolerances(ksp_, &rel_tol, &abs_tol, nullptr, nullptr));
  linear_rel_tol_ = static_cast<double>(rel_tol);
  linear_abs_tol_ = static_cast<double>(abs_tol);
}

void
CMFDAcceleration::ConfigureCoarseLinearSolver()
{
  // Estimated memory of an LU factorization with nested-dissection ordering. A mesh-like graph of
  // n coarse cells fills in to about n entries in 1D, 4 n log2(n) in 2D and 6 n^(4/3) in 3D, each
  // a dense G x G block, at about 12 bytes per stored entry for L and U.
  const auto num_cells = static_cast<double>(coarse_mesh_.NumGlobalCells());
  const auto groups = static_cast<double>(num_coarse_groups_);
  const auto dimension = do_problem_.GetGrid()->GetDimension();
  const double cell_fill = dimension <= 1   ? 3.0 * num_cells
                           : dimension == 2 ? 4.0 * num_cells * std::log2(std::max(num_cells, 2.0))
                                            : 6.0 * std::pow(num_cells, 4.0 / 3.0);
  const double lu_bytes = 2.0 * 12.0 * groups * groups * cell_fill;
  const double budget = coarse_direct_bytes_per_rank * static_cast<double>(opensn::mpi_comm.size());
  bool direct = lu_bytes <= budget;

  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(ksp_, &pc));
  std::string solver_name;
  if (direct)
  {
    OpenSnPETScCall(KSPSetType(ksp_, KSPPREONLY));
    OpenSnPETScCall(PCSetType(pc, PCLU));
#ifdef PETSC_HAVE_SUPERLU_DIST
    OpenSnPETScCall(PCFactorSetMatSolverType(pc, MATSOLVERSUPERLU_DIST));
    solver_name = "LU (SuperLU_DIST)";
#elif defined(PETSC_HAVE_MUMPS)
    OpenSnPETScCall(PCFactorSetMatSolverType(pc, MATSOLVERMUMPS));
    solver_name = "LU (MUMPS)";
#else
    // PETSc's own LU is sequential.
    direct = opensn::mpi_comm.size() == 1;
    solver_name = "LU (PETSc)";
#endif
  }
  if (not direct)
  {
    // Algebraic multigrid can report convergence on coarse operators that are not M-matrices,
    // which signed transport iterates produce. Additive Schwarz with ILU subdomain solves needs no
    // M-matrix, and the true-residual test in SolveCoarseSystem rejects a failed solve.
    OpenSnPETScCall(KSPSetType(ksp_, KSPFGMRES));
    OpenSnPETScCall(KSPGMRESSetRestart(ksp_, 100));
    OpenSnPETScCall(PCSetType(pc, PCASM));
    OpenSnPETScCall(PCASMSetOverlap(pc, 1));
    solver_name = "FGMRES with additive Schwarz and ILU(0)";
  }
  using_direct_coarse_solver_ = direct;
  log.Log() << no_wrap << "CMFD coarse linear solver: " << solver_name << " (estimated LU memory "
            << lu_bytes / (1024.0 * 1024.0 * 1024.0) << " GiB, budget "
            << coarse_direct_bytes_per_rank / (1024.0 * 1024.0 * 1024.0) << " GiB per rank, "
            << budget / (1024.0 * 1024.0 * 1024.0) << " GiB in total)"
            << (petsc_options_.empty() ? "." : ", then petsc_options.");
}

void
CMFDAcceleration::ConfigureTransportSolve(const unsigned int max_iterations,
                                          const double residual_tolerance)
{
  for (std::size_t gsid = 0; gsid < do_problem_.GetNumGroupsets(); ++gsid)
    do_problem_.SetWGSSolveSettings(gsid, max_iterations, residual_tolerance);
}

void
CMFDAcceleration::BuildCoarseFluxCache(const bool has_coarse_phi)
{
  coarse_phi_cache_.clear();
  diffusion_coefficient_cache_.clear();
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

  // Check this mesh-dependent pattern once, before the first exchange.
  if (not has_coarse_phi)
  {
    std::map<int, std::size_t> counts;
    for (const auto& [pid, requests] : pid_request_sets)
      counts[pid] = requests.size();
    CMFDCheckExchangeSize(counts, 2, "coarse flux");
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
  do_problem_.PublishOutflowForHost();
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

  // Check this mesh-dependent pattern once, before the first exchange.
  if (outer_iteration_ == 0)
  {
    std::map<int, std::size_t> counts;
    for (const auto& [pid, requests] : pid_request_sets)
      counts[pid] = requests.size();
    CMFDCheckExchangeSize(counts, 4, "face current");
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

std::pair<std::size_t, std::size_t>
CMFDAcceleration::AssembleOperator(const bool from_transport_iterate)
{
  OpenSnPETScCall(MatZeroEntries(A_));

  // The partial-current closure divides the transport partial currents by the restricted coarse
  // fluxes on both sides of a face. The division needs them to be nonzero, and the certificate of
  // the coarse problem needs them to be positive, so the closure is applied only where both are
  // positive. Elsewhere the face keeps the diffusion coupling, which does not reproduce the
  // transport currents, and the caller does not use the operator for a correction.
  std::size_t local_nonpositive_fluxes = 0;
  std::size_t local_undefined_closures = 0;

  std::vector<double> scattering;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    const auto& xs = homogenized_xs_.at(coarse_cell.local_id);
    ComputeCoarseScattering(xs, scattering);

    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
    {
      const auto row = MapDOF(coarse_cell.global_id, cg);
      const auto local_index = coarse_cell.local_id * num_coarse_groups_ + cg;
      // Keep the PETSc layout, but solve only the active principal block. An inactive group has an
      // identity row and a zero right-hand side, and its column is omitted from the active rows, so
      // its coarse flux is exactly zero.
      if (not active_groups_[cg])
      {
        OpenSnPETScCall(MatSetValue(A_, row, row, 1.0, ADD_VALUES));
        continue;
      }
      if (from_transport_iterate and not(coarse_phi_new_[local_index] > 0.0))
        ++local_nonpositive_fluxes;
      double diag = xs.removal[cg] * coarse_cell.volume;

      for (std::size_t f = 0; f < coarse_cell.faces.size(); ++f)
      {
        const auto& face = coarse_cell.faces[f];
        if (face.has_neighbor)
        {
          // Diffusion coupling (D-tilde). Before a transport iterate exists the face is closed by
          // this coupling alone.
          const double coeff = InterfaceDiffusionCoefficient(
            HalfTransmissibility(xs.diffusion[cg], coarse_cell.centroid, face.centroid, face.area),
            HalfTransmissibility(diffusion_coefficient_cache_.at({face.neighbor_id, cg}),
                                 face.neighbor_centroid,
                                 face.centroid,
                                 face.area));
          double face_diag = coeff;
          double face_offdiag = -coeff;
          if (from_transport_iterate)
          {
            const auto phi_owner = coarse_phi_new_[local_index];
            const auto phi_neighbor = coarse_phi_cache_.at(std::make_tuple(face.neighbor_id, cg));
            // pCMFD closure: each partial current carries half of the diffusion coupling,
            // J+ = D/2 (phi_owner - phi_neighbor) + Dhat+ phi_owner and
            // J- = D/2 (phi_neighbor - phi_owner) + Dhat- phi_neighbor, with Dhat+- chosen so
            // that J+- reproduce the transport partial currents.
            bool closed = false;
            if (phi_owner > 0.0 and phi_neighbor > 0.0)
            {
              const auto [owner_partial_current, neighbor_partial_current] =
                ComputePartialOutwardCurrents(coarse_cell, f, cg);
              const double half_coeff = 0.5 * coeff;
              const double owner_dhat =
                (owner_partial_current - half_coeff * (phi_owner - phi_neighbor)) / phi_owner;
              const double neighbor_dhat =
                (neighbor_partial_current - half_coeff * (phi_neighbor - phi_owner)) / phi_neighbor;
              if (std::isfinite(owner_dhat) and std::isfinite(neighbor_dhat))
              {
                face_diag = coeff + owner_dhat;
                face_offdiag = -coeff - neighbor_dhat;
                closed = true;
              }
            }
            if (not closed)
              ++local_undefined_closures;
          }

          diag += face_diag;
          OpenSnPETScCall(
            MatSetValue(A_, row, MapDOF(face.neighbor_id, cg), face_offdiag, ADD_VALUES));
        }
        else
        {
          const auto bc_it = do_problem_.GetBoundaryDefinitions().find(face.neighbor_id);
          const bool reflective = bc_it != do_problem_.GetBoundaryDefinitions().end() and
                                  bc_it->second.type == LBSBoundaryType::REFLECTING;
          if (not reflective)
          {
            // Marshak coupling until a transport iterate exists. Afterwards the coefficient
            // reproduces the transport outgoing current.
            double boundary_coeff = 0.5 * face.area;
            if (from_transport_iterate)
            {
              const auto phi_owner = coarse_phi_new_[local_index];
              const double transport_coeff =
                phi_owner > 0.0 ? ComputeOutwardCurrent(coarse_cell, f, cg) / phi_owner
                                : std::numeric_limits<double>::quiet_NaN();
              if (std::isfinite(transport_coeff))
                boundary_coeff = transport_coeff;
              else
                ++local_undefined_closures;
            }
            diag += boundary_coeff;
          }
        }
      }

      for (unsigned int cgp = 0; cgp < num_coarse_groups_; ++cgp)
        if (cgp != cg and active_groups_[cgp])
          OpenSnPETScCall(
            MatSetValue(A_,
                        row,
                        MapDOF(coarse_cell.global_id, cgp),
                        -scattering[cg * num_coarse_groups_ + cgp] * coarse_cell.volume,
                        ADD_VALUES));

      OpenSnPETScCall(MatSetValue(A_, row, row, diag, ADD_VALUES));
    }
  }

  OpenSnPETScCall(MatAssemblyBegin(A_, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(MatAssemblyEnd(A_, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(KSPSetOperators(ksp_, A_, A_));

  const std::array<std::size_t, 2> local_counts = {local_nonpositive_fluxes,
                                                   local_undefined_closures};
  std::array<std::size_t, 2> global_counts = {0, 0};
  for (std::size_t i = 0; i < local_counts.size(); ++i)
    opensn::mpi_comm.all_reduce(local_counts[i], global_counts[i], mpi::op::sum<std::size_t>());
  return {global_counts[0], global_counts[1]};
}

void
CMFDAcceleration::CertifyCoarseOperator(CoarseOperatorCertificate& certificate)
{
  // A Z-matrix A (off-diagonal entries <= 0) is a nonsingular M-matrix exactly when some x > 0 has
  // A x > 0 (Berman and Plemmons, Nonnegative Matrices in the Mathematical Sciences, SIAM 1994,
  // ch. 6). Strict diagonal dominance by rows is the special case x = 1. Strict dominance by
  // columns gives x = 1 for A^T, which suffices because A is a nonsingular M-matrix exactly when
  // A^T is. The adjoint operator, whose energy coupling is transposed but whose face closures are
  // not, need not have either.
  // The witness is computed: if A is a nonsingular M-matrix, A^-1 >= 0 has no zero row, so
  // y = A^-1 1 > 0 and A y = 1 > 0, and otherwise no x > 0 has A x > 0. The test therefore solves
  // A y = 1 and checks y > 0 and A y > 0 with an explicit product, so that it does not rely on the
  // accuracy of the solve. A product entry counts as positive only beyond the rounding error
  // bound of a sum of n terms, about n u times the sum of their magnitudes (Higham, Accuracy and
  // Stability of Numerical Algorithms, 2nd ed., SIAM 2002, sec. 3.1), with u the unit roundoff;
  // for a Z-matrix the magnitudes of row i sum to 2 a_ii y_i - (A y)_i. The test is one-sided:
  // y > 0 with A y > 0 certifies A however inaccurate the solve, but a failure shows that A is not
  // a nonsingular M-matrix only if y is A^-1 1 to the solver's tolerance, which the backward-error
  // test of the coarse solves decides.
  PetscInt row_begin = 0;
  PetscInt row_end = 0;
  OpenSnPETScCall(MatGetOwnershipRange(A_, &row_begin, &row_end));
  std::size_t local_nonpositive_diagonals = 0;
  std::size_t local_positive_off_diagonals = 0;
  PetscInt local_max_row_nonzeros = 0;
  for (PetscInt row = row_begin; row < row_end; ++row)
  {
    PetscInt num_columns = 0;
    const PetscInt* columns = nullptr;
    const PetscScalar* values = nullptr;
    OpenSnPETScCall(MatGetRow(A_, row, &num_columns, &columns, &values));
    local_max_row_nonzeros = std::max(local_max_row_nonzeros, num_columns);
    // With MAT_IGNORE_ZERO_ENTRIES a zero diagonal may be absent from the sparse row.
    bool positive_diagonal = false;
    for (PetscInt j = 0; j < num_columns; ++j)
    {
      const auto value = static_cast<double>(PetscRealPart(values[j]));
      if (columns[j] == row)
        positive_diagonal = value > 0.0 and std::isfinite(value);
      else if (not(value <= 0.0) or not std::isfinite(value))
        ++local_positive_off_diagonals;
    }
    if (not positive_diagonal)
      ++local_nonpositive_diagonals;
    OpenSnPETScCall(MatRestoreRow(A_, row, &num_columns, &columns, &values));
  }
  const std::array<std::size_t, 2> local_counts = {local_nonpositive_diagonals,
                                                   local_positive_off_diagonals};
  std::array<std::size_t, 2> global_counts = {0, 0};
  for (std::size_t i = 0; i < local_counts.size(); ++i)
    opensn::mpi_comm.all_reduce(local_counts[i], global_counts[i], mpi::op::sum<std::size_t>());
  certificate.nonpositive_diagonals = global_counts[0];
  certificate.positive_off_diagonals = global_counts[1];
  PetscInt max_row_nonzeros = 0;
  opensn::mpi_comm.all_reduce(local_max_row_nonzeros, max_row_nonzeros, mpi::op::max<PetscInt>());

  // The witness is needed only for a Z-matrix with a positive diagonal and a defined closure. The
  // counts are global, so every rank takes the same branch.
  certificate.witness_failures = 0;
  certificate.witness_solve_accepted = true;
  if (certificate.nonpositive_coarse_fluxes > 0 or certificate.undefined_closures > 0 or
      certificate.nonpositive_diagonals > 0 or certificate.positive_off_diagonals > 0)
    return;
  // Factorizes A for the solve; the unshifted coarse iteration reuses the factorization.
  SetShiftedOperator(std::numeric_limits<double>::infinity());
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_db_);
  Vec ones = nullptr;
  Vec witness = nullptr;
  Vec product = nullptr;
  Vec diagonal = nullptr;
  OpenSnPETScCall(MatCreateVecs(A_, &witness, &ones));
  OpenSnPETScCall(VecDuplicate(ones, &product));
  OpenSnPETScCall(VecDuplicate(ones, &diagonal));
  OpenSnPETScCall(VecSet(ones, 1.0));
  OpenSnPETScCall(VecSet(witness, 0.0));
  OpenSnPETScCall(KSPSetInitialGuessNonzero(ksp_, PETSC_FALSE));
  OpenSnPETScCall(KSPSolve(ksp_, ones, witness));
  OpenSnPETScCall(MatMult(A_, witness, product));
  OpenSnPETScCall(MatGetDiagonal(A_, diagonal));
  const double gamma =
    static_cast<double>(max_row_nonzeros) * 0.5 * std::numeric_limits<double>::epsilon();
  const PetscScalar* witness_values = nullptr;
  const PetscScalar* product_values = nullptr;
  const PetscScalar* diagonal_values = nullptr;
  OpenSnPETScCall(VecGetArrayRead(witness, &witness_values));
  OpenSnPETScCall(VecGetArrayRead(product, &product_values));
  OpenSnPETScCall(VecGetArrayRead(diagonal, &diagonal_values));
  std::size_t local_witness_failures = 0;
  for (PetscInt i = 0; i < row_end - row_begin; ++i)
  {
    const auto y = static_cast<double>(PetscRealPart(witness_values[i]));
    const auto r = static_cast<double>(PetscRealPart(product_values[i]));
    const auto d = static_cast<double>(PetscRealPart(diagonal_values[i]));
    if (not(y > 0.0) or not std::isfinite(y) or not(r > gamma * (2.0 * d * y - r)))
      ++local_witness_failures;
  }
  OpenSnPETScCall(VecRestoreArrayRead(witness, &witness_values));
  OpenSnPETScCall(VecRestoreArrayRead(product, &product_values));
  OpenSnPETScCall(VecRestoreArrayRead(diagonal, &diagonal_values));
  opensn::mpi_comm.all_reduce(
    local_witness_failures, certificate.witness_failures, mpi::op::sum<std::size_t>());
  // The failure count is global, so every rank takes the same branch.
  if (certificate.witness_failures > 0)
    certificate.witness_solve_accepted = LinearSolveAccepted(A_, ones, witness);
  OpenSnPETScCall(VecDestroy(&ones));
  OpenSnPETScCall(VecDestroy(&witness));
  OpenSnPETScCall(VecDestroy(&product));
  OpenSnPETScCall(VecDestroy(&diagonal));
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

  // A solve is accepted when it is the exact solution of a nearby system: its normwise backward
  // error, |r| / (|A| |x| + |b|) with the Frobenius norm of A and 2-norms of the vectors, is at
  // most the relative tolerance in effect after petsc_options. This is the smallest relative
  // perturbation of A and b that x solves exactly (Rigal and Gaches, J. ACM 14, 1967; Higham,
  // Accuracy and Stability of Numerical Algorithms, 2nd ed., SIAM 2002, thm. 7.1). PETSc reports
  // success for every direct solve and tests the preconditioned residual of iterative ones, so the
  // test uses the true residual. The shifted operator A - F / k_s is nearly singular when the shift
  // is close to the eigenvalue: the solution then grows like |b| / margin, and a relative residual
  // |r| / |b| of a backward stable solve grows with it, but the backward error does not, and the
  // solution direction, which is all the eigensolve uses, is accurate (Peters and Wilkinson, SIAM
  // Review 21, 1979). The same test serves both operators. The Frobenius norm counts only the rows
  // of the active groups (see LinearSolveAccepted).
  Mat ksp_operator = nullptr;
  OpenSnPETScCall(KSPGetOperators(ksp_, &ksp_operator, nullptr));
  last_ksp_converged_ = LinearSolveAccepted(ksp_operator, rhs_, x);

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

bool
CMFDAcceleration::LinearSolveAccepted(Mat op, Vec b, Vec x) const
{
  Vec residual = nullptr;
  OpenSnPETScCall(VecDuplicate(b, &residual));
  OpenSnPETScCall(MatMult(op, x, residual));
  OpenSnPETScCall(VecAYPX(residual, -1.0, b));
  PetscReal residual_norm = 0.0;
  PetscReal rhs_norm = 0.0;
  PetscReal solution_norm = 0.0;
  OpenSnPETScCall(VecNorm(residual, NORM_2, &residual_norm));
  OpenSnPETScCall(VecNorm(b, NORM_2, &rhs_norm));
  OpenSnPETScCall(VecNorm(x, NORM_2, &solution_norm));
  OpenSnPETScCall(VecDestroy(&residual));
  // The operator norm is that of the rows of the active groups, which are the system that is
  // solved. The identity rows of the inactive groups would dominate the norm of an operator with
  // small coefficients and loosen the test. The residual covers every row, so a flux that is not
  // zero in an inactive group still fails.
  // A rank owns a contiguous range of rows, which need not be those of its coarse cells. MapDOF
  // numbers the groups of a coarse cell consecutively, so the group of a row is its remainder.
  PetscInt row_begin = 0;
  PetscInt row_end = 0;
  OpenSnPETScCall(MatGetOwnershipRange(op, &row_begin, &row_end));
  double local_sum_of_squares = 0.0;
  for (PetscInt row = row_begin; row < row_end; ++row)
  {
    if (not active_groups_[static_cast<std::size_t>(row) % num_coarse_groups_])
      continue;
    PetscInt num_columns = 0;
    const PetscScalar* values = nullptr;
    OpenSnPETScCall(MatGetRow(op, row, &num_columns, nullptr, &values));
    for (PetscInt j = 0; j < num_columns; ++j)
    {
      const auto value = static_cast<double>(PetscRealPart(values[j]));
      local_sum_of_squares += value * value;
    }
    OpenSnPETScCall(MatRestoreRow(op, row, &num_columns, nullptr, &values));
  }
  double sum_of_squares = 0.0;
  opensn::mpi_comm.all_reduce(local_sum_of_squares, sum_of_squares, mpi::op::sum<double>());
  const double operator_norm = std::sqrt(sum_of_squares);
  // The backward error is the residual divided by this scale. A zero scale leaves it undefined, so
  // the solve is not accepted. That happens for a zero right side and solution, and for values so
  // small that their squares underflow.
  const double scale =
    operator_norm * static_cast<double>(solution_norm) + static_cast<double>(rhs_norm);
  return std::isfinite(scale) and scale > 0.0 and
         (static_cast<double>(residual_norm) <= linear_rel_tol_ * scale or
          static_cast<double>(residual_norm) <= linear_abs_tol_);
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

std::vector<double>
CMFDAcceleration::ComputeCoarseFissionRates(const std::vector<double>& coarse_phi) const
{
  OpenSnInvalidArgumentIf(coarse_phi.size() != coarse_mesh_.NumLocalCells() * num_coarse_groups_,
                          "Coarse scalar flux vector size mismatch.");

  std::vector<double> rates(coarse_mesh_.NumLocalCells(), 0.0);
  std::vector<double> production;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    if (not ComputeCoarseProduction(homogenized_xs_.at(coarse_cell.local_id), production))
      continue;

    const auto coarse_offset = coarse_cell.local_id * num_coarse_groups_;
    double rate = 0.0;
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
      for (unsigned int cgp = 0; cgp < num_coarse_groups_; ++cgp)
        rate += production[cg * num_coarse_groups_ + cgp] * coarse_phi[coarse_offset + cgp] *
                coarse_cell.volume;
    rates[coarse_cell.local_id] = rate;
  }
  return rates;
}

double
CMFDAcceleration::ComputeCoarseFissionProduction(const std::vector<double>& coarse_phi) const
{
  double local_production = 0.0;
  for (const double rate : ComputeCoarseFissionRates(coarse_phi))
    local_production += rate;

  double global_production = 0.0;
  mpi_comm.all_reduce(local_production, global_production, mpi::op::sum<double>());
  return global_production;
}

CMFDAcceleration::FluxUpdateDiagnostics
CMFDAcceleration::AnalyzeFluxUpdate(std::span<const double> phi, const double k_eff) const
{
  const auto& transport_views = do_problem_.GetCellTransportViews();
  const auto& grid = *do_problem_.GetGrid();
  const auto num_moments = do_problem_.GetNumMoments();
  double local_min_phi = std::numeric_limits<double>::max();
  bool local_nonfinite = false;
  // A correction scales every flux moment, so a large ratio can overflow a higher moment while the
  // scalar flux stays finite. Every moment is therefore checked for finiteness, and the scalar
  // flux gives the minimum.
  for (const auto& cell : grid.GetLocalCells())
  {
    const auto& transport_view = transport_views[cell->local_id];
    for (int i = 0; i < transport_view.GetNumNodes(); ++i)
      for (unsigned int m = 0; m < num_moments; ++m)
        for (unsigned int g = 0; g < num_groups_; ++g)
        {
          const auto value = phi[transport_view.MapDOF(i, m, first_group_ + g)];
          local_nonfinite = local_nonfinite or not std::isfinite(value);
          if (m == 0)
            local_min_phi = std::min(local_min_phi, value);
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
CMFDAcceleration::ApplyFluxCorrection(std::span<const double> transport_phi_new,
                                      const std::vector<double>& coarse_phi,
                                      const double old_fission_production,
                                      const double transport_k_eff,
                                      FluxUpdateDiagnostics& diagnostics,
                                      bool& skipped_correction,
                                      std::string& skip_reason)
{
  skipped_correction = false;
  skip_reason.clear();
  const auto transport_diagnostics = AnalyzeFluxUpdate(transport_phi_new, transport_k_eff);
  OpenSnLogicalErrorIf(transport_diagnostics.has_invalid_k,
                       "CMFD input transport update has an invalid k-eigenvalue.");
  OpenSnLogicalErrorIf(transport_diagnostics.has_nonfinite_flux,
                       "CMFD input transport update has non-finite scalar flux values.");

  const auto Skip = [&](const std::string& reason)
  {
    diagnostics = transport_diagnostics;
    phi_new_local_.Assign(transport_phi_new);
    skipped_correction = true;
    skip_reason = reason;
    if (verbose_ or outer_iteration_ < 5 or outer_iteration_ % 25 == 0)
      log.Log0Warning() << no_wrap << "CMFD correction skipped (" << reason
                        << "). Using the unaccelerated transport update.";
    return transport_k_eff;
  };

  // The correction scales the fine flux of each coarse cell and coarse group by the ratio of the
  // coarse solution to the restricted transport flux. The ratio of an inactive group is zero, the
  // flux of that group in the eigenvector. Keeping its transport flux instead would keep its
  // fission neutrons in the k below, which could then stay near its starting value while that flux
  // decays. The certificate makes the active flux positive, and the coarse eigensolve keeps its
  // iterates nonnegative. An active coarse value can still be exactly zero where the coarse
  // operator does not connect it to any fission source. A ratio of an active group that is not
  // positive and finite, from such a value or from a coarse solve that was not accurate enough to
  // keep the iterates nonnegative, skips the correction.
  int local_invalid_ratio = 0;
  for (std::size_t i = 0; i < coarse_phi.size() and local_invalid_ratio == 0; ++i)
  {
    if (not active_groups_[i % num_coarse_groups_])
      continue;
    const double ratio = coarse_phi[i] / coarse_phi_new_[i];
    if (not(ratio > 0.0) or not std::isfinite(ratio))
      local_invalid_ratio = 1;
  }
  int invalid_ratio = 0;
  opensn::mpi_comm.all_reduce(local_invalid_ratio, invalid_ratio, mpi::op::max<int>());
  if (invalid_ratio != 0)
    return Skip("nonpositive_coarse_ratio");

  std::vector<double> candidate_phi_new(transport_phi_new.begin(), transport_phi_new.end());
  // Every flux moment of a cell and coarse group is scaled by the same ratio, which scales the
  // angular flux it describes. Scaling only the scalar moment would leave the higher moments of the
  // transport iterate, so that after a large correction they dominate the anisotropic scattering
  // source of the next sweep and make it negative in some directions. With P1 scattering a
  // correction that lowers the thermal flux 1e5-fold, next to vacuum, gave a negative flux in every
  // group and a negative k, and in reflector cells negative coarse fluxes that kept the iteration
  // from converging. The lagged angular fluxes that the next sweep reads, at opposing reflecting
  // boundaries and where a sweep cycle is broken, are scaled by the same ratios, so that the
  // corrected iterate describes one angular flux.
  auto fine_cell_ratios = CMFDComputeFineCellRatios(
    do_problem_, num_groups_, group_aggregation_size_, coarse_mesh_, coarse_phi_new_, coarse_phi);
  // The computed ratio is one where the restricted transport flux is exactly zero.
  for (std::size_t i = 0; i < fine_cell_ratios.size(); ++i)
    if (not active_groups_[i % num_coarse_groups_])
      fine_cell_ratios[i] = 0.0;
  CMFDApplyFineCellRatios(do_problem_,
                          first_group_,
                          num_groups_,
                          group_aggregation_size_,
                          fine_cell_ratios,
                          true,
                          candidate_phi_new);
  const double candidate_fission_production =
    ComputeFissionProduction(do_problem_, candidate_phi_new);
  const double candidate_k_eff =
    candidate_fission_production / old_fission_production * solver_->GetEigenvalue();
  diagnostics = AnalyzeFluxUpdate(candidate_phi_new, candidate_k_eff);
  if (diagnostics.has_invalid_k)
    return Skip("invalid_k");
  if (diagnostics.has_nonfinite_flux)
    return Skip("nonfinite_flux");
  phi_new_local_.Assign(candidate_phi_new);
  ScaleAngularFlux(fine_cell_ratios);
  return candidate_k_eff;
}

void
CMFDAcceleration::ScaleAngularFlux(const std::vector<double>& fine_cell_ratios)
{
  for (const auto& groupset : do_problem_.GetGroupsets())
  {
    if (not groupset.angle_agg)
      continue;
    // The ratio of the cell that reads a lagged value scales it in every direction.
    const auto ratio = [&](std::uint32_t cell_local_id,
                           unsigned int /*face*/,
                           unsigned int /*face_node*/,
                           unsigned int group_index)
    {
      const auto coarse_group =
        (groupset.first_group + group_index - first_group_) / group_aggregation_size_;
      return fine_cell_ratios[static_cast<std::size_t>(cell_local_id) * num_coarse_groups_ +
                              coarse_group];
    };
    // Saved directions and face tallies must represent the same corrected flux as the
    // moments, including when the iteration limit is reached immediately after this update.
    auto& saved = do_problem_.GetPsiNewLocal();
    auto& outflows = do_problem_.GetCellOutflowViews();
    for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
    {
      const auto id = cell->local_id;
      for (unsigned int g = 0; g < groupset.GetNumGroups(); ++g)
      {
        const auto scale = ratio(id, 0, 0, g);
        for (std::size_t f = 0; f < cell->faces.size(); ++f)
          outflows[id].Scale(f, groupset.first_group + g, scale);
        if (saved.IsAllocated(groupset.id))
          for (std::uint32_t angle = 0; angle < groupset.quadrature->GetNumAngles(); ++angle)
            for (std::uint32_t node = 0; node < saved.GetCellNumNodes(id); ++node)
              saved.Get(id, angle, groupset.id, g, node) *= scale;
      }
    }
    const auto scales = groupset.angle_agg->MapNodalValuesToDelayedAngularDOFs(ratio);
    auto psi = groupset.angle_agg->GetNewDelayedAngularDOFsAsSTLVector();
    OpenSnLogicalErrorIf(scales.size() != psi.size(),
                         "CMFD lagged angular flux scales differ in size from the lagged fluxes.");
    for (std::size_t i = 0; i < psi.size(); ++i)
      psi[i] *= scales[i];
    groupset.angle_agg->SetNewDelayedAngularDOFsFromSTLVector(psi);
    // The next transport update starts from the old lagged fluxes, and the copy of the corrected
    // flux moments into the old ones does not include them.
    groupset.angle_agg->SetDelayedPsiNew2Old();
  }
}

void
CMFDAcceleration::SetShiftedOperator(const double k_shift)
{
  OpenSnLogicalErrorIf(not(k_shift > 0.0), "CMFD Wielandt shift must be positive.");
  // An infinite shift is the unshifted operator.
  if (std::isinf(k_shift))
  {
    OpenSnPETScCall(KSPSetOperators(ksp_, A_, A_));
    const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_db_);
    OpenSnPETScCall(KSPSetUp(ksp_));
    return;
  }
  if (A_shift_)
    OpenSnPETScCall(MatDestroy(&A_shift_));
  OpenSnPETScCall(MatDuplicate(A_, MAT_COPY_VALUES, &A_shift_));
  OpenSnPETScCall(MatSetOption(A_shift_, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));

  // The operator couples homogenized coarse cells, so the shift subtracts the homogenized
  // production of each coarse cell, the same matrix the right-hand side uses.
  std::vector<double> production;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    if (not ComputeCoarseProduction(homogenized_xs_.at(coarse_cell.local_id), production))
      continue;
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
    {
      const auto row = MapDOF(coarse_cell.global_id, cg);
      for (unsigned int cgp = 0; cgp < num_coarse_groups_; ++cgp)
        if (const double value = production[cg * num_coarse_groups_ + cgp];
            value != 0.0 and active_groups_[cgp])
          OpenSnPETScCall(MatSetValue(A_shift_,
                                      row,
                                      MapDOF(coarse_cell.global_id, cgp),
                                      -value * coarse_cell.volume / k_shift,
                                      ADD_VALUES));
    }
  }
  OpenSnPETScCall(MatAssemblyBegin(A_shift_, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(MatAssemblyEnd(A_shift_, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(KSPSetOperators(ksp_, A_shift_, A_shift_));
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_db_);
  OpenSnPETScCall(KSPSetUp(ksp_));
}

void
CMFDAcceleration::CheckOpticalThickness()
{
  // One-group transport cross section of each coarse cell, weighted by the coarse-group fluxes,
  // times the cell's extent along each axis. The extent is the spread of the face centroids,
  // which is exact for boxes and a fair measure for other cells.
  double local_max[3] = {0.0, 0.0, 0.0};
  std::size_t local_thick = 0;
  // Largest transport cross section of a thick coarse cell, for the suggested cell size.
  double local_max_thick_sigma_tr = 0.0;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    const auto& xs = homogenized_xs_.at(coarse_cell.local_id);
    double weighted = 0.0;
    double weight = 0.0;
    for (unsigned int cg = 0; cg < num_coarse_groups_; ++cg)
    {
      const double phi = std::fabs(coarse_phi_new_[coarse_cell.local_id * num_coarse_groups_ + cg]);
      if (xs.diffusion[cg] > 0.0)
      {
        weighted += phi / (3.0 * xs.diffusion[cg]);
        weight += phi;
      }
    }
    if (weight <= 0.0 or coarse_cell.faces.empty())
      continue;
    const double sigma_tr = weighted / weight;
    std::array<double, 3> low = {std::numeric_limits<double>::max(),
                                 std::numeric_limits<double>::max(),
                                 std::numeric_limits<double>::max()};
    std::array<double, 3> high = {std::numeric_limits<double>::lowest(),
                                  std::numeric_limits<double>::lowest(),
                                  std::numeric_limits<double>::lowest()};
    for (const auto& face : coarse_cell.faces)
      for (int d = 0; d < 3; ++d)
      {
        low[d] = std::min(low[d], face.centroid[d]);
        high[d] = std::max(high[d], face.centroid[d]);
      }
    bool thick = false;
    for (int d = 0; d < 3; ++d)
    {
      const double tau = sigma_tr * (high[d] - low[d]);
      local_max[d] = std::max(local_max[d], tau);
      thick = thick or tau > optically_thick_mfp;
    }
    if (thick)
    {
      ++local_thick;
      local_max_thick_sigma_tr = std::max(local_max_thick_sigma_tr, sigma_tr);
    }
  }
  double global_max[3] = {0.0, 0.0, 0.0};
  opensn::mpi_comm.all_reduce(local_max, 3, global_max, mpi::op::max<double>());
  std::size_t global_thick = 0;
  opensn::mpi_comm.all_reduce(local_thick, global_thick, mpi::op::sum<std::size_t>());
  double max_thick_sigma_tr = 0.0;
  opensn::mpi_comm.all_reduce(local_max_thick_sigma_tr, max_thick_sigma_tr, mpi::op::max<double>());
  const int axis = static_cast<int>(std::max_element(global_max, global_max + 3) - global_max);
  const double tau = global_max[axis];
  if (verbose_)
    log.Log() << no_wrap << "CMFD coarse-cell optical thickness: max x = " << global_max[0]
              << ", y = " << global_max[1] << ", z = " << global_max[2] << " mean free paths";
  if (global_thick == 0)
    return;
  // The Fourier rate at this thickness, interpolated linearly in log(tau) between the analyzed
  // thicknesses, and the last analyzed rate beyond them.
  double rate = fourier_rate.back();
  for (std::size_t i = 1; i < fourier_thickness.size(); ++i)
    if (tau <= fourier_thickness[i])
    {
      const double weight = std::log(tau / fourier_thickness[i - 1]) /
                            std::log(fourier_thickness[i] / fourier_thickness[i - 1]);
      rate = fourier_rate[i - 1] + weight * (fourier_rate[i] - fourier_rate[i - 1]);
      break;
    }
  const char axis_name = static_cast<char>('x' + axis);
  log.Log0Warning() << no_wrap << "CMFD: " << global_thick << " of "
                    << coarse_mesh_.NumGlobalCells() << " coarse cells are thicker than "
                    << optically_thick_mfp << " transport mean free paths (largest " << tau
                    << " along " << axis_name
                    << "). CMFD with one sweep per update converges slowly on optically thick "
                       "coarse cells: a Fourier analysis of the power iteration gives about "
                    << rate
                    << " per update at this thickness, whatever the scattering ratio. "
                       "Coarse cells of at most "
                    << recommended_coarse_mfp << " mean free paths, at most "
                    << recommended_coarse_mfp / max_thick_sigma_tr << " along " << axis_name
                    << " in the densest of these cells, need several times fewer updates. The "
                       "coarse mesh cannot be finer than the transport mesh, so refine the "
                       "transport mesh along "
                    << axis_name << " where needed.";
}

} // namespace opensn
