// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_runtime_builder.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/cbc_sweep_orderings.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aah_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/aah.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/logging/log.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/mesh/grid_face_histogram.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_parallel_for.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <ranges>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace opensn
{

#ifndef __OPENSN_WITH_GPU__
namespace detail
{

void
BuildAAHGPUFludsCommonData(SweepRuntime& runtime,
                           const SpatialDiscretization& discretization,
                           const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                           std::size_t num_setup_threads)
{
  static_cast<void>(runtime);
  static_cast<void>(discretization);
  static_cast<void>(grid_nodal_mappings);
  static_cast<void>(num_setup_threads);
  throw std::runtime_error(
    "GPU sweeps require OpenSn built with a GPU backend (OPENSN_WITH_CUDA, OPENSN_WITH_HIP, or "
    "OPENSN_WITH_SYCL).");
}

void
BuildCBCGPUFludsCommonData(SweepRuntime& runtime,
                           const SpatialDiscretization& discretization,
                           const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                           const SPDSFaceNeighborInfoVec& neighbors,
                           std::size_t num_setup_threads)
{
  static_cast<void>(runtime);
  static_cast<void>(discretization);
  static_cast<void>(grid_nodal_mappings);
  static_cast<void>(neighbors);
  static_cast<void>(num_setup_threads);
  throw std::runtime_error(
    "GPU sweeps require OpenSn built with a GPU backend (OPENSN_WITH_CUDA, OPENSN_WITH_HIP, or "
    "OPENSN_WITH_SYCL).");
}

} // namespace detail
#endif

namespace detail
{

UniqueSOGroupings
GroupDirectionsByOrthant(const std::string& problem_name,
                         const AngularQuadrature& quadrature,
                         const unsigned int dimension)
{
  OpenSnLogicalErrorIf(dimension != 2 and dimension != 3,
                       problem_name + ": Orthant angle aggregation requires a 2D or 3D mesh.");

  UniqueSOGroupings groupings(size_t{1} << dimension);
  for (size_t n = 0; n < quadrature.GetNumAngles(); ++n)
  {
    const auto& omega = quadrature.GetOmega(n);
    const std::array<double, 3> components = {omega.x, omega.y, omega.z};
    size_t orthant = 0;
    for (unsigned int d = 0; d < dimension; ++d)
    {
      OpenSnLogicalErrorIf(std::abs(components[d]) <= FACE_ORIENTATION_TOLERANCE,
                           problem_name + ": Orthant angle aggregation cannot use direction " +
                             std::to_string(n) + " " + omega.PrintStr() + ": Omega_" + "xyz"[d] +
                             " is zero, so the direction is not inside any one " +
                             (dimension == 2 ? "quadrant." : "octant."));
      if (components[d] > 0.0)
        orthant |= size_t{1} << d;
    }
    groupings[orthant].push_back(n);
  }

  groupings.erase(std::remove_if(groupings.begin(),
                                 groupings.end(),
                                 [](const DirIDs& ids) { return ids.empty(); }),
                  groupings.end());
  return groupings;
}

Vector3
SweepOrderingOmega(const AngularQuadrature& quadrature,
                   const DirIDs& so_grouping,
                   AngleAggregationType agg_type)
{
  const bool shared_orientation = agg_type == AngleAggregationType::POLAR or
                                  agg_type == AngleAggregationType::QUADRANT or
                                  agg_type == AngleAggregationType::OCTANT;
  if (so_grouping.size() == 1 or not shared_orientation)
    return quadrature.GetOmega(so_grouping.front());

  Vector3 sum;
  for (const auto dir_id : so_grouping)
    sum += quadrature.GetOmega(dir_id);
  return sum.Normalized();
}

} // namespace detail

namespace
{

using detail::RunSweepCollectiveSequence;
using detail::RunSweepSetupCollectively;

void
AppendNonEmptyGrouping(UniqueSOGroupings& unique_so_groupings, DirIDs dir_ids)
{
  if (not dir_ids.empty())
    unique_so_groupings.push_back(std::move(dir_ids));
}

DirIDToSOMap
BuildDirectionToSweepOrderingMap(const UniqueSOGroupings& unique_so_groupings)
{
  DirIDToSOMap dir_id_to_so_map;
  for (size_t so_grouping_id = 0; so_grouping_id < unique_so_groupings.size(); ++so_grouping_id)
    for (const size_t dir_id : unique_so_groupings[so_grouping_id])
      dir_id_to_so_map[dir_id] = so_grouping_id;

  return dir_id_to_so_map;
}

std::pair<UniqueSOGroupings, DirIDToSOMap>
AssociateSOsAndDirections(const std::string& problem_name,
                          const std::shared_ptr<Mesh>& grid,
                          const AngularQuadrature& quadrature,
                          AngleAggregationType agg_type,
                          GeometryType geometry_type)
{
  if (quadrature.GetOmegas().empty())
    throw std::logic_error(problem_name + ": Quadrature with no omegas cannot be used");
  if (quadrature.GetWeights().empty())
    throw std::logic_error(problem_name + ": Quadrature with no weights cannot be used");

  UniqueSOGroupings unique_so_groupings;
  switch (agg_type)
  {
    case AngleAggregationType::SINGLE:
    {
      if (geometry_type == GeometryType::TWOD_CYLINDRICAL or
          geometry_type == GeometryType::ONED_SPHERICAL)
      {
        const auto* product_quad = dynamic_cast<const ProductQuadrature*>(&quadrature);
        if (product_quad)
        {
          for (const auto& dir_set : product_quad->GetDirectionMap())
            for (const auto dir_id : dir_set.second)
              AppendNonEmptyGrouping(unique_so_groupings, {dir_id});
        }
        else
        {
          const size_t num_dirs = quadrature.GetNumAngles();
          for (size_t n = 0; n < num_dirs; ++n)
            AppendNonEmptyGrouping(unique_so_groupings, {n});
        }
      }
      else
      {
        const size_t num_dirs = quadrature.GetNumAngles();
        for (size_t n = 0; n < num_dirs; ++n)
          AppendNonEmptyGrouping(unique_so_groupings, {n});
      }
      break;
    }
    case AngleAggregationType::POLAR:
    {
      if (grid->GetType() != ORTHOGONAL and grid->GetDimension() != 2 and not grid->Extruded())
        throw std::logic_error(
          problem_name +
          ": The simulation is using polar angle aggregation for which only certain geometry "
          "types are supported, i.e., ORTHOGONAL, 2D or 3D EXTRUDED");

      const auto quad_type = quadrature.GetType();
      if (quad_type != AngularQuadratureType::PRODUCT_QUADRATURE)
        throw std::logic_error(problem_name +
                               ": The simulation is using polar angle aggregation for which only "
                               "Product-type quadratures are supported");

      try
      {
        const auto& product_quad = dynamic_cast<const ProductQuadrature&>(quadrature);

        const auto& azimuthal_angles = product_quad.GetAzimuthalAngles();
        const auto& polar_angles = product_quad.GetPolarAngles();
        const auto num_azimuthal = azimuthal_angles.size();
        const auto num_polar = polar_angles.size();

        std::vector<size_t> upward_polar_ids;
        std::vector<size_t> downward_polar_ids;
        for (size_t p = 0; p < num_polar; ++p)
          if (polar_angles[p] > M_PI_2)
            upward_polar_ids.push_back(p);
          else
            downward_polar_ids.push_back(p);

        auto MapPolarAndAzimuthalIDs =
          [&product_quad, &unique_so_groupings](const DirIDs& polar_ids, size_t azimuthal_id)
        {
          DirIDs dir_ids;
          dir_ids.reserve(polar_ids.size());
          for (const size_t p : polar_ids)
            dir_ids.push_back(product_quad.GetAngleNum(p, azimuthal_id));
          AppendNonEmptyGrouping(unique_so_groupings, std::move(dir_ids));
        };

        for (size_t a = 0; a < num_azimuthal; ++a)
        {
          if (not upward_polar_ids.empty())
            MapPolarAndAzimuthalIDs(upward_polar_ids, a);
          if (not downward_polar_ids.empty())
            MapPolarAndAzimuthalIDs(downward_polar_ids, a);
        }
      }
      catch (const std::bad_cast&)
      {
        throw std::runtime_error(problem_name +
                                 ": Casting the angular quadrature to the product quadrature base "
                                 "failed");
      }

      break;
    }
    case AngleAggregationType::AZIMUTHAL:
    {
      if (geometry_type != GeometryType::ONED_SPHERICAL and
          geometry_type != GeometryType::TWOD_CYLINDRICAL)
        throw std::logic_error(problem_name +
                               ": AZIMUTHAL aggregation is only valid for TWOD_CYLINDRICAL and "
                               "ONED_SPHERICAL geometries");

      const auto quad_type = quadrature.GetType();
      if (quad_type != AngularQuadratureType::PRODUCT_QUADRATURE)
        throw std::logic_error(problem_name +
                               ": AZIMUTHAL aggregation requires a product quadrature.");

      try
      {
        const auto& product_quad = dynamic_cast<const ProductQuadrature&>(quadrature);

        // Each direction set is an ordered angular sequence. Split it into the directions that
        // stream toward and away from the axis (RZ) or center (1D spherical); each part keeps the
        // sequence order required by the angular-derivative recursion.
        const bool spherical = geometry_type == GeometryType::ONED_SPHERICAL;
        for (const auto& dir_set : product_quad.GetDirectionMap())
        {
          std::vector<unsigned int> group1;
          std::vector<unsigned int> group2;
          for (const auto& dir_id : dir_set.second)
          {
            const bool inward = spherical ? quadrature.GetOmega(dir_id).z < 0.0
                                          : quadrature.GetAbscissa(dir_id).phi > M_PI_2;
            if (inward)
              group1.push_back(dir_id);
            else
              group2.push_back(dir_id);
          }

          AppendNonEmptyGrouping(unique_so_groupings, {group1.begin(), group1.end()});
          AppendNonEmptyGrouping(unique_so_groupings, {group2.begin(), group2.end()});
        }
      }
      catch (const std::bad_cast&)
      {
        throw std::runtime_error(problem_name +
                                 ": Casting the angular quadrature to the product quadrature base "
                                 "failed");
      }

      break;
    }
    case AngleAggregationType::QUADRANT:
    case AngleAggregationType::OCTANT:
    {
      const bool octant = agg_type == AngleAggregationType::OCTANT;
      if (grid->GetType() != MeshType::ORTHOGONAL or
          (octant and geometry_type != GeometryType::THREED_CARTESIAN) or
          (not octant and geometry_type != GeometryType::TWOD_CARTESIAN))
        throw std::logic_error(problem_name + ": " + (octant ? "OCTANT" : "QUADRANT") +
                               " angle aggregation requires a matching Cartesian orthogonal "
                               "mesh.");
      unique_so_groupings =
        detail::GroupDirectionsByOrthant(problem_name, quadrature, grid->GetDimension());
      break;
    }
    default:
      throw std::invalid_argument(problem_name + ": Called with UNDEFINED angle aggregation type");
  }

  auto dir_id_to_so_map = BuildDirectionToSweepOrderingMap(unique_so_groupings);
  return {std::move(unique_so_groupings), std::move(dir_id_to_so_map)};
}

void
BuildSweepOrderingGroups(
  SweepRuntime& runtime,
  const std::string& problem_name,
  const std::vector<LBSGroupset>& groupsets,
  const std::shared_ptr<Mesh>& grid,
  GeometryType geometry_type,
  std::map<std::shared_ptr<AngularQuadrature>, bool>& allow_cycles_map,
  std::map<std::shared_ptr<AngularQuadrature>, AngleAggregationType>& angle_aggregation_map)
{
  for (const auto& groupset : groupsets)
  {
    if (runtime.quadrature_unq_so_grouping_map.count(groupset.quadrature) == 0)
    {
      runtime.quadrature_order.push_back(groupset.quadrature);
      runtime.quadrature_unq_so_grouping_map[groupset.quadrature] = AssociateSOsAndDirections(
        problem_name, grid, *groupset.quadrature, groupset.angleagg_method, geometry_type);
    }

    if (allow_cycles_map.count(groupset.quadrature) == 0)
      allow_cycles_map[groupset.quadrature] = groupset.allow_cycles;
    else if (allow_cycles_map.at(groupset.quadrature) != groupset.allow_cycles)
      throw std::invalid_argument(problem_name +
                                  ": Groupsets sharing a quadrature must use the same "
                                  "allow_cycles setting.");

    if (angle_aggregation_map.count(groupset.quadrature) == 0)
      angle_aggregation_map[groupset.quadrature] = groupset.angleagg_method;
    else if (angle_aggregation_map.at(groupset.quadrature) != groupset.angleagg_method)
      throw std::invalid_argument(problem_name +
                                  ": Groupsets sharing a quadrature must use the same angle "
                                  "aggregation type.");
  }
}

template <typename CreateSPDS>
void
BuildSPDSForSweepOrderings(
  SweepRuntime& runtime,
  const std::map<std::shared_ptr<AngularQuadrature>, AngleAggregationType>& aggregation_map,
  std::size_t max_threads,
  CreateSPDS create_spds)
{
  struct WorkItem
  {
    std::shared_ptr<AngularQuadrature> quadrature;
    size_t sweep_ordering_id = 0;
    Vector3 omega;
  };
  std::vector<WorkItem> work;
  for (const auto& quadrature : runtime.quadrature_order)
  {
    const auto& info = runtime.quadrature_unq_so_grouping_map.at(quadrature);
    const auto& unique_so_groupings = info.first;
    size_t sweep_ordering_id = 0;
    const auto agg_type = aggregation_map.at(quadrature);
    for (const auto& so_grouping : unique_so_groupings)
      work.push_back({quadrature,
                      sweep_ordering_id++,
                      detail::SweepOrderingOmega(*quadrature, so_grouping, agg_type)});
  }

  for (auto& [quadrature, spds_list] : runtime.quadrature_spds_map)
    spds_list.clear();
  if (work.empty())
    return;
  std::vector<std::shared_ptr<SPDS>> result(work.size());
  const auto nthreads = SetupThreadCount(max_threads, work.size());
  log.Log() << "SPDS construction: " << work.size() << " angles (" << nthreads << " thread(s))";
  ParallelFor(
    work.size(),
    nthreads,
    [&](size_t i)
    { result[i] = create_spds(work[i].quadrature, work[i].sweep_ordering_id, work[i].omega); });
  for (size_t i = 0; i < work.size(); ++i)
    runtime.quadrature_spds_map[work[i].quadrature].push_back(std::move(result[i]));
  log.Log() << "SPDS construction done";
}

std::vector<std::shared_ptr<AAH_SPDS>> GetAAHSPDSList(const SweepRuntime& runtime);
std::vector<std::shared_ptr<CBC_SPDS>> GetCBCSPDSList(const SweepRuntime& runtime);

void
BuildAAHSPDS(
  SweepRuntime& runtime,
  const std::shared_ptr<Mesh>& grid,
  const SPDSFaceNeighborInfoVec& face_neighbor_info,
  const std::map<std::shared_ptr<AngularQuadrature>, bool>& allow_cycles_map,
  const std::map<std::shared_ptr<AngularQuadrature>, AngleAggregationType>& aggregation_map,
  bool use_gpus,
  std::size_t max_threads)
{
  BuildSPDSForSweepOrderings(runtime,
                             aggregation_map,
                             max_threads,
                             [&grid, &face_neighbor_info, &allow_cycles_map](
                               const std::shared_ptr<AngularQuadrature>& quadrature,
                               size_t sweep_ordering_id,
                               const Vector3& omega) -> std::shared_ptr<SPDS>
                             {
                               return std::make_shared<AAH_SPDS>(
                                 static_cast<int>(sweep_ordering_id),
                                 omega,
                                 grid,
                                 face_neighbor_info,
                                 allow_cycles_map.at(quadrature),
                                 false);
                             });

  const auto spds_list = GetAAHSPDSList(runtime);
  if (use_gpus)
    for (const auto& spds : spds_list)
      spds->CopySPLSDataOnDevice();
}

void
BuildCBCSPDS(
  SweepRuntime& runtime,
  const std::shared_ptr<Mesh>& grid,
  const std::shared_ptr<const SPDSFaceNeighborInfoVec>& face_neighbor_info,
  const std::map<std::shared_ptr<AngularQuadrature>, bool>& allow_cycles_map,
  const std::map<std::shared_ptr<AngularQuadrature>, AngleAggregationType>& aggregation_map,
  bool use_gpus,
  std::size_t max_threads)
{
  // SPDS numbering determines the order of collectives across quadratures.
  std::map<std::shared_ptr<AngularQuadrature>, size_t> ordinal_offsets;
  size_t num_sweep_orderings = 0;
  for (const auto& quadrature : runtime.quadrature_order)
  {
    ordinal_offsets[quadrature] = num_sweep_orderings;
    num_sweep_orderings += runtime.quadrature_unq_so_grouping_map.at(quadrature).first.size();
  }
  OpenSnLogicalErrorIf(num_sweep_orderings > static_cast<size_t>(std::numeric_limits<int>::max()),
                       "The CBC sweep ordering count exceeds the SPDS ordinal range.");

  BuildSPDSForSweepOrderings(
    runtime,
    aggregation_map,
    max_threads,
    [&grid, &face_neighbor_info, &allow_cycles_map, &ordinal_offsets, use_gpus](
      const std::shared_ptr<AngularQuadrature>& quadrature,
      size_t sweep_ordering_id,
      const Vector3& omega) -> std::shared_ptr<SPDS>
    {
      const auto id = static_cast<int>(ordinal_offsets.at(quadrature) + sweep_ordering_id);
      const auto allow_cycles = allow_cycles_map.at(quadrature);
      if (use_gpus)
        return std::make_shared<CBC_SPDS>(
          id, omega, grid, face_neighbor_info, allow_cycles, CBC_SPDS::TaskStorage::DEVICE_TASKS);
      return std::make_shared<CBC_SPDS>(
        id, omega, grid, face_neighbor_info, allow_cycles, CBC_SPDS::TaskStorage::HOST_CSR);
    });
}

std::vector<std::shared_ptr<AAH_SPDS>>
GetAAHSPDSList(const SweepRuntime& runtime)
{
  std::vector<std::shared_ptr<AAH_SPDS>> aah_spds_list;
  for (const auto& quadrature : runtime.quadrature_order)
  {
    const auto& spds_list = runtime.quadrature_spds_map.at(quadrature);
    for (const auto& spds : spds_list)
      aah_spds_list.push_back(std::static_pointer_cast<AAH_SPDS>(spds));
  }

  return aah_spds_list;
}

std::vector<std::shared_ptr<CBC_SPDS>>
GetCBCSPDSList(const SweepRuntime& runtime)
{
  std::vector<std::shared_ptr<CBC_SPDS>> cbc_spds_list;
  for (const auto& [quadrature, spds_list] : runtime.quadrature_spds_map)
    for (const auto& spds : spds_list)
      cbc_spds_list.push_back(std::static_pointer_cast<CBC_SPDS>(spds));

  std::ranges::sort(cbc_spds_list, {}, &CBC_SPDS::GetId);

  return cbc_spds_list;
}

int
GetSweepGraphOwner(size_t spds_ordinal, size_t num_spds)
{
  OpenSnLogicalErrorIf(num_spds == 0, "Cannot assign an owner without AAH sweep graphs.");
  const auto comm_size = static_cast<size_t>(opensn::mpi_comm.size());
  if (num_spds <= comm_size)
    return static_cast<int>((spds_ordinal * comm_size) / num_spds);
  return static_cast<int>(spds_ordinal % comm_size);
}

std::vector<int>
BuildOffsets(const std::vector<int>& counts, const char* error_message)
{
  std::vector<int> offsets(counts.size(), 0);
  for (size_t i = 1; i < counts.size(); ++i)
  {
    OpenSnLogicalErrorIf(counts[i - 1] > std::numeric_limits<int>::max() - offsets[i - 1],
                         error_message);
    offsets[i] = offsets[i - 1] + counts[i - 1];
  }
  OpenSnLogicalErrorIf(counts.back() > std::numeric_limits<int>::max() - offsets.back(),
                       error_message);
  return offsets;
}

void
GatherAAHGlobalEdgeWeights(const std::vector<std::shared_ptr<AAH_SPDS>>& spds_list,
                           size_t batch_begin,
                           size_t batch_end)
{
  const int comm_size = opensn::mpi_comm.size();
  const int rank = opensn::mpi_comm.rank();
  const size_t batch_size = batch_end - batch_begin;
  const char* const error_message = "AAH sweep graph edge count exceeds the MPI count limit.";

  // The deterministic owner map also gives every rank its batch ownership count.
  std::vector<int> owner(batch_size);
  int owned_count = 0;
  for (size_t local_i = 0; local_i < batch_size; ++local_i)
  {
    owner[local_i] = GetSweepGraphOwner(batch_begin + local_i, spds_list.size());
    if (owner[local_i] == rank)
      ++owned_count;
  }

  // Compute each sparse local edge list once and use it to size the packed buffers.
  std::vector<std::vector<std::pair<int, double>>> local_edges(batch_size);
  std::vector<int> send_int_counts(comm_size, 0);
  std::vector<int> send_double_counts(comm_size, 0);
  for (size_t local_i = 0; local_i < batch_size; ++local_i)
  {
    auto& edges = local_edges[local_i];
    edges = spds_list[batch_begin + local_i]->ComputeLocalLocationEdgeWeights();
    const auto num_edges = edges.size();
    OpenSnLogicalErrorIf(num_edges > static_cast<size_t>(std::numeric_limits<int>::max()),
                         "Too many local AAH sweep graph edges.");
    auto& int_count = send_int_counts[owner[local_i]];
    OpenSnLogicalErrorIf(static_cast<size_t>(int_count) >
                           static_cast<size_t>(std::numeric_limits<int>::max()) - (2 + num_edges),
                         error_message);
    int_count += static_cast<int>(2 + num_edges);
    send_double_counts[owner[local_i]] += static_cast<int>(num_edges);
  }

  const auto send_int_offsets = BuildOffsets(send_int_counts, error_message);
  const auto send_double_offsets = BuildOffsets(send_double_counts, error_message);

  // Pack each edge list as an integer header and parallel destination/weight arrays.
  std::vector<int> send_int_buffer(static_cast<size_t>(send_int_offsets.back()) +
                                   static_cast<size_t>(send_int_counts.back()));
  std::vector<double> send_double_buffer(static_cast<size_t>(send_double_offsets.back()) +
                                         static_cast<size_t>(send_double_counts.back()));
  auto int_cursor = send_int_offsets;
  auto double_cursor = send_double_offsets;
  for (size_t local_i = 0; local_i < batch_size; ++local_i)
  {
    auto& edges = local_edges[local_i];
    auto& ic = int_cursor[owner[local_i]];
    auto& dc = double_cursor[owner[local_i]];
    send_int_buffer[ic++] = static_cast<int>(local_i);
    send_int_buffer[ic++] = static_cast<int>(edges.size());
    for (const auto& [to_loc, weight] : edges)
    {
      send_int_buffer[ic++] = to_loc;
      send_double_buffer[dc++] = weight;
    }
    std::vector<std::pair<int, double>>().swap(edges);
  }

  // Derive integer receive counts from the exchanged edge counts and known record count.
  std::vector<int> receive_double_counts(comm_size, 0);
  opensn::mpi_comm.all_to_all(send_double_counts, receive_double_counts);
  const auto receive_double_offsets = BuildOffsets(receive_double_counts, error_message);

  std::vector<int> receive_int_counts(comm_size);
  for (int source = 0; source < comm_size; ++source)
    receive_int_counts[source] = 2 * owned_count + receive_double_counts[source];
  const auto receive_int_offsets = BuildOffsets(receive_int_counts, error_message);

  std::vector<int> receive_int_buffer;
  opensn::mpi_comm.all_to_all(send_int_buffer,
                              send_int_counts,
                              send_int_offsets,
                              receive_int_buffer,
                              receive_int_counts,
                              receive_int_offsets);
  std::vector<int>().swap(send_int_buffer);

  std::vector<double> receive_double_buffer;
  opensn::mpi_comm.all_to_all(send_double_buffer,
                              send_double_counts,
                              send_double_offsets,
                              receive_double_buffer,
                              receive_double_counts,
                              receive_double_offsets);
  std::vector<double>().swap(send_double_buffer);

  // Unpack, per source rank, into per-SPDS edge lists.
  std::vector<std::vector<AAH_SPDS::GlobalSweepEdge>> global_edges(batch_size);
  for (int source = 0; source < comm_size; ++source)
  {
    auto int_offset = static_cast<size_t>(receive_int_offsets[source]);
    const size_t int_end = int_offset + static_cast<size_t>(receive_int_counts[source]);
    auto double_offset = static_cast<size_t>(receive_double_offsets[source]);
    const size_t double_end = double_offset + static_cast<size_t>(receive_double_counts[source]);
    while (int_offset < int_end)
    {
      OpenSnLogicalErrorIf(int_end - int_offset < 2, "Malformed AAH sweep graph edge record.");
      const int local_i = receive_int_buffer[int_offset++];
      const int num_edges = receive_int_buffer[int_offset++];
      OpenSnLogicalErrorIf(
        local_i < 0 or std::cmp_greater_equal(local_i, batch_size) or num_edges < 0 or
          static_cast<size_t>(num_edges) > int_end - int_offset or double_offset > double_end or
          static_cast<size_t>(num_edges) > double_end - double_offset,
        "Malformed AAH sweep graph edge record.");
      auto& edges = global_edges[static_cast<size_t>(local_i)];
      edges.reserve(edges.size() + static_cast<size_t>(num_edges));
      for (int k = 0; k < num_edges; ++k)
        edges.push_back(
          {source, receive_int_buffer[int_offset++], receive_double_buffer[double_offset++]});
    }
    OpenSnLogicalErrorIf(double_offset != double_end, "Malformed AAH sweep graph edge record.");
  }

  for (size_t local_i = 0; local_i < batch_size; ++local_i)
    if (owner[local_i] == rank)
      spds_list[batch_begin + local_i]->SetGlobalEdges(std::move(global_edges[local_i]));
}

void
DistributeAAHGlobalSweepMetadata(
  const std::vector<std::shared_ptr<AAH_SPDS>>& spds_list,
  size_t batch_begin,
  size_t batch_end,
  const std::vector<std::optional<AAH_SPDS::GlobalSweepMetadata>>& metadata)
{
  const int comm_size = opensn::mpi_comm.size();
  std::vector<int> send_counts(comm_size, 0);
  std::vector<int> send_buffer;

  for (size_t i = batch_begin; i < batch_end; ++i)
  {
    const auto& entry = metadata[i - batch_begin];
    if (not entry.has_value())
      continue;
    const auto& graph_metadata = *entry;
    OpenSnLogicalErrorIf(
      graph_metadata.location_depths.size() != static_cast<size_t>(comm_size) or
        graph_metadata.delayed_dependencies.size() != static_cast<size_t>(comm_size) or
        graph_metadata.delayed_successors.size() != static_cast<size_t>(comm_size),
      "Invalid AAH sweep graph metadata size.");

    for (int r = 0; r < comm_size; ++r)
    {
      // Four words per header before the variable-length dependency and successor lists.
      constexpr std::size_t metadata_header_words = 4;
      const size_t record_size = metadata_header_words +
                                 graph_metadata.delayed_dependencies[r].size() +
                                 graph_metadata.delayed_successors[r].size();
      OpenSnLogicalErrorIf(record_size > static_cast<size_t>(std::numeric_limits<int>::max()) or
                             static_cast<size_t>(send_counts[r]) >
                               static_cast<size_t>(std::numeric_limits<int>::max()) - record_size,
                           "AAH sweep metadata exceeds the MPI count limit.");
      send_counts[r] += static_cast<int>(record_size);
    }
  }

  const auto send_offsets =
    BuildOffsets(send_counts, "AAH sweep metadata exceeds the MPI count limit.");
  send_buffer.resize(static_cast<size_t>(send_offsets.back()) +
                     static_cast<size_t>(send_counts.back()));

  // Pack only locally owned metadata, preserving one contiguous region per destination.
  auto cursor = send_offsets;
  for (size_t i = batch_begin; i < batch_end; ++i)
  {
    const auto& entry = metadata[i - batch_begin];
    if (not entry.has_value())
      continue;
    const auto& graph_metadata = *entry;
    for (int r = 0; r < comm_size; ++r)
    {
      const auto& dependencies = graph_metadata.delayed_dependencies[r];
      const auto& successors = graph_metadata.delayed_successors[r];
      auto& c = cursor[r];
      send_buffer[c++] = static_cast<int>(i - batch_begin);
      send_buffer[c++] = graph_metadata.location_depths[r];
      send_buffer[c++] = static_cast<int>(dependencies.size());
      send_buffer[c++] = static_cast<int>(successors.size());
      for (const int dep : dependencies)
        send_buffer[c++] = dep;
      for (const int succ : successors)
        send_buffer[c++] = succ;
    }
  }

  std::vector<int> receive_counts(comm_size, 0);
  opensn::mpi_comm.all_to_all(send_counts, receive_counts);

  const auto receive_offsets =
    BuildOffsets(receive_counts, "AAH sweep metadata exceeds the MPI count limit.");
  std::vector<int> receive_buffer;
  opensn::mpi_comm.all_to_all(
    send_buffer, send_counts, send_offsets, receive_buffer, receive_counts, receive_offsets);

  std::vector<bool> received(batch_end - batch_begin, false);
  for (int source = 0; source < comm_size; ++source)
  {
    size_t offset = receive_offsets[source];
    const size_t end = offset + receive_counts[source];
    while (offset < end)
    {
      OpenSnLogicalErrorIf(end - offset < 4, "Malformed AAH sweep metadata record.");
      const int batch_offset = receive_buffer[offset++];
      const int location_depth = receive_buffer[offset++];
      const int num_dependencies = receive_buffer[offset++];
      const int num_successors = receive_buffer[offset++];
      OpenSnLogicalErrorIf(batch_offset < 0 or
                             static_cast<size_t>(batch_offset) >= received.size() or
                             received[batch_offset] or num_dependencies < 0 or num_successors < 0 or
                             static_cast<size_t>(num_dependencies) > end - offset or
                             static_cast<size_t>(num_successors) >
                               end - offset - static_cast<size_t>(num_dependencies),
                           "Malformed AAH sweep metadata record.");

      const auto record_begin =
        receive_buffer.begin() + static_cast<std::vector<int>::difference_type>(offset);
      const auto dependency_end = record_begin + num_dependencies;
      const auto successor_end = dependency_end + num_successors;
      spds_list[batch_begin + batch_offset]->SetGlobalSweepMetadata(
        location_depth, {record_begin, dependency_end}, {dependency_end, successor_end});
      received[batch_offset] = true;
      offset += static_cast<size_t>(num_dependencies) + num_successors;
    }
  }
  OpenSnLogicalErrorIf(std::find(received.begin(), received.end(), false) != received.end(),
                       "Missing AAH sweep metadata record.");
}

void
BuildAAHGlobalSweepGraph(SweepRuntime& runtime)
{
  const auto spds_list = GetAAHSPDSList(runtime);
  const auto local_count = spds_list.size();
  const auto size_max = std::numeric_limits<size_t>::max();
  const std::array<size_t, 2> local_bounds = {local_count, size_max - local_count};
  std::array<size_t, 2> global_bounds{};
  opensn::mpi_comm.all_reduce(local_bounds.data(),
                              static_cast<int>(local_bounds.size()),
                              global_bounds.data(),
                              mpi::op::max<size_t>());
  OpenSnLogicalErrorIf(global_bounds[0] != size_max - global_bounds[1],
                       "AAH SPDS count differs across MPI ranks.");

  const auto batch_size = static_cast<size_t>(opensn::mpi_comm.size());
  for (size_t batch_begin = 0; batch_begin < spds_list.size(); batch_begin += batch_size)
  {
    const size_t batch_end = std::min(batch_begin + batch_size, spds_list.size());
    RunSweepCollectiveSequence(
      [&] { GatherAAHGlobalEdgeWeights(spds_list, batch_begin, batch_end); }, "AAH setup");

    std::vector<std::optional<AAH_SPDS::GlobalSweepMetadata>> metadata;
    RunSweepSetupCollectively(
      [&]
      {
        metadata.resize(batch_end - batch_begin);
        for (size_t i = batch_begin; i < batch_end; ++i)
          if (opensn::mpi_comm.rank() == GetSweepGraphOwner(i, spds_list.size()))
            metadata[i - batch_begin] = spds_list[i]->BuildGlobalSweepMetadata();
      },
      "AAH");

    RunSweepCollectiveSequence(
      [&] { DistributeAAHGlobalSweepMetadata(spds_list, batch_begin, batch_end, metadata); },
      "AAH setup");
  }
}

void
CheckCBCNoLagCellGraphs(const SweepRuntime& runtime, std::size_t max_threads)
{
  if (mpi_comm.size() == 1)
    return;

  std::vector<std::shared_ptr<CBC_SPDS>> spds_list;
  std::vector<std::uint64_t> forward, reverse;
  std::vector<int> check;
  RunSweepSetupCollectively(
    [&]
    {
      spds_list = GetCBCSPDSList(runtime);
      std::erase_if(spds_list, [](const auto& spds) { return spds->AllowCycles(); });
      check.resize(spds_list.size());
      for (const auto& spds : spds_list)
      {
        forward.push_back(spds->GetOrientationHash());
        reverse.push_back(spds->GetReverseOrientationHash());
      }
    },
    "CBC");
  if (spds_list.empty())
    return;

  // Matching signatures on one partition cannot establish global equality or reversal.
  const auto count = static_cast<int>(spds_list.size());
  mpi_comm.all_reduce(count, forward.data(), mpi::op::sum<std::uint64_t>());
  mpi_comm.all_reduce(count, reverse.data(), mpi::op::sum<std::uint64_t>());
  RunSweepSetupCollectively(
    [&]
    {
      std::map<std::uint64_t, std::pair<std::size_t, bool>> known;
      std::vector<std::pair<std::size_t, bool>> candidates;
      for (std::size_t i = 0; i < spds_list.size(); ++i)
      {
        const auto [it, first] = known.try_emplace(forward[i], i, false);
        candidates.push_back(it->second);
        if (first)
          known.try_emplace(reverse[i], i, true);
      }
      ParallelFor(spds_list.size(),
                  SetupThreadCount(max_threads, spds_list.size()),
                  [&](std::size_t i)
                  {
                    const auto [representative, reversed] = candidates[i];
                    const auto faces = spds_list[i]->GetCellFaceOrientations().GetAll();
                    const auto previous =
                      spds_list[representative]->GetCellFaceOrientations().GetAll();
                    check[i] =
                      representative == i or
                      not(reversed ? std::ranges::equal(faces, previous, {}, CBC_SPDS::ReverseFace)
                                   : std::ranges::equal(faces, previous));
                  });
    },
    "CBC");
  mpi_comm.all_reduce(count, check.data(), mpi::op::max<int>());

  std::vector<std::shared_ptr<CBC_SPDS>> orderings;
  std::vector<int> owners;
  RunSweepSetupCollectively(
    [&]
    {
      for (std::size_t i = 0; i < spds_list.size(); ++i)
        if (check[i])
          orderings.push_back(spds_list[i]);
      for (std::size_t i = 0; i < orderings.size(); ++i)
        owners.push_back(GetSweepGraphOwner(i, orderings.size()));
    },
    "CBC");

  const auto failed = CBC_SPDS::FindFirstCyclicOrdering(orderings, owners, max_threads);
  if (not failed)
    return;

  const auto& spds = orderings[failed->index];
  RunSweepSetupCollectively(
    [&]
    {
      OpenSnLogicalError("CBC ordering " + std::to_string(spds->GetId()) +
                         ": global cell dependency cycle, lowest remaining global cell ID " +
                         std::to_string(failed->lowest_remaining_cell) +
                         " across ranks. Set allow_cycles=True.");
    },
    "CBC");
}

void
BuildCBCGlobalSweepGraph(const SweepRuntime& runtime,
                         const SPDSFaceNeighborInfoVec& neighbors,
                         std::size_t num_setup_threads)
{
  std::vector<std::shared_ptr<CBC_SPDS>> orderings;
  std::vector<int> owners;
  RunSweepSetupCollectively(
    [&]
    {
      orderings = GetCBCSPDSList(runtime);
      std::erase_if(orderings, [](const auto& spds) { return not spds->AllowCycles(); });
      owners.reserve(orderings.size());
      for (std::size_t i = 0; i < orderings.size(); ++i)
        owners.push_back(GetSweepGraphOwner(i, orderings.size()));
    },
    "CBC");
  CBC_SPDS::BreakCycles(orderings, neighbors, owners, num_setup_threads);
}

void
BuildAAHCPUFludsCommonData(SweepRuntime& runtime,
                           const std::shared_ptr<Mesh>& grid,
                           const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                           std::size_t max_threads)
{
  struct WorkItem
  {
    std::shared_ptr<AngularQuadrature> quadrature;
    std::shared_ptr<SPDS> spds;
  };
  std::vector<WorkItem> work;
  for (const auto& quadrature : runtime.quadrature_order)
  {
    const auto& spds_list = runtime.quadrature_spds_map.at(quadrature);
    for (const auto& spds : spds_list)
      work.push_back({quadrature, spds});
  }
  if (work.empty())
    return;

  const auto grid_face_histogram = grid->MakeGridFaceHistogram();
  const auto nthreads = SetupThreadCount(max_threads, work.size());
  log.Log() << "FLUDS construction: " << work.size() << " angles (" << nthreads << " thread(s))";
  std::vector<std::unique_ptr<AAH_FLUDSCommonData>> result(work.size());
  ParallelFor(work.size(),
              nthreads,
              [&](size_t i)
              {
                result[i] = AAH_FLUDSCommonData::MakeAlpha(
                  grid_nodal_mappings, *work[i].spds, *grid_face_histogram);
              });

  // Inter-rank face exchange must retain identical ordering on every rank.
  for (size_t i = 0; i < work.size(); ++i)
    result[i]->FinalizeBeta(*work[i].spds);
  for (size_t i = 0; i < work.size(); ++i)
    runtime.quadrature_fluds_commondata_map[work[i].quadrature].push_back(std::move(result[i]));
  log.Log() << "FLUDS construction done";
}

void
BuildCBCCPUFludsCommonData(SweepRuntime& runtime,
                           const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                           std::size_t max_threads)
{
  struct WorkItem
  {
    std::shared_ptr<AngularQuadrature> quadrature;
    std::shared_ptr<CBC_SPDS> spds;
  };
  std::vector<WorkItem> work;
  std::vector<std::unique_ptr<CBC_FLUDSCommonData>> result;
  RunSweepSetupCollectively(
    [&]
    {
      for (const auto& quadrature : runtime.quadrature_order)
      {
        const auto& spds_list = runtime.quadrature_spds_map.at(quadrature);
        runtime.quadrature_fluds_commondata_map[quadrature].reserve(spds_list.size());
        for (const auto& spds : spds_list)
          work.push_back({quadrature, std::static_pointer_cast<CBC_SPDS>(spds)});
      }
      if (work.empty())
        return;

      std::ranges::sort(work, {}, [](const WorkItem& item) { return item.spds->GetId(); });
      result.resize(work.size());
      std::vector<const CBC_SPDS*> orderings;
      orderings.reserve(work.size());
      for (const auto& item : work)
        orderings.push_back(item.spds.get());
      const auto leaders = detail::FindCBCReversedOrderings(orderings);
      std::vector<std::vector<std::size_t>> groups;
      std::vector<std::size_t> group_of(work.size());
      for (std::size_t i = 0; i < work.size(); ++i)
        if (leaders[i] == i)
        {
          group_of[i] = groups.size();
          groups.push_back({i});
        }
        else
          groups[group_of[leaders[i]]].push_back(i);
      const auto nthreads = SetupThreadCount(max_threads, groups.size());
      log.Log() << "FLUDS construction: " << work.size() << " angles (" << nthreads
                << " thread(s))";
      ParallelFor(
        groups.size(),
        nthreads,
        [&](size_t j)
        {
          const auto leader = groups[j].front();
          for (const auto i : groups[j])
            result[i] = CBC_FLUDSCommonData::MakeAlpha(
              *work[i].spds, grid_nodal_mappings, i == leader ? nullptr : result[leader].get());
        });
    },
    "CBC");
  for (auto& fluds : result)
    fluds->FinalizeBeta();
  for (size_t i = 0; i < work.size(); ++i)
    runtime.quadrature_fluds_commondata_map.at(work[i].quadrature).push_back(std::move(result[i]));
  log.Log() << "FLUDS construction done";
}

std::vector<std::uint64_t>
BuildCBCOrderingDescriptor(
  const SweepRuntime& runtime,
  const std::vector<LBSGroupset>& groupsets,
  const std::map<std::shared_ptr<AngularQuadrature>, bool>& allow_cycles,
  const std::map<std::shared_ptr<AngularQuadrature>, AngleAggregationType>& aggregation_map,
  GeometryType geometry_type,
  bool use_gpus)
{
  std::vector<std::uint64_t> descriptor;
  descriptor.push_back(static_cast<std::uint64_t>(geometry_type));
  descriptor.push_back(use_gpus);
  descriptor.push_back(groupsets.size());
  for (const auto& groupset : groupsets)
  {
    const auto quadrature = std::ranges::find(runtime.quadrature_order, groupset.quadrature);
    descriptor.push_back(groupset.first_group);
    descriptor.push_back(groupset.last_group);
    descriptor.push_back(std::distance(runtime.quadrature_order.begin(), quadrature));
  }
  const auto append_omega = [&](const Vector3& omega)
  {
    descriptor.push_back(std::bit_cast<std::uint64_t>(omega.x));
    descriptor.push_back(std::bit_cast<std::uint64_t>(omega.y));
    descriptor.push_back(std::bit_cast<std::uint64_t>(omega.z));
  };
  descriptor.push_back(runtime.quadrature_order.size());
  for (const auto& quadrature : runtime.quadrature_order)
  {
    const auto agg_type = aggregation_map.at(quadrature);
    descriptor.push_back(allow_cycles.at(quadrature));
    descriptor.push_back(static_cast<std::uint64_t>(agg_type));
    const auto& groupings = runtime.quadrature_unq_so_grouping_map.at(quadrature).first;
    descriptor.push_back(groupings.size());
    for (const auto& grouping : groupings)
    {
      if (agg_type != AngleAggregationType::SINGLE)
        append_omega(detail::SweepOrderingOmega(*quadrature, grouping, agg_type));
      descriptor.push_back(grouping.size());
      for (const auto direction : grouping)
      {
        descriptor.push_back(direction);
        append_omega(quadrature->GetOmega(direction));
      }
    }
  }
  return descriptor;
}

} // namespace

SweepRuntime
BuildSweepRuntime(const std::string& problem_name,
                  const std::vector<LBSGroupset>& groupsets,
                  const std::shared_ptr<Mesh>& grid,
                  const std::string& sweep_type,
                  bool use_gpus,
                  int max_mpi_message_size,
                  unsigned int gpu_cbc_sweep_workers,
                  const SpatialDiscretization& discretization,
                  const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                  std::size_t num_setup_threads)
{
  SweepRuntime runtime;
  std::map<std::shared_ptr<AngularQuadrature>, bool> quadrature_allow_cycles_map;
  std::map<std::shared_ptr<AngularQuadrature>, AngleAggregationType> quadrature_aggregation_map;

  const auto geometry_type = grid->GetGeometryType();
  std::shared_ptr<const SPDSFaceNeighborInfoVec> face_neighbor_info;
  const auto build_ordering_groups_and_neighbors = [&]
  {
    BuildSweepOrderingGroups(runtime,
                             problem_name,
                             groupsets,
                             grid,
                             geometry_type,
                             quadrature_allow_cycles_map,
                             quadrature_aggregation_map);
    face_neighbor_info =
      std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  };
  if (sweep_type == "CBC")
    RunSweepSetupCollectively(build_ordering_groups_and_neighbors, "CBC");
  else
    build_ordering_groups_and_neighbors();

  if (sweep_type == "AAH")
  {
    RunSweepSetupCollectively(
      [&]
      {
        BuildAAHSPDS(runtime,
                     grid,
                     *face_neighbor_info,
                     quadrature_allow_cycles_map,
                     quadrature_aggregation_map,
                     use_gpus,
                     num_setup_threads);
      },
      "AAH");
    BuildAAHGlobalSweepGraph(runtime);
  }
  else if (sweep_type == "CBC")
  {
    // Compare the direction lists and setup settings before any direction-count exchange.
    std::vector<std::uint64_t> descriptor;
    RunSweepSetupCollectively(
      [&]
      {
        descriptor = BuildCBCOrderingDescriptor(runtime,
                                                groupsets,
                                                quadrature_allow_cycles_map,
                                                quadrature_aggregation_map,
                                                geometry_type,
                                                use_gpus);
        if (use_gpus)
        {
          descriptor.push_back(static_cast<std::uint64_t>(max_mpi_message_size));
          descriptor.push_back(gpu_cbc_sweep_workers);
        }
      },
      "CBC");
    CBC_SPDS::CheckOrderingAgreement(descriptor);
    if (MapGeometryTypeToCoordSys(geometry_type) == CoordinateSystemType::CARTESIAN)
      for (const auto& quadrature : runtime.quadrature_order)
      {
        auto& grouping = runtime.quadrature_unq_so_grouping_map.at(quadrature);
        if (quadrature_aggregation_map.at(quadrature) != AngleAggregationType::SINGLE or
            grouping.first.size() < 2)
          continue;
        auto groups = detail::GroupCBCDirectionsByFaceOrientations(
          *grid, *face_neighbor_info, quadrature->GetOmegas(), num_setup_threads);
        RunSweepSetupCollectively(
          [&grouping, &groups]
          {
            grouping.second = BuildDirectionToSweepOrderingMap(groups);
            grouping.first = std::move(groups);
          },
          "CBC");
      }

    RunSweepSetupCollectively(
      [&]
      {
        BuildCBCSPDS(runtime,
                     grid,
                     face_neighbor_info,
                     quadrature_allow_cycles_map,
                     quadrature_aggregation_map,
                     use_gpus,
                     num_setup_threads);
      },
      "CBC");
    CheckCBCNoLagCellGraphs(runtime, num_setup_threads);
    BuildCBCGlobalSweepGraph(runtime, *face_neighbor_info, num_setup_threads);
  }
  else
    OpenSnInvalidArgument("Unsupported sweep type \"" + sweep_type + "\"");

  opensn::mpi_comm.barrier();

  if (not use_gpus)
  {
    if (sweep_type == "AAH")
      BuildAAHCPUFludsCommonData(runtime, grid, grid_nodal_mappings, num_setup_threads);
    else if (sweep_type == "CBC")
      BuildCBCCPUFludsCommonData(runtime, grid_nodal_mappings, num_setup_threads);
  }
  else
  {
    if (sweep_type == "AAH")
      detail::BuildAAHGPUFludsCommonData(
        runtime, discretization, grid_nodal_mappings, num_setup_threads);
    else if (sweep_type == "CBC")
      RunSweepSetupCollectively(
        [&]
        {
          detail::BuildCBCGPUFludsCommonData(
            runtime, discretization, grid_nodal_mappings, *face_neighbor_info, num_setup_threads);
        },
        "CBC");
  }

  return runtime;
}

} // namespace opensn
