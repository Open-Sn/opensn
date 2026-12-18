// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_batch_slot.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/fused_main.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/view/inline_macro.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/view/mesh_view.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/view/quadrature_view.h"
#include "caribou/main.hpp"
#include <array>
#include <cstddef>
#include <cstdint>

namespace crb = caribou;

namespace opensn::gpu_kernel
{

// NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

/**
 * Layout of the CSDA data of a groupset on the device (Arguments::csda_data). Each block of the
 * total cross-section carrier, in the carrier's order, has num_values arrays of one value per
 * group of the groupset: value q of group g of block b is at (b * num_values + q) * G + g, with G
 * the number of groups of the groupset.
 */
struct CSDADeviceData
{
  /// Stopping power of the group, or 0 where the block's material does not slow the group down.
  static constexpr std::uint32_t stopping_power = 0;
  /// Energy width of the group, or 1 where the block's material does not slow the group down.
  static constexpr std::uint32_t energy_width = 1;
  /// Kind of the group: neutral, charged, or charged_with_inflow.
  static constexpr std::uint32_t kind = 2;
  /// Number of arrays per block.
  static constexpr std::uint32_t num_values = 3;

  /// A group that is neutral in every material. It has no energy slope.
  static constexpr double neutral = 0.0;
  /// A group that is charged in some material, without slowing down from the previous group here.
  static constexpr double charged = 1.0;
  /// A charged group that the block's material slows the previous group down into.
  static constexpr double charged_with_inflow = 2.0;
};

/**
 * Sweep a contiguous range of groups for one cell and direction, in group order.
 * A neutral group is solved as solver.h Sweep solves it. A charged group solves the coupled
 * system of its nodal angular fluxes and its cellwise energy slope, which the slowing down from
 * the previous group sources. This matches SolveCSDALocalSystem of the host chunk
 * AAHCSDASweepChunk.
 *
 * \tparam ndofs Cell DOF count.
 * \param args Arguments of the angle set.
 * \param cell Cell to sweep.
 * \param direction Direction to sweep.
 * \param cell_edge_data Node indexes of the cell's face nodes.
 * \param cell_local_idx Local index of the cell.
 * \param angle_idx Index of the direction in the angle set.
 * \param num_moments Number of flux moments.
 * \param begin First group in the tile, relative to the groupset.
 * \param end One past the last group in the tile.
 * \param angular Optional directional source workspace, overwritten with nodal angular flux.
 * \param state Nodal flux and slope carried between tiles, null for a full groupset.
 */
template <std::size_t ndofs>
__CRB_DEVICE_FUNC__ void
CSDASweep(const Arguments<SweepKind::AAH>& args,
          CellView& cell,
          DirectionView& direction,
          const std::uint64_t* cell_edge_data,
          const std::uint32_t& cell_local_idx,
          const unsigned int& angle_idx,
          const std::uint32_t& num_moments,
          std::uint32_t begin,
          std::uint32_t end,
          double* state,
          double* angular)
{
  constexpr SweepKind k = SweepKind::AAH;
  constexpr std::size_t next = ndofs + 1;
  const std::uint32_t num_groups = args.groupset_size;

  // Integrals of the basis functions, which are the row sums of the mass matrix, and the volume.
  const std::array<double, 4>* GM = reinterpret_cast<const std::array<double, 4>*>(cell.GM_data);
  double v[ndofs];
  double volume = 0.0;
  _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
  {
    v[i] = 0.0;
    _Pragma("unroll") for (std::uint32_t j = 0; j < ndofs; ++j) v[i] += GM[i * ndofs + j][3];
    volume += v[i];
  }

  // CSDA data of the cell's block.
  const std::uint64_t block =
    static_cast<std::uint64_t>(cell.total_xs - args.total_xs_base) / (2 * args.xs_num_groups);
  const double* csda = args.csda_data + block * CSDADeviceData::num_values * num_groups;
  const double* stopping_power = csda + CSDADeviceData::stopping_power * num_groups;
  const double* energy_width = csda + CSDADeviceData::energy_width * num_groups;
  const double* kind = csda + CSDADeviceData::kind * num_groups;

  // Outflow of the cellwise slope through the outgoing faces. It is the same for every group.
  double slope_stream_coeff = 0.0;
  {
    std::uint32_t face_node_counter = 0;
    for (std::uint32_t f = 0; f < cell.num_faces; ++f)
    {
      FaceView face;
      cell.GetFaceView(face, f);
      AAHD_NodeIndex idx(cell_edge_data[face_node_counter]);
      if (not idx.IsUndefined() and idx.IsOutgoing())
      {
        const double mu = direction.omega[0] * face.normal[0] +
                          direction.omega[1] * face.normal[1] + direction.omega[2] * face.normal[2];
        double area = 0.0;
        for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
          area += face.IntS_shapeI_data[fi];
        slope_stream_coeff += mu * area;
      }
      face_node_counter += face.num_face_nodes;
    }
  }

  // Solution of the previous group, which slows down into the next one.
  double psi_up[ndofs];
  double psi_e_up = begin == 0 ? 0.0 : state[ndofs];
  _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i) psi_up[i] =
    begin == 0 ? 0.0 : state[i];

  for (std::uint32_t g = begin; g < end; ++g)
  {
    const unsigned int group_idx = g;
    const unsigned int angle_group_idx = angle_idx * num_groups + g;

    // The system of the nodal angular fluxes, as without CSDA.
    Buffer<ndofs> buffer;
    ComputeGMS<ndofs, k, false>(buffer.A(),
                                buffer.b(),
                                buffer.s(),
                                cell,
                                direction,
                                angle_group_idx,
                                group_idx,
                                num_moments,
                                args,
                                angular);
    ComputeSurfaceIntegral<ndofs, k>(
      buffer.A(), buffer.b(), cell, direction, cell_edge_data, angle_group_idx, group_idx, args);

    double psi_e = 0.0;
    if (kind[g] == CSDADeviceData::neutral)
      GaussianElimination<ndofs>(buffer.A(), buffer.b());
    else
    {
      // Even in a void, a charged group advects its incoming energy slope. With zero stopping
      // power the slope equation is pure spatial transport.
      const double sigma_t = cell.total_xs[args.groupset_start + g];
      const double S = stopping_power[g];
      const double dE = energy_width[g];
      const bool has_inflow = g > 0 and kind[g] == CSDADeviceData::charged_with_inflow;
      const double S_up = has_inflow ? stopping_power[g - 1] : 0.0;
      const double dE_up = has_inflow ? energy_width[g - 1] : 1.0;

      double A_ext[next * next];
      double b_ext[next];
      const double* A = buffer.A();
      const double* b = buffer.b();
      double sum_v_psi_up = 0.0;
      _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
      {
        double sum_M_psi_up = 0.0;
        _Pragma("unroll") for (std::uint32_t j = 0; j < ndofs; ++j)
        {
          const double M_ij = GM[i * ndofs + j][3];
          A_ext[i * next + j] = A[i * ndofs + j] + M_ij * (S / dE);
          sum_M_psi_up += M_ij * psi_up[j];
        }
        A_ext[i * next + ndofs] = -S * v[i];
        b_ext[i] = b[i] + ((S_up / dE_up) * sum_M_psi_up - S_up * v[i] * psi_e_up);
        sum_v_psi_up += v[i] * psi_up[i];
      }

      // Inflow of the slope through the incoming faces, from the upwind cells.
      double slope_rhs_stream = 0.0;
      {
        std::uint32_t face_node_counter = 0;
        for (std::uint32_t f = 0; f < cell.num_faces; ++f)
        {
          FaceView face;
          cell.GetFaceView(face, f);
          AAHD_NodeIndex idx(cell_edge_data[face_node_counter]);
          if (not idx.IsUndefined() and not idx.IsOutgoing())
          {
            const double* upwind_psi_e = args.flud_data.GetIncomingSlopePointer(
              idx, angle_group_idx, args.boundary, args.boundary_slope_offset);
            if (upwind_psi_e != nullptr)
            {
              const double mu = direction.omega[0] * face.normal[0] +
                                direction.omega[1] * face.normal[1] +
                                direction.omega[2] * face.normal[2];
              double area = 0.0;
              for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
                area += face.IntS_shapeI_data[fi];
              slope_rhs_stream += -mu * area * (*upwind_psi_e);
            }
          }
          face_node_counter += face.num_face_nodes;
        }
      }

      const double coeff_row = 3.0 * S / (dE * dE);
      _Pragma("unroll") for (std::uint32_t j = 0; j < ndofs; ++j) A_ext[ndofs * next + j] =
        v[j] * coeff_row;
      A_ext[ndofs * next + ndofs] = slope_stream_coeff + sigma_t * volume + 3.0 * S * volume / dE;
      b_ext[ndofs] =
        slope_rhs_stream + (3.0 / dE) * S_up * ((1.0 / dE_up) * sum_v_psi_up - psi_e_up * volume);

      GaussianElimination<next>(A_ext, b_ext);

      _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i) buffer.b()[i] = b_ext[i];
      psi_e = b_ext[ndofs];
    }

    // Save the result of the group.
    const double* psi = buffer.b();
    WritePsiToFludsAndOutflow<ndofs, k>(
      psi, cell, direction, cell_edge_data, angle_group_idx, group_idx, args);
    // The slope goes downwind with the angular flux. A neutral group stores a zero slope, so that
    // no slope storage is left unset.
    {
      std::uint32_t face_node_counter = 0;
      for (std::uint32_t f = 0; f < cell.num_faces; ++f)
      {
        FaceView face;
        cell.GetFaceView(face, f);
        AAHD_NodeIndex idx(cell_edge_data[face_node_counter]);
        if (not idx.IsUndefined() and idx.IsOutgoing() and
            not(idx.IsBoundary() and not idx.IsReflecting()))
        {
          for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
          {
            AAHD_NodeIndex node_index(cell_edge_data[face_node_counter + fi]);
            *args.flud_data.GetOutgoingSlopePointer(
              node_index, angle_group_idx, args.boundary, args.boundary_slope_offset) = psi_e;
          }
        }
        face_node_counter += face.num_face_nodes;
      }
    }
    AccumulateOrStoreFlux<ndofs, k>(psi, cell, direction, group_idx, num_moments, args, angular);
    crb::atomic_add(args.phi_e + static_cast<std::uint64_t>(cell_local_idx) * num_groups + g,
                    direction.d2m[0] * psi_e);
    if (args.saved_psi != nullptr)
      SaveAngularFlux<ndofs, k, false>(psi, cell, angle_group_idx, args);

    _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i) psi_up[i] = psi[i];
    psi_e_up = psi_e;
  }

  if (end < num_groups)
  {
    _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i) state[i] = psi_up[i];
    state[ndofs] = psi_e_up;
  }
}

/// Long four-node sweeps expose more independent work with a single group per tile.
/// Use pairs on short sweeps and eight-node cells to reuse the cell geometry.
OPENSN_INLINE_HOST_DEV std::uint32_t
CSDATileSize(std::uint32_t ndofs, std::uint32_t groups)
{
  return ndofs == 4 and groups >= 16 ? 1U : 2U;
}

/**
 * Sweep one cell and direction of an angle set (see CSDASweep).
 *
 * \tparam fixed_ndofs Single compiled cell DOF count, or 0 for all counts (see DispatchCellDOFs).
 * \param args Arguments of the angle set.
 * \param cell_local_idx Local index of the cell.
 * \param angle_idx Index of the direction in the angle set.
 * \param begin First group of the tile.
 * \param angular Optional directional workspace for all nodes of this direction.
 * \param state Flux and slope carried between tiles, null to sweep the entire groupset.
 */
template <std::uint32_t fixed_ndofs>
__CRB_DEVICE_FUNC__ void
CSDASweepCell(const Arguments<SweepKind::AAH>& args,
              const std::uint32_t cell_local_idx,
              const unsigned int angle_idx,
              std::uint32_t begin = 0,
              double* state = nullptr,
              double* angular = nullptr)
{
  CellView cell;
  MeshView(args.mesh_data).GetCellView(cell, cell_local_idx);
  if (cell.num_nodes == 0)
    return;
  auto [cell_edge_data, _] = GetCellDataIndex(args.flud_index, cell_local_idx);
  std::uint32_t num_moments;
  DirectionView direction;
  {
    QuadratureView quadrature(args.quad_data);
    num_moments = quadrature.num_moments;
    quadrature.GetDirectionView(direction, args.directions[angle_idx]);
  }
  if (angular != nullptr)
    angular += (cell.phi_node_moment_offset / num_moments) * args.groupset_size;
  const auto tile = CSDATileSize(fixed_ndofs, args.groupset_size);
  const auto end =
    state != nullptr and args.groupset_size - begin > tile ? begin + tile : args.groupset_size;
  auto sweep = [&](auto dof_c)
  {
    CSDASweep<decltype(dof_c)::value>(args,
                                      cell,
                                      direction,
                                      cell_edge_data,
                                      cell_local_idx,
                                      angle_idx,
                                      num_moments,
                                      begin,
                                      end,
                                      state,
                                      angular);
  };
  DispatchCellDOFs<fixed_ndofs>(cell.num_nodes, sweep);
}

/**
 * Sweep one level of an angle set of a CSDA problem, with one thread per cell and direction.
 * A thread solves every group of the groupset in order, because each charged group needs the
 * solution of the previous one.
 */
template <std::uint32_t fixed_ndofs = 0>
__CRB_GLOBAL_FUNC__ void
CSDASweepKernel(crb::Index index,
                Arguments<SweepKind::AAH> args,
                const std::uint32_t* cells_to_sweep,
                unsigned int num_cells)
{
  unsigned int cell_idx = index.get_global_id<1>();
  unsigned int angle_idx = index.get_global_id<0>();
  if (cell_idx >= num_cells || angle_idx >= args.angleset_size)
    return;
  CSDASweepCell<fixed_ndofs>(args, cells_to_sweep[cell_idx], angle_idx);
}

/**
 * Sweep the current level of every batch slot of a CSDA problem, with one thread per cell and
 * direction (see AAHDFusedSweepKernel and CSDASweepKernel).
 *
 * \tparam fixed_ndofs Single compiled cell DOF count, or 0 for all counts (see DispatchCellDOFs).
 * \param shared_args Launch data shared by every angle set of the launch.
 * \param batch_slots Batch slots of the launch, one per grid-z slice.
 * \param linear_mapping If true, x enumerates the slot's (cell, direction) pairs cell by cell.
 *        If false, x is the direction and y is the cell.
 */
template <std::uint32_t fixed_ndofs>
__CRB_GLOBAL_FUNC__ void
AAHDFusedCSDASweepKernel(crb::Index index,
                         Arguments<SweepKind::AAH> shared_args,
                         const AAHD_BatchSlot* batch_slots,
                         bool linear_mapping)
{
  unsigned int slot_idx = index.get_group<2>();
  unsigned int x_idx = index.get_global_id<0>();
  unsigned int y_idx = index.get_global_id<1>();
  const AAHD_BatchSlot& slot = batch_slots[slot_idx];
  const unsigned int slot_stride = slot.angleset_size;
  unsigned int cell_idx = linear_mapping ? x_idx / slot_stride : y_idx;
  unsigned int angle_idx = linear_mapping ? x_idx - cell_idx * slot_stride : x_idx;
  if (cell_idx >= slot.num_cells || angle_idx >= slot_stride)
    return;
  const Arguments<SweepKind::AAH> args = SlotArguments(shared_args, slot);
  CSDASweepCell<fixed_ndofs>(args, slot.cells_to_sweep[cell_idx], angle_idx);
}

/// One diagonal of the spatial level / energy tile grid for single-direction angle sets.
/// The first slot points at the highest spatial level on this diagonal.
template <std::uint32_t ndofs>
__CRB_GLOBAL_FUNC__ void
PipelinedCSDASweepKernel(crb::Index index,
                         Arguments<SweepKind::AAH> shared_args,
                         const AAHD_BatchSlot* slots,
                         std::size_t batch_size,
                         std::size_t num_cells,
                         std::uint32_t first_tile,
                         double* state,
                         double* angular)
{
  const auto member = index.get_group<2>();
  const auto row = index.get_group<1>();
  const auto x = index.get_global_id<0>();
  const auto& slot = (slots - row * batch_size)[member];
  if (x >= slot.num_cells)
    return;
  const auto cell = slot.cells_to_sweep[x];
  const auto begin = (first_tile + row) * CSDATileSize(ndofs, shared_args.groupset_size);
  CSDASweepCell<ndofs>(SlotArguments(shared_args, slot),
                       cell,
                       0,
                       begin,
                       state + (member * num_cells + cell) * (ndofs + 1),
                       angular == nullptr
                         ? nullptr
                         : angular + member * num_cells * ndofs * shared_args.groupset_size);
}

// NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

} // namespace opensn::gpu_kernel
