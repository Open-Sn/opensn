// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_rows.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/buffer.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/view/mesh_view.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/view/quadrature_view.h"
#include "caribou/main.hpp"
#include <array>
#include <cstdint>
#include <type_traits>

namespace crb = caribou;

namespace opensn::gpu_kernel
{

// NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

/**
 * Default DOF limit for register-resident local systems.
 * One system of four DOFs covers tetrahedra and quadrilaterals.
 * Larger fixed-DOF kernels can opt in explicitly.
 */
constexpr std::size_t max_register_resident_dofs = 4;

/**
 * Add a value to an array entry whose index is known only at run time.
 * For systems of up to max_register_resident_dofs DOFs, every access uses a compile-time index.
 * The local array can then stay in registers instead of being placed in local memory.
 *
 * \tparam n Array length.
 * \tparam ndofs Cell DOF count.
 * \param array Array to update.
 * \param index Index of the entry.
 * \param value Value to add.
 */
template <std::size_t n, std::size_t ndofs = n>
__CRB_DEVICE_FUNC__ void
AddAtIndex(double* array, std::uint32_t index, double value)
{
  if constexpr (ndofs <= max_register_resident_dofs)
  {
    _Pragma("unroll") for (std::uint32_t k = 0; k < n; ++k)
    {
      if (k == index)
        array[k] += value;
    }
  }
  else
    array[index] += value;
}

/**
 * Return an array entry whose index is known only at run time (see AddAtIndex).
 *
 * \tparam n Array length.
 * \tparam register_resident Whether the array is kept in registers (compile-time indices only).
 * \tparam T Entry type.
 * \param array Array to read.
 * \param index Index of the entry.
 * \return Value of the entry.
 */
template <std::size_t n, bool register_resident = (n <= max_register_resident_dofs), typename T>
__CRB_DEVICE_FUNC__ T
ValueAtIndex(const T* array, std::uint32_t index)
{
  if constexpr (register_resident)
  {
    T value{};
    _Pragma("unroll") for (std::uint32_t k = 0; k < n; ++k)
    {
      if (k == index)
        value = array[k];
    }
    return value;
  }
  else
    return array[index];
}

/**
 * Offset in the angular-flux storage of node 0 of the thread's cell, direction, and group (see
 * Arguments). Node i is at the returned offset plus i * args.flud_data.stride_size.
 */
template <std::size_t ndofs, SweepKind k>
__CRB_DEVICE_FUNC__ std::uint64_t
AngularFluxOffset(const CellView& cell,
                  const unsigned int& angle_group_idx,
                  const Arguments<k>& args)
{
  return cell.save_psi_index * args.psi_stride + ndofs * args.psi_angleset_offset + angle_group_idx;
}

/**
 * Get the source of each cell node in one direction and group from the source moments.
 * Each node sums its moments in moment order.
 *
 * \tparam ndofs Cell DOF count.
 * \tparam k Sweep kind.
 * \param args Sweep arguments.
 * \param cell Cell view.
 * \param direction Direction view.
 * \param group_idx Group index in the groupset.
 * \param num_moments Number of flux moments.
 * \return Source of each cell node.
 */
template <std::size_t ndofs, SweepKind k>
__CRB_DEVICE_FUNC__ std::array<double, ndofs>
LoadCellSource(const Arguments<k>& args,
               const CellView& cell,
               const DirectionView& direction,
               unsigned int group_idx,
               std::uint32_t num_moments)
{
  std::array<double, ndofs> s{};
  const double* src_moment = args.src_moment + args.phi_groupset_base +
                             cell.phi_node_moment_offset * args.phi_moment_stride + group_idx;
  _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
  {
    double src_per_moment = 0.0;
    for (std::uint32_t m = 0; m < num_moments; ++m)
    {
      src_per_moment += direction.m2d[m] * (*src_moment);
      src_moment += args.phi_moment_stride;
    }
    s[i] = src_per_moment;
  }
  return s;
}

/**
 * Get the direction cosine of a face: the dot product of the direction and the face normal.
 * \param direction Direction view.
 * \param face Face view.
 * \return Direction cosine.
 */
__CRB_DEVICE_FUNC__ double
DirectionCosine(const DirectionView& direction, const FaceView& face)
{
  return direction.omega[0] * face.normal[0] + direction.omega[1] * face.normal[1] +
         direction.omega[2] * face.normal[2];
}

/**
 * Get the time absorption for a theta stage. Inverse velocities follow the total cross sections.
 *
 * \tparam k Sweep kind.
 * \param cell Cell view.
 * \param group_idx Group index in the groupset.
 * \param args Sweep arguments.
 * \return Inverse velocity divided by theta and the time step.
 */
template <SweepKind k>
__CRB_DEVICE_FUNC__ double
TimeAbsorption(const CellView& cell, unsigned int group_idx, const Arguments<k>& args)
{
  return cell.total_xs[args.xs_num_groups + args.groupset_start + group_idx] * args.inv_theta_dt;
}

/**
 * Add the previous endpoint to the nodal source before applying the mass matrix.
 * Do nothing if the time term is off or there is no previous angular flux.
 *
 * \tparam ndofs Cell DOF count.
 * \tparam k Sweep kind.
 * \param s Source of each cell node, updated in place.
 * \param cell Cell view.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param tau Time absorption from TimeAbsorption.
 * \param args Sweep arguments.
 */
template <std::size_t ndofs, SweepKind k>
__CRB_DEVICE_FUNC__ void
AddTimeSource(std::array<double, ndofs>& s,
              const CellView& cell,
              unsigned int angle_group_idx,
              double tau,
              const Arguments<k>& args)
{
  if (args.include_rhs_time_term and args.psi_old != nullptr)
  {
    const double* psi_old = args.psi_old + AngularFluxOffset<ndofs, k>(cell, angle_group_idx, args);
    _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
    {
      s[i] += tau * (*psi_old);
      psi_old += args.flud_data.stride_size;
    }
  }
}

/**
 * Compute the sweep matrix from gradient, mass, and the source term.
 *
 * \tparam ndofs Cell DOF count.
 * \tparam k Sweep kind.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param sweep_matrix Row-major matrix of the local system, updated in place.
 * \param psi Right-hand side of the local system, updated in place.
 * \param cell Cell view.
 * \param direction Direction view.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param group_idx Group index in the groupset.
 * \param num_moments Number of flux moments.
 * \param args Sweep arguments.
 */
template <std::size_t ndofs, SweepKind k, bool time_dependent = false>
__CRB_DEVICE_FUNC__ void
ComputeGMS(double* sweep_matrix,
           double* psi,
           CellView& cell,
           DirectionView& direction,
           unsigned int angle_group_idx,
           unsigned int group_idx,
           std::uint32_t num_moments,
           const Arguments<k>& args)
{
  double sigma_t = cell.total_xs[args.groupset_start + group_idx];
  double tau = 0.0;
  if constexpr (time_dependent)
  {
    tau = TimeAbsorption(cell, group_idx, args);
    sigma_t += tau;
  }
  auto s = LoadCellSource<ndofs>(args, cell, direction, group_idx, num_moments);
  if constexpr (time_dependent)
    AddTimeSource(s, cell, angle_group_idx, tau, args);
  // add source, transfer and mass contribution
  double* A = sweep_matrix;
  const std::array<double, 4>* GM_data =
    reinterpret_cast<const std::array<double, 4>*>(cell.GM_data);
  _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
  {
    _Pragma("unroll") for (std::uint32_t j = 0; j < ndofs; ++j)
    {
      std::array<double, 4> GM = *(GM_data++);
      // compute A += G * Omega + M * sigma_t
      A[j] += direction.omega[0] * GM[0] + direction.omega[1] * GM[1] + direction.omega[2] * GM[2] +
              sigma_t * GM[3];
      // compute psi += M @ s
      psi[i] += GM[3] * s[j];
    }
    A += ndofs;
  }
}

#if defined(__HIP_DEVICE_COMPILE__) && defined(__AMDGCN__)
/**
 * Flag that the device compiler contracts a product and the sum it feeds into one fused
 * multiply-add.
 *
 * - If `__HIP_DEVICE_COMPILE__` and `__AMDGCN__` are defined, the value is true.
 * - Otherwise, the value is false.
 */
inline constexpr bool contracts_multiply_add = true;
#else
/**
 * Flag that the device compiler contracts a product and the sum it feeds into one fused
 * multiply-add.
 *
 * - If `__HIP_DEVICE_COMPILE__` and `__AMDGCN__` are defined, the value is true.
 * - Otherwise, the value is false.
 */
inline constexpr bool contracts_multiply_add = false;
#endif

/**
 * Add two values without contracting the sum with a product that feeds it.
 * \param a First value.
 * \param b Second value.
 * \return Rounded sum.
 */
__CRB_DEVICE_FUNC__ double
AddWithoutContraction(double a, double b)
{
#ifdef __CUDA_ARCH__
  return __dadd_rn(a, b);
#else
#if defined(__clang__) && !defined(__NVCC__)
#pragma clang fp contract(off)
#endif
  return a + b;
#endif
}

/**
 * Compute the direction cosine.
 * With fused multiply-add, round the y product separately to match run-time-indexed assembly.
 *
 * \param direction Direction view.
 * \param face Face view.
 * \return Direction cosine.
 */
__CRB_DEVICE_FUNC__ double
CosineRoundingSecondProduct(const DirectionView& direction, const FaceView& face)
{
  if constexpr (contracts_multiply_add)
    return fma(direction.omega[2],
               face.normal[2],
               fma(direction.omega[0], face.normal[0], direction.omega[1] * face.normal[1]));
  else
    return DirectionCosine(direction, face);
}

/**
 * Match run-time-indexed matrix assembly.
 * If the device contracts products and sums, fuse -mu * N with the sum. Otherwise add
 * the separately rounded product mu_Nij.
 *
 * \param a Matrix entry before the face contribution.
 * \param mu Direction cosine of the face.
 * \param N Surface mass matrix entry.
 * \param mu_Nij Rounded product -mu * N.
 * \return Matrix entry with the face contribution.
 */
__CRB_DEVICE_FUNC__ double
AddFaceCouplingToEntry(double a, double mu, double N, double mu_Nij)
{
  if constexpr (contracts_multiply_add)
    return fma(N, -mu, a);
  else
    return AddWithoutContraction(a, mu_Nij);
}

/**
 * Get the incoming flux in compile-time slots for register-resident assembly.
 *
 * \tparam ndofs Number of slots, at least the number of face nodes.
 * \param resolved Address and stride of the face flux.
 * \param permutation Packed storage position of each face node.
 * \param width Number of face nodes.
 * \return Flux of each face node. Slots past the last node are zero.
 */
template <std::size_t ndofs>
__CRB_DEVICE_FUNC__ std::array<double, ndofs>
ReadPackedCBCFace(const cbcd_rows::ResolvedFace& resolved,
                  cbcd_rows::Word permutation,
                  std::uint32_t width)
{
  using namespace cbcd_rows;
  static_assert(ndofs <= positions_per_word);
  std::array<double, ndofs> flux{};
  _Pragma("unroll") for (std::uint32_t j = 0; j < ndofs; ++j) if (j < width) flux[j] =
    *Node(resolved, (permutation >> (j * position_bits)) & position_mask);
  return flux;
}

/**
 * Get the incoming flux of each AAH face node in compile-time slots.
 * The function decodes and reads each upwind value once per face.
 *
 * \tparam ndofs Number of slots, at least the number of face nodes.
 * \param args Sweep arguments.
 * \param face_nodes Node index entries of the face.
 * \param width Number of face nodes.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param group_idx Group index in the groupset.
 * \return Flux of each face node. Slots past the last node are zero.
 */
template <std::size_t ndofs>
__CRB_DEVICE_FUNC__ std::array<double, ndofs>
ReadAAHFace(const Arguments<SweepKind::AAH>& args,
            const std::uint64_t* face_nodes,
            std::uint32_t width,
            unsigned int angle_group_idx,
            unsigned int group_idx)
{
  std::array<double, ndofs> flux{};
  _Pragma("unroll") for (std::uint32_t fj = 0; fj < ndofs; ++fj) if (fj < width) flux[fj] =
    *args.flud_data.GetIncomingFluxPointer(face_nodes[fj],
                                           angle_group_idx,
                                           group_idx,
                                           args.boundary,
                                           args.boundary_offset,
                                           args.is_surface_source_active);
  return flux;
}

/// Node indices of one AAH face. The first index gives the face direction.
struct AAHFaceFluxIndex
{
  /// Device pointer to the encoded index of each face node.
  const std::uint64_t* nodes = nullptr;
  /// Decoded index of the first face node.
  AAHD_NodeIndex first;
};

template <SweepKind k>
using FaceFluxIndex = std::conditional_t<k == SweepKind::AAH, AAHFaceFluxIndex, std::uint64_t>;

/**
 * Locate the face in the AAH node stream or the CBC face table.
 *
 * \tparam k Sweep kind.
 * \param cell_edge_data Face flux entries of the cell.
 * \param face Face index in the cell.
 * \param aah_node_offset Number of nodes on the preceding faces of the cell (AAH only).
 * \return Node indices of the face for AAH, or its encoded face word for CBC.
 */
template <SweepKind k>
__CRB_DEVICE_FUNC__ FaceFluxIndex<k>
GetFaceFluxIndex(const std::uint64_t* cell_edge_data,
                 std::uint32_t face,
                 std::uint32_t aah_node_offset)
{
  if constexpr (k == SweepKind::AAH)
  {
    const auto* nodes = cell_edge_data + aah_node_offset;
    return {nodes, AAHD_NodeIndex(*nodes)};
  }
  else
    return cell_edge_data[face];
}

/**
 * Check the direction of a face.
 *
 * \tparam outgoing True to test for an outgoing face and false for an incoming face.
 * \tparam k Sweep kind.
 * \param index Result of GetFaceFluxIndex.
 * \return True if the face has the direction. A face parallel to the direction has none.
 */
template <bool outgoing, SweepKind k>
__CRB_DEVICE_FUNC__ bool
MatchesFaceDirection(FaceFluxIndex<k> index)
{
  if constexpr (k == SweepKind::AAH)
    return not index.first.IsUndefined() and index.first.IsOutgoing() == outgoing;
  else
    return cbcd_rows::MatchesDirection<outgoing>(index);
}

/**
 * Resolve the flux address of a CBC face.
 *
 * \tparam outgoing True for an outgoing face and false for an incoming face.
 * \param args Sweep arguments.
 * \param index Encoded face word.
 * \param width Number of face nodes.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param group_idx Group index in the groupset.
 * \return Address of the first node and stride between nodes. The address is null for an outgoing
 *         boundary face that is not reflecting.
 */
template <bool outgoing>
__CRB_DEVICE_FUNC__ cbcd_rows::ResolvedFace
ResolveCBCFace(const Arguments<SweepKind::CBC>& args,
               std::uint64_t index,
               std::uint32_t width,
               unsigned int angle_group_idx,
               unsigned int group_idx)
{
  return cbcd_rows::Resolve<outgoing>(index,
                                      args.flud_data,
                                      width,
                                      angle_group_idx,
                                      group_idx,
                                      args.GetChainAddresses(),
                                      args.boundary,
                                      not outgoing and args.is_surface_source_active);
}

/**
 * Read the incoming flux in face-node order.
 *
 * \tparam ndofs Number of slots, at least the number of face nodes.
 * \tparam k Sweep kind.
 * \param args Sweep arguments.
 * \param index Result of GetFaceFluxIndex.
 * \param face Face index in the cell.
 * \param width Number of face nodes.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param group_idx Group index in the groupset.
 * \return Flux of each face node. Slots past the last node are zero.
 */
template <std::size_t ndofs, SweepKind k>
__CRB_DEVICE_FUNC__ std::array<double, ndofs>
ReadIncomingFace(const Arguments<k>& args,
                 FaceFluxIndex<k> index,
                 std::uint32_t face,
                 std::uint32_t width,
                 unsigned int angle_group_idx,
                 unsigned int group_idx)
{
  if constexpr (k == SweepKind::AAH)
    return ReadAAHFace<ndofs>(args, index.nodes, width, angle_group_idx, group_idx);
  else
    return ReadPackedCBCFace<ndofs>(
      ResolveCBCFace<false>(args, index, width, angle_group_idx, group_idx),
      cbcd_rows::IncomingPermutation(index, args.flud_data.permutations[face]),
      width);
}

/**
 * Assemble an incoming face for a register-resident system above the default DOF limit (AAH and
 * CBC). Face nodes must map to distinct cell nodes, so each matrix entry has at most one
 * contribution per face. Apply right-hand-side contributions in face-node order. The rounding
 * helpers give the same values as the run-time-indexed assembly.
 *
 * \tparam ndofs Cell DOF count.
 * \param sweep_matrix Row-major matrix of the local system, updated in place.
 * \param psi Right-hand side of the local system, updated in place.
 * \param face Face view.
 * \param mu Direction cosine of the face.
 * \param upwind_psi Incoming flux of each face node.
 */
template <std::size_t ndofs>
__CRB_DEVICE_FUNC__ void
AddIncomingFaceRegisterResident(double* sweep_matrix,
                                double* psi,
                                const FaceView& face,
                                const double mu,
                                const std::array<double, ndofs>& upwind_psi)
{
  static_assert(ndofs > max_register_resident_dofs);
  const std::uint32_t num_face_nodes = face.num_face_nodes;
  std::array<std::uint32_t, ndofs> node{};
  _Pragma("unroll") for (std::uint32_t fj = 0; fj < ndofs; ++fj) if (fj < num_face_nodes) node[fj] =
    face.cell_mapping_data[fj];
  std::array<std::uint32_t, ndofs> face_node_of{};
  _Pragma("unroll") for (std::uint32_t c = 0; c < ndofs; ++c)
  {
    face_node_of[c] = num_face_nodes;
    _Pragma("unroll") for (std::uint32_t fj = 0; fj < ndofs; ++fj)
    {
      if (fj < num_face_nodes and node[fj] == c)
        face_node_of[c] = fj;
    }
  }
  _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
  {
    const std::uint32_t fi = face_node_of[i];
    if (fi == num_face_nodes)
      continue;
    const double* M_surf_row = face.M_surf_data + static_cast<std::size_t>(fi * num_face_nodes);
    std::array<double, ndofs> M_surf{};
    _Pragma("unroll") for (std::uint32_t fj = 0; fj < ndofs; ++fj)
    {
      if (fj < num_face_nodes)
        M_surf[fj] = M_surf_row[fj];
    }
    double* Ai = sweep_matrix + i * ndofs;
    _Pragma("unroll") for (std::uint32_t c = 0; c < ndofs; ++c)
    {
      const std::uint32_t fj = face_node_of[c];
      double N = M_surf[0];
      _Pragma("unroll") for (std::uint32_t q = 1; q < ndofs; ++q) N = fj == q ? M_surf[q] : N;
      const double a = AddFaceCouplingToEntry(Ai[c], mu, N, -mu * N);
      Ai[c] = fj < num_face_nodes ? a : Ai[c];
    }
    _Pragma("unroll") for (std::uint32_t fj = 0; fj < ndofs; ++fj)
    {
      const double b = fma(upwind_psi[fj], -mu * M_surf[fj], psi[i]);
      psi[i] = fj < num_face_nodes ? b : psi[i];
    }
  }
}

/**
 * Compute the sweep matrix from surface integral.
 *
 * \tparam ndofs Cell DOF count.
 * \tparam k Sweep kind.
 * \tparam register_resident Whether the system stays in registers (compile-time indices only).
 * \param sweep_matrix Row-major matrix of the local system, updated in place.
 * \param psi Right-hand side of the local system, updated in place.
 * \param cell Cell view.
 * \param direction Direction view.
 * \param cell_edge_data Face flux entries of the cell.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param group_idx Group index in the groupset.
 * \param args Sweep arguments.
 */
template <std::size_t ndofs,
          SweepKind k,
          bool register_resident = (ndofs <= max_register_resident_dofs)>
__CRB_DEVICE_FUNC__ void
ComputeSurfaceIntegral(double* sweep_matrix,
                       double* psi,
                       CellView& cell,
                       DirectionView& direction,
                       const std::uint64_t* cell_edge_data,
                       unsigned int angle_group_idx,
                       unsigned int group_idx,
                       const Arguments<k>& args)
{
  // loop over each face
  std::uint32_t face_node_counter = 0;
  for (std::uint32_t f = 0; f < cell.num_faces; ++f)
  {
    // get face view
    FaceView face;
    cell.GetFaceView(face, f);
    const auto index = GetFaceFluxIndex<k>(cell_edge_data, f, face_node_counter);
    if (MatchesFaceDirection<false, k>(index))
    {
      const auto width = face.num_face_nodes;
      if constexpr (register_resident and ndofs > max_register_resident_dofs)
        AddIncomingFaceRegisterResident<ndofs>(
          sweep_matrix,
          psi,
          face,
          CosineRoundingSecondProduct(direction, face),
          ReadIncomingFace<ndofs>(args, index, f, width, angle_group_idx, group_idx));
      else if constexpr (k == SweepKind::CBC)
      {
        const double mu = DirectionCosine(direction, face);
        const auto resolved = ResolveCBCFace<false>(args, index, width, angle_group_idx, group_idx);
        auto permutation = cbcd_rows::IncomingPermutation(index, args.flud_data.permutations[f]);
        for (std::uint32_t fj = 0; fj < width; ++fj)
        {
          const auto j = face.cell_mapping_data[fj];
          const double flux = *Node(resolved, permutation & cbcd_rows::position_mask);
          permutation >>= cbcd_rows::position_bits;
          for (std::uint32_t fi = 0; fi < width; ++fi)
          {
            const auto i = face.cell_mapping_data[fi];
            const double mu_Nij = -mu * face.M_surf_data[fi * width + fj];
            if constexpr (register_resident)
            {
              AddAtIndex<ndofs * ndofs, ndofs>(sweep_matrix, i * ndofs + j, mu_Nij);
              AddAtIndex<ndofs>(psi, i, flux * mu_Nij);
            }
            else
            {
              sweep_matrix[i * ndofs + j] += mu_Nij;
              psi[i] += flux * mu_Nij;
            }
          }
        }
      }
      else
      {
        const double mu = DirectionCosine(direction, face);
        const auto upwind_psi =
          ReadIncomingFace<ndofs>(args, index, f, width, angle_group_idx, group_idx);
        auto AddFaceRow = [&](std::uint32_t fi, double* Ai, double& psi_i)
        {
          _Pragma("unroll") for (std::uint32_t fj = 0; fj < ndofs; ++fj)
          {
            if (fj >= face.num_face_nodes)
              break;
            std::uint32_t j = face.cell_mapping_data[fj];
            double mu_Nij = -mu * face.M_surf_data[fi * face.num_face_nodes + fj];
            AddAtIndex<ndofs>(Ai, j, mu_Nij);
            psi_i += upwind_psi[fj] * mu_Nij;
          }
        };
        if constexpr (ndofs <= max_register_resident_dofs)
        {
          _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
          {
            for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
            {
              if (face.cell_mapping_data[fi] == i)
                AddFaceRow(fi, sweep_matrix + i * ndofs, psi[i]);
            }
          }
        }
        else
        {
          for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
          {
            std::uint32_t i = face.cell_mapping_data[fi];
            AddFaceRow(fi, sweep_matrix + i * ndofs, psi[i]);
          }
        }
      }
    }
    // update face node counter
    if constexpr (k == SweepKind::AAH)
      face_node_counter += face.num_face_nodes;
  }
}

/**
 * Call the same device callable as an lvalue with compile-time indices in [begin, end).
 *
 * \tparam begin First index.
 * \tparam end End of the index range.
 * \param f Callable object that takes a std::integral_constant index.
 */
template <std::uint32_t begin, std::uint32_t end, class F>
__CRB_DEVICE_FUNC__ void
StaticFor(F&& f) // NOLINT(cppcoreguidelines-missing-std-forward)
{
  if constexpr (begin < end)
  {
    f(std::integral_constant<std::uint32_t, begin>{});
    StaticFor<begin + 1, end>(f);
  }
}

/**
 * Solve the local system by Gaussian elimination without pivoting.
 *
 * \tparam ndofs Cell DOF count.
 * \tparam register_resident Whether the system stays in registers (compile-time indices only).
 * \param sweep_matrix Row-major matrix of the local system, overwritten.
 * \param psi Right-hand side on entry and solution on return.
 */
template <std::size_t ndofs, bool register_resident = (ndofs <= max_register_resident_dofs)>
__CRB_DEVICE_FUNC__ void
GaussianElimination(double* sweep_matrix, double* psi)
{
  if constexpr (register_resident and ndofs > max_register_resident_dofs)
  {
    constexpr std::uint32_t n = ndofs;
    double* A = sweep_matrix;
    StaticFor<0, n>(
      [&](auto ic)
      {
        constexpr std::uint32_t i = decltype(ic)::value;
        double inv_diag = 1.0 / A[i * n + i];
        StaticFor<i, n>([&](auto jc) { A[i * n + decltype(jc)::value] *= inv_diag; });
        psi[i] *= inv_diag;
        StaticFor<i + 1, n>(
          [&](auto kc)
          {
            constexpr std::uint32_t r = decltype(kc)::value;
            double factor = -A[r * n + i];
            StaticFor<i, n>(
              [&](auto jc)
              {
                constexpr std::uint32_t j = decltype(jc)::value;
                A[r * n + j] += factor * A[i * n + j];
              });
            psi[r] += factor * psi[i];
          });
      });
    StaticFor<0, n - 1>(
      [&](auto rc)
      {
        constexpr std::uint32_t j = n - 2 - decltype(rc)::value;
        StaticFor<j + 1, n>(
          [&](auto ic)
          {
            constexpr std::uint32_t i = decltype(ic)::value;
            psi[j] -= A[j * n + i] * psi[i];
          });
      });
    return;
  }
  // forward elimination
  double* A_i = sweep_matrix;
  _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
  {
    double inv_diag = 1.0 / A_i[i];
    // normalize the pivot row
    _Pragma("unroll") for (std::uint32_t j = i; j < ndofs; ++j)
    {
      A_i[j] *= inv_diag;
    }
    psi[i] *= inv_diag;
    // eliminate rows below
    double* A_k = A_i + ndofs;
    _Pragma("unroll") for (std::uint32_t k = i + 1; k < ndofs; ++k)
    {
      double factor = -A_k[i];
      _Pragma("unroll") for (std::uint32_t j = i; j < ndofs; ++j)
      {
        A_k[j] += factor * A_i[j];
      }
      psi[k] += factor * psi[i];
      A_k += ndofs;
    }
    A_i += ndofs;
  }
  // back substitution — row-wise access
  if constexpr (ndofs >= 2)
  {
    _Pragma("unroll") for (std::int32_t j = ndofs - 2; j >= 0; --j)
    {
      double* A_j = sweep_matrix + j * ndofs;
      _Pragma("unroll") for (std::int32_t i = j + 1; i < ndofs; ++i)
      {
        psi[j] -= A_j[i] * psi[i];
      }
    }
  }
}

/**
 * Record angular flux to downwind and compute outflow for boundary faces.
 *
 * \tparam ndofs Cell DOF count.
 * \tparam k Sweep kind.
 * \tparam register_resident Whether the system stays in registers (compile-time indices only).
 * \param psi Angular flux of each cell node.
 * \param cell Cell view.
 * \param direction Direction view.
 * \param cell_edge_data Face flux entries of the cell.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param group_idx Group index in the groupset.
 * \param args Sweep arguments.
 */
template <std::size_t ndofs,
          SweepKind k,
          bool register_resident = (ndofs <= max_register_resident_dofs)>
__CRB_DEVICE_FUNC__ void
WritePsiToFludsAndOutflow(const double* psi,
                          CellView& cell,
                          DirectionView& direction,
                          const std::uint64_t* cell_edge_data,
                          unsigned int angle_group_idx,
                          unsigned int group_idx,
                          const Arguments<k>& args)
{
  // loop over each face
  std::uint32_t face_node_counter = 0;
  for (std::uint32_t f = 0; f < cell.num_faces; ++f)
  {
    // get face view
    FaceView face;
    cell.GetFaceView(face, f);
    const auto index = GetFaceFluxIndex<k>(cell_edge_data, f, face_node_counter);
    if (MatchesFaceDirection<true, k>(index))
    {
      // compute outflow for boundary faces
      if (face.outflow != nullptr)
      {
        double mu;
        if constexpr (register_resident and ndofs > max_register_resident_dofs)
          mu = CosineRoundingSecondProduct(direction, face);
        else
          mu = DirectionCosine(direction, face);
        for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
        {
          const std::uint32_t i = face.cell_mapping_data[fi];
          const double outflow = direction.weight * mu * face.IntS_shapeI_data[fi] *
                                 ValueAtIndex<ndofs, register_resident>(psi, i);
          crb::atomic_add(face.outflow + args.groupset_start + group_idx, outflow);
        }
      }
      if constexpr (k == SweepKind::CBC)
      {
        const auto resolved =
          ResolveCBCFace<true>(args, index, face.num_face_nodes, angle_group_idx, group_idx);
        if (resolved.address != nullptr)
        {
          const auto Write = [&](std::uint32_t node, cbcd_rows::Word mapped)
          {
            *Node(resolved, mapped) =
              ValueAtIndex<ndofs, register_resident>(psi, face.cell_mapping_data[node]);
          };
          // A same-cell writer uses a receive address but writes in local node order.
          const auto kind = static_cast<cbcd_rows::FaceKind>((index ^ cbcd_rows::outgoing_bit) >>
                                                             cbcd_rows::kind_shift);
          if (kind == cbcd_rows::FaceKind::RECEIVED_OR_SENT and
              (index & cbcd_rows::same_cell_bit) == 0)
          {
            auto permutation = args.flud_data.permutations[f];
            for (std::uint32_t node = 0; node < face.num_face_nodes; ++node)
            {
              Write(node, permutation & cbcd_rows::position_mask);
              permutation >>= cbcd_rows::position_bits;
            }
          }
          else
            for (std::uint32_t node = 0; node < face.num_face_nodes; ++node)
              Write(node, node);
        }
      }
      else if (not index.first.IsBoundary() or index.first.IsReflecting())
      {
        for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
        {
          std::uint32_t i = face.cell_mapping_data[fi];
          const AAHD_NodeIndex node_index(index.nodes[fi]);
          auto* downwind_psi = args.flud_data.GetOutgoingFluxPointer(
            node_index, angle_group_idx, args.boundary, args.boundary_offset);
          *downwind_psi = ValueAtIndex<ndofs, register_resident>(psi, i);
        }
      }
    }
    if constexpr (k == SweepKind::AAH)
      face_node_counter += face.num_face_nodes;
  }
}

/**
 * Compute the scalar flux.
 * Add the contribution of one direction and group to the flux moments with atomic operations.
 *
 * \tparam ndofs Cell DOF count.
 * \tparam k Sweep kind.
 * \param psi Angular flux of each cell node.
 * \param cell Cell view.
 * \param direction Direction view.
 * \param group_idx Group index in the groupset.
 * \param num_moments Number of flux moments.
 * \param args Sweep arguments.
 */
template <std::size_t ndofs, SweepKind k>
__CRB_DEVICE_FUNC__ void
ComputePhi(const double* psi,
           CellView& cell,
           DirectionView& direction,
           unsigned int group_idx,
           std::uint32_t num_moments,
           const Arguments<k>& args)
{
  double* phi = args.phi + args.phi_groupset_base +
                cell.phi_node_moment_offset * args.phi_moment_stride + group_idx;
  const auto node_stride = num_moments * args.phi_moment_stride;
  for (std::uint32_t m = 0; m < num_moments; ++m)
  {
    const double coefficient = direction.d2m[m];
    _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
      crb::atomic_add(phi + i * node_stride, coefficient * psi[i]);
    phi += args.phi_moment_stride;
  }
}

/**
 * Store the angular flux in the angular-flux storage.
 * A time-dependent sweep solves for psi at t^{n+theta} and stores psi at t^{n+1},
 * (psi + (theta - 1) * psi_old) / theta.
 *
 * \tparam ndofs Cell DOF count.
 * \tparam k Sweep kind.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param psi Angular flux of each cell node.
 * \param cell Cell view.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param args Sweep arguments.
 */
template <std::size_t ndofs, SweepKind k, bool time_dependent = false>
__CRB_DEVICE_FUNC__ void
SaveAngularFlux(const double* psi,
                const CellView& cell,
                unsigned int angle_group_idx,
                const Arguments<k>& args)
{
  const std::uint64_t offset = AngularFluxOffset<ndofs, k>(cell, angle_group_idx, args);
  const std::uint64_t stride_size = args.flud_data.stride_size;
  double* saved_psi = args.saved_psi + offset;
  if constexpr (time_dependent)
  {
    const double* psi_old = args.psi_old != nullptr ? args.psi_old + offset : nullptr;
    const double inv_theta = 1.0 / args.theta;
    _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
    {
      const double psi_old_i = psi_old != nullptr ? psi_old[i * stride_size] : 0.0;
      saved_psi[i * stride_size] = inv_theta * (psi[i] + (args.theta - 1.0) * psi_old_i);
    }
  }
  else
  {
    _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
    {
      saved_psi[i * stride_size] = psi[i];
    }
  }
}

/**
 * Sweep one cell, direction, and group with a private dense local system.
 * Use compile-time indexing for register-resident local systems, including fixed-DOF CBC.
 *
 * \tparam ndofs Cell DOF count.
 * \tparam k Sweep kind.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \tparam register_resident Whether the system stays in registers (compile-time indices only).
 * \param args Sweep arguments.
 * \param cell Cell view.
 * \param direction Direction view.
 * \param cell_edge_data Face flux entries of the cell.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param group_idx Group index in the groupset.
 * \param num_moments Number of flux moments.
 */
template <std::size_t ndofs,
          SweepKind k,
          bool time_dependent = false,
          bool register_resident = (ndofs <= max_register_resident_dofs)>
__CRB_DEVICE_FUNC__ void
Sweep(const Arguments<k>& args,
      CellView& cell,
      DirectionView& direction,
      const std::uint64_t* cell_edge_data,
      const unsigned int& angle_group_idx,
      const unsigned int& group_idx,
      const std::uint32_t& num_moments)
{
  // initialize buffer
  Buffer<ndofs> buffer;
  // prepare linear system to solve
  ComputeGMS<ndofs, k, time_dependent>(
    buffer.A(), buffer.b(), cell, direction, angle_group_idx, group_idx, num_moments, args);
  ComputeSurfaceIntegral<ndofs, k, register_resident>(
    buffer.A(), buffer.b(), cell, direction, cell_edge_data, angle_group_idx, group_idx, args);
  // solve for the angular flux
  GaussianElimination<ndofs, register_resident>(buffer.A(), buffer.b());
  WritePsiToFludsAndOutflow<ndofs, k, register_resident>(
    buffer.b(), cell, direction, cell_edge_data, angle_group_idx, group_idx, args);
  ComputePhi<ndofs, k>(buffer.b(), cell, direction, group_idx, num_moments, args);
  if (args.saved_psi != nullptr)
    SaveAngularFlux<ndofs, k, time_dependent>(buffer.b(), cell, angle_group_idx, args);
}

// NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

} // namespace opensn::gpu_kernel
