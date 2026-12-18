// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/buffer.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/view/mesh_view.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/view/quadrature_view.h"
#include "caribou/main.hpp"

namespace crb = caribou;

namespace opensn::gpu_kernel
{

// NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

/**
 * Largest cell DOF count whose local system is kept in registers (see AddAtIndex).
 * Larger systems do not fit in registers. For them the extra code only adds register pressure, so
 * they keep run-time indexing.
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
 * \tparam ndofs Cell DOF count.
 * \param array Array to read.
 * \param index Index of the entry.
 * \return Value of the entry.
 */
template <std::size_t n, std::size_t ndofs = n>
__CRB_DEVICE_FUNC__ double
ValueAtIndex(const double* array, std::uint32_t index)
{
  if constexpr (ndofs <= max_register_resident_dofs)
  {
    double value = 0.0;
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
 * Compute the sweep matrix from gradient, mass, and the source term.
 * For a time-dependent sweep, group g's time absorption tau = inv_velocity[g] / (theta * dt) is
 * added to sigma_t and, with the right-hand-side time term, tau * psi_old to the source.
 */
template <std::size_t ndofs, SweepKind k, bool time_dependent = false>
__CRB_DEVICE_FUNC__ void
ComputeGMS(double* sweep_matrix,
           double* psi,
           double* s,
           CellView& cell,
           DirectionView& direction,
           const unsigned int& angle_group_idx,
           const unsigned int& group_idx,
           const std::uint32_t& num_moments,
           const Arguments<k>& args,
           const double* angular_source = nullptr)
{
  // get sigmaT
  double sigma_t = cell.total_xs[args.groupset_start + group_idx];
  double tau = 0.0;
  if constexpr (time_dependent)
  {
    // The inverse velocities follow the total cross sections of the block, which has the carrier's
    // group count.
    tau = cell.total_xs[args.xs_num_groups + args.groupset_start + group_idx] * args.inv_theta_dt;
    sigma_t += tau;
  }
  // A batched transform can supply the directional source at every node.
  if (angular_source != nullptr)
  {
    _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i) s[i] =
      angular_source[static_cast<std::size_t>(i) * args.groupset_size + group_idx];
  }
  else
  {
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
  }
  if constexpr (time_dependent)
  {
    if (args.include_rhs_time_term and args.psi_old != nullptr)
    {
      const double* psi_old =
        args.psi_old + AngularFluxOffset<ndofs, k>(cell, angle_group_idx, args);
      _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
      {
        s[i] += tau * (*psi_old);
        psi_old += args.flud_data.stride_size;
      }
    }
  }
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

/// Compute the sweep matrix from surface integral
template <std::size_t ndofs, SweepKind k>
__CRB_DEVICE_FUNC__ void
ComputeSurfaceIntegral(double* sweep_matrix,
                       double* psi,
                       CellView& cell,
                       DirectionView& direction,
                       const std::uint64_t* cell_edge_data,
                       const unsigned int& angle_group_idx,
                       const unsigned int& group_idx,
                       const Arguments<k>& args)
{
  // loop over each face
  std::uint32_t face_node_counter = 0;
  for (std::uint32_t f = 0; f < cell.num_faces; ++f)
  {
    // get face view
    FaceView face;
    cell.GetFaceView(face, f);
    // determine if this face is incoming
    NodeIndexType<k> idx(cell_edge_data[face_node_counter]);
    if (not idx.IsUndefined() and not idx.IsOutgoing())
    {
      double mu = direction.omega[0] * face.normal[0] + direction.omega[1] * face.normal[1] +
                  direction.omega[2] * face.normal[2];
      // Add the face coupling of face node `fi` to cell row `Ai` and right-hand side `psi_i`.
      auto add_face_row = [&](std::uint32_t fi, double* Ai, double& psi_i)
      {
        for (std::uint32_t fj = 0; fj < face.num_face_nodes; ++fj)
        {
          std::uint32_t j = face.cell_mapping_data[fj];
          double mu_Nij = -mu * face.M_surf_data[fi * face.num_face_nodes + fj];
          AddAtIndex<ndofs>(Ai, j, mu_Nij);
          double* upwind_psi;
          if constexpr (k == SweepKind::AAH)
            upwind_psi =
              args.flud_data.GetIncomingFluxPointer(cell_edge_data[face_node_counter + fj],
                                                    angle_group_idx,
                                                    group_idx,
                                                    args.boundary,
                                                    args.boundary_offset,
                                                    args.is_surface_source_active);
          else
            upwind_psi = args.flud_data.GetIncomingFluxPointer(
              cell_edge_data[face_node_counter + fj], angle_group_idx);
          psi_i += *upwind_psi * mu_Nij;
        }
      };
      if constexpr (ndofs <= max_register_resident_dofs)
      {
        // Rows are visited with compile-time indices so the local system stays in registers. Each
        // row's face node is found at run time. Every row still receives its contributions in
        // face-node order.
        _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
        {
          for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
          {
            if (face.cell_mapping_data[fi] == i)
              add_face_row(fi, sweep_matrix + i * ndofs, psi[i]);
          }
        }
      }
      else
      {
        for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
        {
          std::uint32_t i = face.cell_mapping_data[fi];
          add_face_row(fi, sweep_matrix + i * ndofs, psi[i]);
        }
      }
    }
    // update face node counter
    face_node_counter += face.num_face_nodes;
  }
}

/// Gaussian elimination
template <std::size_t ndofs>
__CRB_DEVICE_FUNC__ void
GaussianElimination(double* sweep_matrix, double* psi)
{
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

/// Record angular flux to downwind and compute outflow for boundary faces.
template <std::size_t ndofs, SweepKind k>
__CRB_DEVICE_FUNC__ void
WritePsiToFludsAndOutflow(const double* psi,
                          CellView& cell,
                          DirectionView& direction,
                          const std::uint64_t* cell_edge_data,
                          const unsigned int& angle_group_idx,
                          const unsigned int& group_idx,
                          const Arguments<k>& args)
{
  // loop over each face
  std::uint32_t face_node_counter = 0;
  for (std::uint32_t f = 0; f < cell.num_faces; ++f)
  {
    // get face view
    FaceView face;
    cell.GetFaceView(face, f);
    // determine if this face is outgoing
    NodeIndexType<k> idx(cell_edge_data[face_node_counter]);
    if (not idx.IsUndefined() and idx.IsOutgoing())
    {
      // compute outflow for boundary faces
      if (face.outflow != nullptr)
      {
        const double mu = direction.omega[0] * face.normal[0] +
                          direction.omega[1] * face.normal[1] + direction.omega[2] * face.normal[2];
        for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
        {
          const std::uint32_t i = face.cell_mapping_data[fi];
          const double outflow =
            direction.weight * mu * face.IntS_shapeI_data[fi] * ValueAtIndex<ndofs>(psi, i);
          crb::atomic_add(face.outflow + args.groupset_start + group_idx, outflow);
        }
      }
      // skip for non reflecting boundary
      bool write_downwind_psi = true;
      if constexpr (k == SweepKind::AAH)
      {
        if (idx.IsBoundary() && !idx.IsReflecting())
        {
          write_downwind_psi = false;
        }
      }
      // write downwind psi
      if (write_downwind_psi)
      {
        for (std::uint32_t fi = 0; fi < face.num_face_nodes; ++fi)
        {
          std::uint32_t i = face.cell_mapping_data[fi];
          NodeIndexType<k> node_index(cell_edge_data[face_node_counter + fi]);
          // put copy psi to FLUDS
          double* downwind_psi;
          if constexpr (k == SweepKind::AAH)
            downwind_psi = args.flud_data.GetOutgoingFluxPointer(
              node_index, angle_group_idx, args.boundary, args.boundary_offset);
          else
            downwind_psi = args.flud_data.GetOutgoingFluxPointer(node_index, angle_group_idx);
          *downwind_psi = ValueAtIndex<ndofs>(psi, i);
        }
      }
    }
    face_node_counter += face.num_face_nodes;
  }
}

/// Compute the scalar flux.
template <std::size_t ndofs, SweepKind k>
__CRB_DEVICE_FUNC__ void
ComputePhi(const double* psi,
           CellView& cell,
           DirectionView& direction,
           const unsigned int& group_idx,
           const std::uint32_t& num_moments,
           const Arguments<k>& args)
{
  double* phi = args.phi + args.phi_groupset_base +
                cell.phi_node_moment_offset * args.phi_moment_stride + group_idx;
  _Pragma("unroll") for (std::uint32_t i = 0; i < ndofs; ++i)
  {
    for (std::uint32_t m = 0; m < num_moments; ++m)
    {
      crb::atomic_add(phi, direction.d2m[m] * psi[i]);
      phi += args.phi_moment_stride;
    }
  }
}

/**
 * Store the angular flux in the angular-flux storage.
 * A time-dependent sweep solves for psi at t^{n+theta} and stores psi at t^{n+1},
 * (psi + (theta - 1) * psi_old) / theta.
 */
template <std::size_t ndofs, SweepKind k, bool time_dependent = false>
__CRB_DEVICE_FUNC__ void
SaveAngularFlux(const double* psi,
                CellView& cell,
                const unsigned int& angle_group_idx,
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

/// Hand off the solved angular flux to a later direction reduction, or accumulate it now.
/// For a separate transform the nodal sources of this cell and group are no longer needed.
template <std::size_t ndofs, SweepKind k>
__CRB_DEVICE_FUNC__ void
AccumulateOrStoreFlux(const double* psi,
                      CellView& cell,
                      DirectionView& direction,
                      unsigned int group_idx,
                      std::uint32_t num_moments,
                      const Arguments<k>& args,
                      double* angular)
{
  if (angular == nullptr)
    ComputePhi<ndofs, k>(psi, cell, direction, group_idx, num_moments, args);
  else
  {
    auto* group_flux = angular + group_idx;
    _Pragma("unroll") for (std::size_t i = 0; i < ndofs; ++i) group_flux[i * args.groupset_size] =
      psi[i];
  }
}

/// Template device function performing the sweep
template <std::size_t ndofs, SweepKind k, bool time_dependent = false>
__CRB_DEVICE_FUNC__ void
Sweep(const Arguments<k>& args,
      CellView& cell,
      DirectionView& direction,
      const std::uint64_t* cell_edge_data,
      const unsigned int& angle_group_idx,
      const unsigned int& group_idx,
      const std::uint32_t& num_moments,
      double* angular = nullptr)
{
  // initialize buffer
  Buffer<ndofs> buffer;
  // prepare linear system to solve
  ComputeGMS<ndofs, k, time_dependent>(buffer.A(),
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
  // solve for the angular flux
  GaussianElimination<ndofs>(buffer.A(), buffer.b());
  // save the result: the downwind flux, outflow, and scalar flux use psi at t^{n+theta}
  WritePsiToFludsAndOutflow<ndofs, k>(
    buffer.b(), cell, direction, cell_edge_data, angle_group_idx, group_idx, args);
  AccumulateOrStoreFlux<ndofs, k>(
    buffer.b(), cell, direction, group_idx, num_moments, args, angular);
  if (args.saved_psi != nullptr)
    SaveAngularFlux<ndofs, k, time_dependent>(buffer.b(), cell, angle_group_idx, args);
}

// NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

} // namespace opensn::gpu_kernel
