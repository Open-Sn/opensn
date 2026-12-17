// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/gpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_structs.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/aahd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_structs.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/mesh_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/total_xs_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/quadrature_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "framework/utils/error.h"
#include "caribou/main.hpp"
#include <cstdint>
#include <string>
#include <type_traits>

namespace crb = caribou;

namespace opensn::gpu_kernel
{

consteval bool
to_bool(SweepKind k)
{
  return k == SweepKind::AAH;
}

/// Arguments for AAHD and CBCD kernels
template <SweepKind k>
struct Arguments
{
  using AngleSetType = std::conditional_t<to_bool(k), AAHD_AngleSet, CBCD_AngleSet>;
  using FLUDSType = std::conditional_t<to_bool(k), AAHD_FLUDS, CBCD_FLUDS>;
  using FLUDSPointerSetType =
    std::conditional_t<to_bool(k), AAHD_FLUDSPointerSet, CBCD_FLUDSPointerSet>;

  Arguments(DiscreteOrdinatesProblem& problem,
            const LBSGroupset& groupset,
            AngleSetType& angle_set,
            FLUDSType& fluds,
            bool is_active)
    : boundary(problem.GetBoundaryCarrier()->GetDevicePtr(groupset.id)),
      directions(angle_set.GetDeviceAngleIndices()),
      angleset_size(angle_set.GetNumAngles()),
      phi_groupset_base(problem.GetFluxMomentLayout().GetBlockOffset(
        problem.GetFluxMomentLayout().GetGroupBlock(groupset.first_group))),
      phi_moment_stride(problem.GetFluxMomentLayout().GetMomentStride(groupset.first_group)),
      groupset_start(groupset.first_group),
      groupset_size(groupset.GetNumGroups()),
      is_surface_source_active(is_active)
  {
    // The inverse velocities of a block follow its total cross sections, so they are offset by the
    // group count of the carrier, not that of the problem.
    const auto* total_xs = problem.GetTotalXSCarrier();
    OpenSnLogicalErrorIf(total_xs == nullptr, "Device sweeps require the total cross sections.");
    xs_num_groups = total_xs->GetNumGroups();
    // Get mesh and quadrature data
    auto* mesh = problem.GetMeshCarrier();
    mesh_data = mesh->GetDevicePtr();
    auto quadrature = groupset.quad_carrier;
    quad_data = quadrature->GetDevicePtr();
    // Copy source moment and destination phi data to GPU
    auto* src = problem.GetSourceMomentsPinner();
    src_moment = src->GetDevicePtr();
    DeviceVectorMirror<double>* scalar_flux = problem.GetPhiPinner();
    phi = scalar_flux->GetDevicePtr();
    if (const auto flux = problem.GetDeviceWGSSweepFlux(); not flux.empty())
    {
      // The source still uses the full layout. The destination starts at the active block.
      src_moment += phi_groupset_base;
      phi_groupset_base = 0;
      phi = flux.data();
    }
    // Copy groupset data to GPU
    if constexpr (k == SweepKind::AAH)
      boundary_offset = angle_set.GetDeviceBoudnaryOffset();
    else
      boundary_offset = fluds.GetDeviceChainAddresses();
    // Copy FLUDS data to GPU and retrieve the pointer set
    flud_data = fluds.GetDevicePointerSet();
    flud_index = fluds.GetCommonData().GetDeviceIndex();
    // Copy surface source active
  }

  /**
   * Get the addresses of the received chains (CBC only).
   * \return Device pointer to one encoded address per chain.
   */
  __CRB_DEVICE_FUNC__ double* GetChainAddresses() const
    requires(k == SweepKind::CBC)
  {
    return boundary_offset;
  }

  // Mesh and quadrature
  const char* __restrict__ mesh_data = nullptr;
  const char* __restrict__ quad_data = nullptr;
  // Source moments and phi
  const double* __restrict__ src_moment = nullptr;
  double* __restrict__ phi = nullptr;
  // Boundary
  double* __restrict__ boundary = nullptr;
  // Angle set
  const std::uint32_t* __restrict__ directions = nullptr;
  /// AAH boundary offsets or the CBC addresses of received chains.
  std::conditional_t<to_bool(k), const std::uint64_t*, double*> __restrict__ boundary_offset =
    nullptr;
  std::uint32_t angleset_size = 0;
  // Group set
  /// Flux-moment index of node 0, moment 0, and the groupset's first group.
  std::uint64_t phi_groupset_base = 0;
  /// Flux-moment index distance between consecutive moments of the groupset.
  std::uint64_t phi_moment_stride = 0;
  std::uint32_t groupset_start = 0;
  std::uint32_t groupset_size = 0;
  /**
   * Groups of each block in a cell's total cross sections (TotalXSCarrier::GetNumGroups()). The
   * inverse velocity of group g is at xs_num_groups + g. Not for source or moment indexing.
   */
  std::uint64_t xs_num_groups = 0;
  // FLUDS
  const std::uint64_t* __restrict__ flud_index = nullptr;
  FLUDSPointerSetType flud_data;
  // Source active
  bool is_surface_source_active = false;
  /**
   * \name Angular-flux storage
   * Device copy of the groupset's angular flux (GpuPsiLocalStorage), laid out cell > angle set >
   * node > direction > group. Group g of the angle set's direction k at node i of a cell with
   * O_c preceding nodes is at O_c * psi_stride + psi_angleset_offset * N_c + i * n * G + k * G + g,
   * where n * G is the FLUDS stride. Set by the sweep chunk, not by the constructor.
   * \{
   */
  /**
   * Angular flux to write, or nullptr when the sweep writes none. The last sweep of a time step
   * writes psi^{n+1} over psi_old, so the two pointers can be equal and are not restrict.
   */
  double* saved_psi = nullptr;
  /// Angular flux psi^n at the start of the time step (time-dependent sweeps only).
  const double* psi_old = nullptr;
  /// Values per node of the groupset: directions times groups.
  std::uint64_t psi_stride = 0;
  /// Directions of the angle sets before this one, times the groups of the groupset.
  std::uint64_t psi_angleset_offset = 0;
  /** \} */
  /**
   * \name Time-dependent sweeps
   * \{
   */
  /// Theta of the theta scheme.
  double theta = 1.0;
  /// 1 / (theta * dt). Group g's time absorption is tau = inv_velocity[g] / (theta * dt).
  double inv_theta_dt = 0.0;
  /// Whether the source includes tau * psi_old.
  bool include_rhs_time_term = false;
  /** \} */
};

/// Return `psi` as GPU storage, which every device sweep chunk writes. Throws std::logic_error if
/// not.
inline GpuPsiLocalStorage&
AsGpuPsiLocalStorage(PsiLocalStorage& psi)
{
  auto* gpu_psi = dynamic_cast<GpuPsiLocalStorage*>(&psi);
  OpenSnLogicalErrorIf(gpu_psi == nullptr, "Device sweep chunks require GPU angular-flux storage.");
  return *gpu_psi;
}

/**
 * Check that the angular-flux storage numbers the nodes of the local cells as the mesh carrier
 * does, since the kernels address the storage with MeshCarrier::saved_psi_offset.
 */
inline void
CheckAngularFluxCellOffsets(DiscreteOrdinatesProblem& problem, const PsiLocalStorage& psi)
{
  const auto& saved_psi_offset = problem.GetMeshCarrier()->saved_psi_offset;
  std::size_t position = 0;
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
  {
    OpenSnLogicalErrorIf(position >= saved_psi_offset.size() or
                           saved_psi_offset[position] != psi.GetCellNodeOffset(cell->local_id),
                         "The angular-flux storage and the device mesh number the nodes of cell " +
                           std::to_string(cell->local_id) + " differently.");
    ++position;
  }
}

/**
 * Set the angular-flux fields of a sweep's arguments, and for a time-dependent sweep its
 * theta-scheme fields.
 *
 * \param args Arguments to update.
 * \param problem Problem that owns the angular-flux storage. In a time-dependent sweep it holds
 *        psi^n.
 * \param store Storage that the sweep writes, with the layout of the problem's, or nullptr.
 * \param groupset_id Groupset of the sweep.
 * \param first_direction First direction of the angle set, which gives its storage offset.
 * \param time_dependent Whether the sweep solves a step of the theta scheme.
 * \param include_rhs_time_term Whether the source includes tau * psi_old.
 */
template <SweepKind k>
void
SetAngularFluxArguments(Arguments<k>& args,
                        DiscreteOrdinatesProblem& problem,
                        PsiLocalStorage* store,
                        std::size_t groupset_id,
                        std::uint32_t first_direction,
                        bool time_dependent,
                        bool include_rhs_time_term)
{
  auto& psi = AsGpuPsiLocalStorage(problem.GetPsiNewLocal());
  args.saved_psi =
    store != nullptr ? AsGpuPsiLocalStorage(*store).GetDeviceData(groupset_id) : nullptr;
  args.psi_stride = psi.GetGroupsetStride(groupset_id);
  args.psi_angleset_offset = psi.GetAngleSetOffset(groupset_id, first_direction);
  args.psi_old = nullptr;
  args.theta = 1.0;
  args.inv_theta_dt = 0.0;
  args.include_rhs_time_term = false;
  if (time_dependent)
  {
    OpenSnLogicalErrorIf(psi.GetDeviceData(groupset_id) == nullptr and psi.Size(groupset_id) > 0,
                         "A time-dependent device sweep requires the angular-flux storage.");
    args.psi_old = psi.GetDeviceData(groupset_id);
    args.theta = problem.GetTheta();
    args.inv_theta_dt = 1.0 / (problem.GetTheta() * problem.GetTimeStep());
    args.include_rhs_time_term = include_rhs_time_term;
  }
}
static_assert(std::is_trivially_copyable_v<Arguments<SweepKind::AAH>> and
              std::is_trivially_copyable_v<Arguments<SweepKind::CBC>>);
static_assert(sizeof(Arguments<SweepKind::CBC>) - sizeof(CBCD_FLUDSPointerSet) ==
              sizeof(Arguments<SweepKind::AAH>) - sizeof(AAHD_FLUDSPointerSet));

} // namespace opensn::gpu_kernel
