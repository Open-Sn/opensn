// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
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
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/quadrature_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "caribou/main.hpp"
#include <cstdint>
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
  // FLUDS
  const std::uint64_t* __restrict__ flud_index = nullptr;
  FLUDSPointerSetType flud_data;
  // Source active
  bool is_surface_source_active = false;
};

// The sweep chunks copy Arguments to device memory as bytes.
static_assert(std::is_trivially_copyable_v<Arguments<SweepKind::AAH>> and
              std::is_trivially_copyable_v<Arguments<SweepKind::CBC>>);
// CBC keeps the received-chain addresses in boundary_offset, so it adds no field to the shared
// record. Only the FLUDS pointer sets differ between AAH and CBC.
static_assert(sizeof(Arguments<SweepKind::CBC>) - sizeof(CBCD_FLUDSPointerSet) ==
              sizeof(Arguments<SweepKind::AAH>) - sizeof(AAHD_FLUDSPointerSet));

} // namespace opensn::gpu_kernel
