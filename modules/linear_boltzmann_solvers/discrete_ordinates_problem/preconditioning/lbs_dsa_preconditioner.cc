// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/preconditioning/lbs_shell_operations.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/device_krylov.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/wgdsa.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/tgdsa.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/diffusion/diffusion_mip_solver.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "caliper/cali.h"
#include <algorithm>
#include <cstdint>
#include <optional>
#include <span>
#include <string_view>
#include <utility>
#include <vector>

namespace opensn
{

namespace
{

/**
 * Applies WGDSA/TGDSA to the groupset vector `phi_input` (flux moments followed by the lagged
 * angular unknowns) and writes the result to `pc_output`, which may be `phi_input`. The flux part
 * is accelerated in place in `pc_output`. The scalar-flux correction is also applied, as an
 * isotropic angular correction, to the lagged boundary angular fluxes.
 */
void
ApplyDSAPreconditioner(WGSContext& gs_context, Vec phi_input, Vec pc_output)
{
  DiscreteOrdinatesProblem& do_problem = gs_context.do_problem;
  LBSGroupset& groupset = gs_context.groupset;

  const auto full_size =
    do_problem.GetPhiNewLocal().GetBlockSize(do_problem.GetFluxBlock(groupset));
  bool packed = false;
  auto block_size = full_size;
#ifdef __OPENSN_WITH_GPU__
  const auto& layout = do_problem.GetFluxMomentLayout();
  const auto nodes = layout.GetNumLocalNodes();
  const auto groups = groupset.GetNumGroups();
  const auto node_stride = layout.GetMomentStride(groupset.first_group) * layout.GetNumMoments();
  packed = gs_context.device_krylov and groupset.apply_wgdsa and not groupset.apply_tgdsa and
           not groupset.wgdsa_group_solvers.empty() and layout.GetNumMoments() > 1 and
           node_stride * nodes == full_size and
           (nodes == 0 or layout.MapBlockDOF(0, 0, groupset.first_group) == 0) and
           nodes * groups <= 0xffff'ffffU;
  if (packed)
  {
    VecType type = nullptr;
    PetscBool bound = PETSC_FALSE;
    OpenSnPETScCall(VecGetType(pc_output, &type));
    OpenSnPETScCall(VecBoundToCPU(pc_output, &bound));
    packed = not bound and type != nullptr and
             (std::string_view(type) == VECSEQCUDA or std::string_view(type) == VECMPICUDA);
    if (packed)
      block_size = nodes * groups;
  }
#endif
  // Index of the last flux entry; the delayed angular unknowns follow it.
  const auto last_flux_index = static_cast<int64_t>(block_size) - 1;
  // Device Krylov vectors are copied to one host buffer of the context, which the preconditioner
  // updates in place and copies back. A host checkout of a device vector would allocate a pinned
  // host copy of every Krylov vector.
  const bool staged = gs_context.device_krylov;
  const bool in_place = staged or phi_input == pc_output;

  // Each checkout is guarded as soon as it succeeds, so an exception below restores every borrowed
  // array. In place, the input is the output array and is not checked out separately.
  std::optional<ScopedVecArray<false>> output_checkout;
  std::optional<ScopedVecArray<true>> input_checkout;
  PetscScalar* output = nullptr;
  if (staged)
  {
    PetscInt local_size = 0;
    OpenSnPETScCall(VecGetLocalSize(phi_input, &local_size));
    OpenSnLogicalErrorIf(std::cmp_less(local_size, full_size),
                         "DSA input is smaller than its flux block.");
    gs_context.krylov_in.resize(static_cast<size_t>(local_size) - full_size + block_size);
#ifdef __OPENSN_WITH_GPU__
    if (packed)
    {
      // Preserve the higher moments entirely on device for distinct PETSc vectors.
      if (phi_input != pc_output)
        OpenSnPETScCall(VecCopy(phi_input, pc_output));
      CopyDSAEntries(pc_output, gs_context.krylov_in, nodes, groups, node_stride, true);
    }
    else
#endif
      CopyVecToHost(phi_input, gs_context.krylov_in);
    output = gs_context.krylov_in.data();
  }
  else
  {
    output_checkout.emplace(pc_output);
    if (not in_place)
      input_checkout.emplace(phi_input);
    output = output_checkout->Get();
  }
  const PetscScalar* input = in_place ? output : input_checkout->Get();

  const std::span<double> phi(output, block_size);
  if (not in_place)
    std::copy_n(input, block_size, phi.begin());
  // The lagged angular fluxes of the input, which the WGDSA source and the correction use.
  if (groupset.angle_agg)
  {
    auto index = last_flux_index;
    groupset.angle_agg->SetNewDelayedAngularDOFsFromArray(index, input);
  }

  const bool correct_delayed_psi =
    groupset.angle_agg and groupset.angle_agg->GetNumDelayedAngularDOFs().second > 0;
  // Change of the flux by the acceleration. In place, the input is overwritten, so keep it.
  std::vector<double> delta_phi;
  if (correct_delayed_psi and in_place)
    delta_phi.assign(phi.begin(), phi.end());

  // Apply WGDSA
  if (groupset.apply_wgdsa)
  {
    CALI_CXX_MARK_SCOPE("Acceleration/WGDSA");

    if (packed)
      WGDSA::ApplyPacked(do_problem, groupset, phi);
    else
      WGDSA::Apply(do_problem, groupset, phi, false, phi);
  }
  // Apply TGDSA
  if (groupset.apply_tgdsa)
  {
    CALI_CXX_MARK_SCOPE("Acceleration/TGDSA");

    std::vector<double> delta_phi_local;
    TGDSA::AssembleDeltaPhiVector(do_problem, groupset, phi, delta_phi_local);

    groupset.tgdsa_solver->Assemble_b(delta_phi_local);
    groupset.tgdsa_solver->Solve(delta_phi_local);

    TGDSA::DisassembleDeltaPhiVector(do_problem, groupset, delta_phi_local, phi);
  }

  if (correct_delayed_psi)
  {
    if (in_place)
      for (size_t i = 0; i < block_size; ++i)
        delta_phi[i] = phi[i] - delta_phi[i];
    else
    {
      delta_phi.resize(block_size);
      for (size_t i = 0; i < block_size; ++i)
        delta_phi[i] = phi[i] - input[i];
    }
    ApplyDSACorrectionToDelayedAngularFlux(do_problem, groupset, delta_phi, packed);
  }

  if (groupset.angle_agg)
  {
    auto index = last_flux_index;
    groupset.angle_agg->AppendNewDelayedAngularDOFsToArray(index, output);
  }

  if (staged)
  {
#ifdef __OPENSN_WITH_GPU__
    if (packed)
      CopyDSAEntries(pc_output, gs_context.krylov_in, nodes, groups, node_stride, false);
    else
#endif
      CopyHostToVec(gs_context.krylov_in, {}, pc_output);
  }
  if (input_checkout)
    input_checkout->Restore();
  if (output_checkout)
    output_checkout->Restore();
}

} // namespace

PetscErrorCode
WGDSA_TGDSA_PreConditionerMult(PC pc, Vec phi_input, Vec pc_output)
{
  void* context = nullptr;
  PetscErrorCode ierr = PCShellGetContext(pc, static_cast<void*>(&context));
  if (ierr != PETSC_SUCCESS)
    return ierr;

  ApplyDSAPreconditioner(*static_cast<WGSContext*>(context), phi_input, pc_output);
  return PETSC_SUCCESS;
}

PetscErrorCode
WGDSA_TGDSA_PreConditionerMult2(WGSContext& gs_context_ptr, Vec phi_input, Vec pc_output)
{
  ApplyDSAPreconditioner(gs_context_ptr, phi_input, pc_output);
  return PETSC_SUCCESS;
}

} // namespace opensn
