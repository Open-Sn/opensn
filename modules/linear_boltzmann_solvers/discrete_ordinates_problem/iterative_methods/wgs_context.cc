// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/device_krylov.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/utils/error.h"
#include "framework/logging/log.h"
#include "caliper/cali.h"
#include <algorithm>
#include <exception>
#include <optional>
#include <utility>

namespace opensn
{

ScopedRestore::~ScopedRestore()
{
  if (not restore_)
    return;
  try
  {
    restore_();
  }
  catch (const std::exception& error)
  {
    log.LogAllError() << "Failed to restore solver settings: " << error.what();
  }
  catch (...)
  {
    log.LogAllError() << "Failed to restore solver settings (unknown error)";
  }
}

WGSContext::WGSContext(DiscreteOrdinatesProblem& do_problem,
                       LBSGroupset& groupset,
                       const SetSourceFunction& set_source_function,
                       SourceFlags lhs_scope,
                       SourceFlags rhs_scope,
                       bool log_info)
  : LinearSystemContext(),
    do_problem(do_problem),
    groupset(groupset),
    set_source_function(set_source_function),
    log_info(log_info),
    lhs_src_scope_(lhs_scope),
    rhs_src_scope_(rhs_scope)
{
  this->residual_scale_type = ResidualScaleType::RHS_PRECONDITIONED_NORM;
}

int
WGSContext::MatrixAction(Mat& matrix, Vec& action_vector, Vec& action)
{
  CALI_CXX_MARK_SCOPE("MatrixAction");

  WGSContext* gs_context_ptr = nullptr;
  OpenSnPETScCall(MatShellGetContext(matrix, static_cast<void*>(&gs_context_ptr)));

  if (gs_context_ptr->DeviceTransportAction(action_vector, action))
  {
    // Av = [I - DLinvMS]v = v - DLinvMSv
    OpenSnPETScCall(VecAYPX(action, -1.0, action_vector));
    return 0;
  }

  auto& phi_old = do_problem.GetPhiOldLocal();
  auto& phi_new = do_problem.GetPhiNewLocal();
  const auto block = do_problem.GetFluxBlock(groupset);
  const auto block_size = phi_old.GetBlockSize(block);
  // Index of the last flux entry; the delayed angular unknowns follow it.
  const auto last_flux_index = static_cast<int64_t>(block_size) - 1;

  // Each checkout is guarded as soon as it succeeds, so an exception below restores every borrowed
  // array. The guards outlive the block overrides, which are released first.
  // Device Krylov vectors are staged through host buffers, so PETSc never allocates host storage
  // for them.
  std::optional<ScopedVecArray<true>> v_checkout;
  std::optional<ScopedVecArray<false>> av_checkout;
  const PetscScalar* v = nullptr;
  PetscScalar* av = nullptr;
  if (device_krylov)
  {
    const auto size = block_size + delayed_staging.size();
    krylov_in.resize(size);
    krylov_out.resize(size);
    CopyVecToHost(action_vector, krylov_in);
    v = krylov_in.data();
    av = krylov_out.data();
  }
  else
  {
    v_checkout.emplace(action_vector);
    av_checkout.emplace(action);
    v = v_checkout->Get();
    av = av_checkout->Get();
  }
  {
    // The flux part of the Krylov vector is the groupset's phi_old, and the sweep writes the flux
    // part of the action directly. Sources go to scratch so that q is left unchanged.
    const GroupsetBlockedVector::ScopedBlockOverride phi_old_override(
      phi_old, block, std::span<const double>(v, block_size));
    const GroupsetBlockedVector::ScopedBlockOverride phi_new_override(
      phi_new, block, std::span<double>(av, block_size));
    const auto q_override = gs_context_ptr->RedirectSourceMoments(true);

    if (groupset.angle_agg)
    {
      auto index = last_flux_index;
      groupset.angle_agg->SetOldDelayedAngularDOFsFromArray(index, v);
    }

    // Setting the source using updated phi_old. The redirected destination starts at zero, so the
    // GPU, if it builds the sources, does not need its host values.
    {
      CALI_CXX_MARK_SCOPE("Source");
      SourceFlags scope = lhs_src_scope_;
      if (const auto device_flags = gs_context_ptr->DeviceSourceFlags(); not device_flags.Empty())
        scope |= device_flags | ZERO_SOURCE_DESTINATION;
      set_source_function(groupset,
                          do_problem.GetQMomentsLocal().Blocks(),
                          do_problem.GetPhiOldLocal().ConstBlocks(),
                          scope);
    }

    // Disable RHS time term in Krylov operator
    if (auto* sweep_ctx = dynamic_cast<SweepWGSContext*>(gs_context_ptr);
        sweep_ctx and sweep_ctx->sweep_chunk->IsTimeDependent())
      sweep_ctx->sweep_chunk->IncludeRHSTimeTerm(false);

    // Apply transport operator
    gs_context_ptr->ApplyInverseTransportOperator(lhs_src_scope_);

    if (groupset.angle_agg)
    {
      auto index = last_flux_index;
      groupset.angle_agg->AppendNewDelayedAngularDOFsToArray(index, av);
    }
  }
  if (device_krylov)
    CopyHostToVec(krylov_out, {}, action);
  else
  {
    av_checkout->Restore();
    v_checkout->Restore();
  }

  // Computing action
  // A  = [I - DLinvMS]
  // Av = [I - DLinvMS]v
  //    = v - DLinvMSv
  OpenSnPETScCall(VecAYPX(action, -1.0, action_vector));

  return 0;
}

bool
WGSContext::DeviceTransportAction(Vec action_vector, Vec action)
{
  if (not device_krylov or not KeepsSweepFluxOnDevice() or
      not do_problem.IsBuiltinSource(set_source_function) or
      not UseDeviceSourceMoments(do_problem.UseGPUs()) or
      not do_problem.SupportsDeviceSourceMoments(lhs_src_scope_))
    return false;

  const auto block = do_problem.GetFluxBlock(groupset);
  const auto block_size = do_problem.GetPhiOldLocal().GetBlockSize(block);
  const auto num_delayed = delayed_staging.size();

  // Input. The flux part stays on the device for the source kernel. The delayed unknowns are
  // host data of the angle aggregation.
  {
    const PetscScalar* v = nullptr;
    PetscMemType mtype = PETSC_MEMTYPE_HOST;
    OpenSnPETScCall(VecGetArrayReadAndMemType(action_vector, &v, &mtype));
    if (not PetscMemTypeDevice(mtype))
    {
      OpenSnPETScCall(VecRestoreArrayReadAndMemType(action_vector, &v));
      return false;
    }
    try
    {
      if (groupset.angle_agg and num_delayed > 0)
      {
        CopyDeviceToHostArray(delayed_staging.data(), v + block_size, num_delayed);
        int64_t index = -1;
        groupset.angle_agg->SetOldDelayedAngularDOFsFromArray(index, delayed_staging.data());
      }
      CALI_CXX_MARK_SCOPE("Source");
      const bool built = do_problem.BuildSourceMomentsOnDevice(
        groupset, do_problem.GetPhiOldLocal().ConstBlocks(), lhs_src_scope_, v);
      OpenSnLogicalErrorIf(not built,
                           "WGSContext::DeviceTransportAction: the GPU did not build the sources.");
    }
    catch (...)
    {
      static_cast<void>(VecRestoreArrayReadAndMemType(action_vector, &v));
      throw;
    }
    OpenSnPETScCall(VecRestoreArrayReadAndMemType(action_vector, &v));
  }

  // Sweep, keeping the destination flux on the device.
  if (auto* sweep_ctx = dynamic_cast<SweepWGSContext*>(this);
      sweep_ctx and sweep_ctx->sweep_chunk->IsTimeDependent())
    sweep_ctx->sweep_chunk->IncludeRHSTimeTerm(false);
  ApplyInverseTransportOperatorOnDevice(lhs_src_scope_);
  CopySweepResultToDeviceVec(action);
  return true;
}

bool
WGSContext::KeepsSweepFluxOnDevice() const
{
  return do_problem.UseGPUs() and not do_problem.GetOptions().deterministic_sweeps;
}

void
WGSContext::ApplyInverseTransportOperatorOnDevice(SourceFlags scope)
{
  OpenSnLogicalErrorIf(not KeepsSweepFluxOnDevice(),
                       "WGSContext::ApplyInverseTransportOperatorOnDevice needs a GPU problem "
                       "without deterministic sweeps.");
  do_problem.SetSweepFluxOnDevice(do_problem.GetFluxBlock(groupset));
  try
  {
    ApplyInverseTransportOperator(scope);
  }
  catch (...)
  {
    do_problem.SetSweepFluxOnDevice(std::nullopt);
    throw;
  }
  do_problem.SetSweepFluxOnDevice(std::nullopt);
}

void
WGSContext::CopySweepResultToDeviceVec(Vec out)
{
  const auto block = do_problem.GetFluxBlock(groupset);
  const auto block_size = do_problem.GetPhiOldLocal().GetBlockSize(block);
  const auto num_delayed = delayed_staging.size();
  ScopedDeviceVecArray<false> out_array(out);
  CopyDeviceToDeviceArray(out_array.Get(), do_problem.GetPhiBlockDevicePtr(block), block_size);
  if (groupset.angle_agg and num_delayed > 0)
  {
    int64_t index = -1;
    groupset.angle_agg->AppendNewDelayedAngularDOFsToArray(index, delayed_staging.data());
    CopyHostToDeviceArray(out_array.Get() + block_size, delayed_staging.data(), num_delayed);
  }
  out_array.Restore();
}

std::span<double>
WGSContext::SourceRedirectTarget(std::size_t block, bool zero)
{
  const auto owned = std::as_const(do_problem.GetQMomentsLocal()).Block(block);
  const auto scratch = GetSourceScratch(owned.size());
  if (zero)
    std::fill(scratch.begin(), scratch.end(), 0.0);
  else
    std::copy(owned.begin(), owned.end(), scratch.begin());
  return scratch;
}

GroupsetBlockedVector::ScopedBlockOverride
WGSContext::RedirectSourceMoments(bool zero)
{
  const auto block = do_problem.GetFluxBlock(groupset);
  const auto scratch = SourceRedirectTarget(block, zero);
  return {do_problem.GetQMomentsLocal(), block, scratch};
}

void
WGSContext::RedirectSourceMoments(bool zero,
                                  std::optional<GroupsetBlockedVector::ScopedBlockOverride>& guard)
{
  const auto block = do_problem.GetFluxBlock(groupset);
  const auto scratch = SourceRedirectTarget(block, zero);
  guard.emplace(do_problem.GetQMomentsLocal(), block, scratch);
}

SourceFlags
WGSContext::DeviceSourceFlags() const
{
  if (UseDeviceSourceMoments(do_problem.UseGPUs()) and
      do_problem.IsBuiltinSource(set_source_function) and
      do_problem.GetQMomentsLocal().IsRedirected())
    return BUILD_SOURCE_MOMENTS_ON_DEVICE;
  return {};
}

std::span<double>
WGSContext::GetSourceScratch(std::size_t size)
{
  // Allocate the exact size rather than through resize, whose growth policy may reserve more.
  if (source_scratch_.size() < size)
    source_scratch_ = std::vector<double>(size, 0.0);
  return {source_scratch_.data(), size};
}

void
WGSContext::ReleaseSourceScratch()
{
  source_scratch_ = std::vector<double>();
  do_problem.FreeMassWeightedSource();
}

ScopedRestore
WGSContext::OverrideSourceScopes(DiscreteOrdinatesProblem& do_problem,
                                 const SourceScopeModifier& modify)
{
  struct SavedScopes
  {
    std::shared_ptr<WGSContext> context;
    SourceFlags lhs_scope;
    SourceFlags rhs_scope;
  };
  std::vector<SavedScopes> saved;
  for (size_t gsid = 0; gsid < do_problem.GetNumWGSSolvers(); ++gsid)
  {
    auto context =
      std::dynamic_pointer_cast<WGSContext>(do_problem.GetWGSSolver(gsid)->GetContext());
    OpenSnLogicalErrorIf(not context, "OverrideSourceScopes: WGS solver has no WGS context.");
    saved.push_back({context, context->lhs_src_scope_, context->rhs_src_scope_});
  }

  // Create the guard first so that the scopes are restored even if `modify` throws.
  ScopedRestore scopes(
    [saved]
    {
      for (const auto& entry : saved)
      {
        entry.context->lhs_src_scope_ = entry.lhs_scope;
        entry.context->rhs_src_scope_ = entry.rhs_scope;
      }
    });
  for (const auto& entry : saved)
    modify(entry.context->lhs_src_scope_, entry.context->rhs_src_scope_);
  return scopes;
}

} // namespace opensn
