// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/interpolator/interp_xs.h"
#include <algorithm>
#include <array>
#include <stdexcept>
#include <string>
#include <utility>

namespace opensn
{

namespace
{

constexpr std::array<XSSlot, 6> DERIVED_SLOTS = {XSSlot::SIGMA_TR,
                                                 XSSlot::DIFFUSION_COEFF,
                                                 XSSlot::ADJOINT_SIGMA_TR,
                                                 XSSlot::ADJOINT_DIFFUSION_COEFF,
                                                 XSSlot::SIGMA_R,
                                                 XSSlot::SIGMA_S_GTOG};

/// Interpolated transfer values with the patterns and offsets that describe them.
struct TransferData
{
  std::vector<std::shared_ptr<const SparsityPattern>> patterns;
  std::vector<std::size_t> offsets;
  std::vector<double> values;
};

/// One interpolated transfer moment with its pattern.
struct MomentData
{
  std::shared_ptr<const SparsityPattern> pattern;
  std::vector<double> values;
};

XSProperties
MakeProperties(const std::shared_ptr<Interpolator>& interpolator)
{
  if (not interpolator)
    throw std::invalid_argument("InterpXS: the interpolator is null.");
  auto properties = interpolator->GetReference().GetProperties();
  properties.num_precursors = interpolator->GetNumPrecursors();
  properties.adjoint = false;
  return properties;
}

} // namespace

InterpXS::InterpXS(std::shared_ptr<Interpolator> interpolator, std::span<const double> state_point)
  : MultiGroupXS(MakeProperties(interpolator)),
    interpolator_(std::move(interpolator)),
    state_point_(state_point.begin(), state_point.end())
{
  interpolator_->CheckStatePoint(state_point_);
}

XSSpan<double>
InterpXS::Get1D(const XSSlot slot) const
{
  if (std::find(DERIVED_SLOTS.begin(), DERIVED_SLOTS.end(), slot) != DERIVED_SLOTS.end() and
      not DiffusionInitialized())
    throw std::logic_error("InterpXS: the interpolated cross sections have no transport, "
                           "diffusion, removal or within-group scattering values.");
  const auto& layout = interpolator_->GetLayout();
  const auto size = layout.SlotSize(slot);
  if (size == 0)
    return {};
  return XSSpan<double>::Owning(
    interpolator_->Evaluate(state_point_, layout.SlotOffset(slot), size));
}

XSSpan<double>
InterpXS::CustomXS(const std::size_t k) const
{
  const auto& layout = interpolator_->GetLayout();
  return XSSpan<double>::Owning(
    interpolator_->Evaluate(state_point_, layout.CustomOffset(k), layout.num_groups));
}

TransferMatricesView
InterpXS::TransferMatrices(const bool adjoint) const
{
  const auto& layout = interpolator_->GetLayout();
  if (adjoint and not layout.has_transposes)
    return {};
  auto data = std::make_shared<TransferData>();
  data->patterns = interpolator_->GetReference().GetTransferPatterns(adjoint);
  data->offsets = layout.moment_offsets;
  data->values =
    interpolator_->Evaluate(state_point_,
                            adjoint ? layout.transposed_transfer_offset : layout.transfer_offset,
                            layout.GetTransferSize());
  const auto* patterns = data->patterns.data();
  const auto* offsets = data->offsets.data();
  const auto num_moments = data->patterns.size();
  const auto* values = data->values.data();
  return {patterns, offsets, num_moments, values, std::move(data)};
}

SparseMatrixView
InterpXS::TransferMatrix(const unsigned int ell, const bool adjoint) const
{
  const auto& layout = interpolator_->GetLayout();
  const auto& patterns = interpolator_->GetReference().GetTransferPatterns(adjoint);
  if (ell >= patterns.size())
    throw std::out_of_range("InterpXS: transfer matrix " + std::to_string(ell) +
                            " is out of range for " + std::to_string(patterns.size()) +
                            " matrices.");
  auto data = std::make_shared<MomentData>();
  data->pattern = patterns[ell];
  const auto base = adjoint ? layout.transposed_transfer_offset : layout.transfer_offset;
  data->values = interpolator_->Evaluate(
    state_point_, base + layout.moment_offsets[ell], data->pattern->GetNNZ());
  const auto* pattern = data->pattern.get();
  const auto* values = data->values.data();
  return {pattern, values, std::move(data)};
}

DenseMatrixView
InterpXS::ProductionMatrix(const bool adjoint) const
{
  const auto& layout = interpolator_->GetLayout();
  if (layout.production_size == 0 or (adjoint and not layout.has_transposes))
    return {};
  auto values = std::make_shared<std::vector<double>>(interpolator_->Evaluate(
    state_point_,
    adjoint ? layout.transposed_production_offset : layout.production_offset,
    layout.production_size));
  const auto* data = values->data();
  return {data, layout.num_groups, layout.num_groups, std::move(values)};
}

XSSpan<MultiGroupXS::Precursor>
InterpXS::Precursors() const
{
  return XSSpan<Precursor>::Owning(interpolator_->EvaluatePrecursors(state_point_));
}

void
InterpXS::EnsureTransposes()
{
  interpolator_->EnsureTransposes();
}

} // namespace opensn
