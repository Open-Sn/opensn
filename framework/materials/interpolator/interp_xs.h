// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/materials/interpolator/interpolator.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include <memory>
#include <span>
#include <vector>

namespace opensn
{

/**
 * Cross sections at one state point of an interpolator, computed at each access.
 *
 * Every getter interpolates the values it returns and returns an owning view, which stays valid
 * after this object, and its interpolator, are destroyed. Transfer matrices use the union
 * sparsity pattern of the interpolator. The derived values (transport cross sections, diffusion
 * coefficients, removal and within-group scattering) are interpolated like the rest. The
 * precursors are those of Interpolator::EvaluatePrecursors.
 *
 * The properties are those of the interpolator's cross sections, with the number of precursors of
 * the interpolator. SetAdjointMode(true) builds the transposes in the shared interpolator, so they
 * then exist for every InterpXS that uses it.
 *
 * Each access allocates and interpolates, so it costs more than reading a PointwiseXS. Copies
 * share the interpolator. Nothing here is collective.
 */
class InterpXS : public MultiGroupXS
{
public:
  /**
   * \param interpolator The interpolator; shared, and kept alive by this object.
   * \param state_point The state point, one coordinate per grid dimension.
   * \throws std::invalid_argument If the interpolator is null or the state point does not have one
   *         coordinate per grid dimension.
   * \throws std::out_of_range If the state point is outside the grid.
   */
  InterpXS(std::shared_ptr<Interpolator> interpolator, std::span<const double> state_point);

  InterpXS(const InterpXS&) = default;
  InterpXS(InterpXS&&) noexcept = default;
  InterpXS& operator=(const InterpXS&) = default;
  InterpXS& operator=(InterpXS&&) noexcept = default;
  ~InterpXS() override = default;

  std::span<const double> GetStatePoint() const { return state_point_; }

  const Interpolator& GetInterpolator() const { return *interpolator_; }

protected:
  /// \throws std::logic_error For a derived value, if the interpolated cross sections lack them.
  XSSpan<double> Get1D(XSSlot slot) const override;
  XSSpan<double> CustomXS(std::size_t k) const override;
  TransferMatricesView TransferMatrices(bool adjoint) const override;
  SparseMatrixView TransferMatrix(unsigned int ell, bool adjoint) const override;
  DenseMatrixView ProductionMatrix(bool adjoint) const override;
  XSSpan<Precursor> Precursors() const override;
  void EnsureTransposes() override;

private:
  std::shared_ptr<Interpolator> interpolator_;
  std::vector<double> state_point_;
};

} // namespace opensn
