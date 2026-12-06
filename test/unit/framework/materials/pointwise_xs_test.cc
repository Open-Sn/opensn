// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/pointwise_xs/pointwise_xs.h"
#include <gtest/gtest.h>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

using Matrix = std::vector<std::vector<double>>;

// A two-group material whose values, and the values derived from them, are exact in binary.
// Transfer matrices are [to group][from group]. Row 0 of S0 is given column 1 first, so the
// storage order differs from ascending column order.
XSData
TwoGroupData()
{
  XSData data;
  data.properties.num_groups = 2;
  data.properties.scattering_order = 1;
  data.properties.is_fissionable = true;
  data.sigma_t = {1.0, 2.0};
  data.sigma_a = {0.375, 0.75};
  data.inv_velocity = {0.5, 0.25};
  data.sigma_f = {0.125, 0.25};
  data.nu_sigma_f = {0.3125, 0.625};
  data.chi = {0.75, 0.25};
  data.production_matrix = {{0.234375, 0.46875}, {0.078125, 0.15625}};
  data.custom_xs["heating"] = {4.0, 8.0};

  SparseMatrix S0(2, 2);
  S0.Insert(0, 1, 0.25);
  S0.Insert(0, 0, 0.5);
  S0.Insert(1, 0, 0.125);
  S0.Insert(1, 1, 1.0);
  SparseMatrix S1(2, 2);
  S1.Insert(0, 0, 0.0625);
  S1.Insert(1, 0, 0.03125);
  S1.Insert(1, 1, 0.25);
  data.transfer_matrices = {S0, S1};
  return data;
}

Matrix
Dense(const SparseMatrixView& matrix)
{
  Matrix dense(matrix.GetNumRows(), std::vector<double>(matrix.GetNumCols(), 0.0));
  for (std::size_t i = 0; i < matrix.GetNumRows(); ++i)
    for (const auto& [row, col, value] : matrix.Row(i))
      dense[row][col] = value;
  return dense;
}

Matrix
Transposed(const Matrix& matrix)
{
  Matrix result(matrix.front().size(), std::vector<double>(matrix.size()));
  for (std::size_t i = 0; i < matrix.size(); ++i)
    for (std::size_t j = 0; j < matrix[i].size(); ++j)
      result[j][i] = matrix[i][j];
  return result;
}

const Matrix S0_DENSE = {{0.5, 0.25}, {0.125, 1.0}};
const Matrix S1_DENSE = {{0.0625, 0.0}, {0.03125, 0.25}};

// The derived values of TwoGroupData, scaled by `factor`. sigma_1 is the column sum of S1 in
// forward mode and its row sum in adjoint mode.
void
ExpectDerived(const MultiGroupXS& xs, const double factor)
{
  const std::vector<double> sigma_tr = {factor * 1.0 - factor * 0.09375,
                                        factor * 2.0 - factor * 0.25};
  const std::vector<double> adjoint_sigma_tr = {factor * 1.0 - factor * 0.0625,
                                                factor * 2.0 - factor * 0.28125};
  for (std::size_t g = 0; g < 2; ++g)
  {
    EXPECT_DOUBLE_EQ(xs.GetSigmaTransport(false)[g], sigma_tr[g]) << g;
    EXPECT_DOUBLE_EQ(xs.GetSigmaTransport(true)[g], adjoint_sigma_tr[g]) << g;
    EXPECT_DOUBLE_EQ(xs.GetDiffusionCoefficient(false)[g], 1.0 / 3.0 / sigma_tr[g]) << g;
    EXPECT_DOUBLE_EQ(xs.GetDiffusionCoefficient(true)[g], 1.0 / 3.0 / adjoint_sigma_tr[g]) << g;
  }
  EXPECT_EQ(xs.GetSigmaSGtoG(), (std::vector<double>{factor * 0.5, factor * 1.0}));
  EXPECT_EQ(xs.GetSigmaRemoval(),
            (std::vector<double>{factor * 1.0 - factor * 0.5, factor * 2.0 - factor * 1.0}));
}

} // namespace

TEST(PointwiseXSTest, LayoutPlacesEveryItemAtItsOffset)
{
  const PointwiseXS xs(TwoGroupData());
  const auto& layout = xs.GetLayout();
  const std::size_t G = 2;

  EXPECT_EQ(layout.num_groups, G);
  EXPECT_EQ(layout.num_custom_xs, 1U);
  for (std::size_t k = 0; k < NUM_XS_SLOTS; ++k)
    EXPECT_EQ(layout.SlotOffset(static_cast<XSSlot>(k)), k * G) << k;
  EXPECT_EQ(layout.CustomOffset(0), NUM_XS_SLOTS * G);
  EXPECT_EQ(layout.production_offset, (NUM_XS_SLOTS + 1) * G);
  EXPECT_EQ(layout.production_size, G * G);
  EXPECT_EQ(layout.transfer_offset, layout.production_offset + G * G);
  EXPECT_EQ(layout.moment_offsets, (std::vector<std::size_t>{0, 4, 7}));
  EXPECT_EQ(layout.forward_size, layout.transfer_offset + 7);
  EXPECT_EQ(layout.size, layout.forward_size);
  EXPECT_FALSE(layout.has_transposes);
  ASSERT_EQ(xs.GetData().size(), layout.size);

  // Present slots: the given data and the derived values. Absent slots read as empty.
  for (const auto slot : {XSSlot::SIGMA_T,
                          XSSlot::SIGMA_A,
                          XSSlot::INV_VELOCITY,
                          XSSlot::SIGMA_F,
                          XSSlot::NU_SIGMA_F,
                          XSSlot::CHI,
                          XSSlot::SIGMA_TR,
                          XSSlot::DIFFUSION_COEFF,
                          XSSlot::ADJOINT_SIGMA_TR,
                          XSSlot::ADJOINT_DIFFUSION_COEFF,
                          XSSlot::SIGMA_R,
                          XSSlot::SIGMA_S_GTOG})
  {
    EXPECT_TRUE(layout.present[static_cast<std::size_t>(slot)]);
    EXPECT_EQ(layout.SlotSize(slot), G);
  }
  for (const auto slot : {XSSlot::ENERGY_DEPOSITION,
                          XSSlot::STOPPING_POWER,
                          XSSlot::NU_PROMPT_SIGMA_F,
                          XSSlot::NU_DELAYED_SIGMA_F})
  {
    EXPECT_FALSE(layout.present[static_cast<std::size_t>(slot)]);
    EXPECT_TRUE(xs.GetXS(slot).empty());
  }

  // The getters read the buffer at these offsets.
  const auto data = xs.GetData();
  const auto sigma_t = xs.GetSigmaTotal();
  const auto chi = xs.GetChi();
  const auto heating = xs.GetCustomXS("heating");
  const auto production = xs.GetProductionMatrix().Values();
  const auto s1 = xs.GetTransferMatrix(1).Values();
  EXPECT_EQ(sigma_t.data(), data.data() + layout.SlotOffset(XSSlot::SIGMA_T));
  EXPECT_EQ(chi.data(), data.data() + layout.SlotOffset(XSSlot::CHI));
  EXPECT_EQ(heating.data(), data.data() + layout.CustomOffset(0));
  EXPECT_EQ(production.data(), data.data() + layout.production_offset);
  EXPECT_EQ(s1.data(), data.data() + layout.transfer_offset + layout.moment_offsets[1]);
  // Transfer values are stored in the order of the given pattern.
  EXPECT_EQ(xs.GetTransferMatrix(0).Values(), (std::vector<double>{0.25, 0.5, 0.125, 1.0}));
}

TEST(PointwiseXSTest, GettersReturnTheGivenData)
{
  const PointwiseXS xs(TwoGroupData());
  EXPECT_EQ(xs.GetNumGroups(), 2U);
  EXPECT_EQ(xs.GetScatteringOrder(), 1U);
  EXPECT_TRUE(xs.IsFissionable());
  EXPECT_FALSE(xs.GetAdjointMode());
  EXPECT_TRUE(xs.DiffusionInitialized());
  EXPECT_EQ(xs.GetSigmaTotal(), (std::vector<double>{1.0, 2.0}));
  EXPECT_EQ(xs.GetSigmaAbsorption(), (std::vector<double>{0.375, 0.75}));
  EXPECT_EQ(xs.GetInverseVelocity(), (std::vector<double>{0.5, 0.25}));
  EXPECT_EQ(xs.GetSigmaFission(), (std::vector<double>{0.125, 0.25}));
  EXPECT_EQ(xs.GetNuSigmaF(), (std::vector<double>{0.3125, 0.625}));
  EXPECT_EQ(xs.GetChi(), (std::vector<double>{0.75, 0.25}));
  EXPECT_TRUE(xs.GetEnergyDeposition().empty());
  EXPECT_EQ(xs.GetCustomXSNames(), (std::vector<std::string>{"heating"}));
  EXPECT_EQ(xs.GetCustomXS("heating"), (std::vector<double>{4.0, 8.0}));
  EXPECT_EQ(xs.GetProductionMatrix(), (Matrix{{0.234375, 0.46875}, {0.078125, 0.15625}}));
  ASSERT_EQ(xs.GetTransferMatrices().size(), 2U);
  EXPECT_EQ(Dense(xs.GetTransferMatrix(0)), S0_DENSE);
  EXPECT_EQ(Dense(xs.GetTransferMatrix(1)), S1_DENSE);
  EXPECT_EQ(xs.GetTransferMatrix(0).RowIndices(0), (std::vector<std::size_t>{1, 0}));
  ExpectDerived(xs, 1.0);
}

TEST(PointwiseXSTest, AbsorptionIsEstimatedWhenAbsent)
{
  auto data = TwoGroupData();
  data.sigma_a.clear();
  const PointwiseXS xs(std::move(data));
  // sigma_a[g] = sigma_t[g] - sum over to-groups of S0[to][g].
  EXPECT_EQ(xs.GetSigmaAbsorption(), (std::vector<double>{1.0 - 0.625, 2.0 - 1.25}));

  XSData absorber;
  absorber.properties.num_groups = 1;
  absorber.sigma_t = {3.0};
  EXPECT_EQ(PointwiseXS(std::move(absorber)).GetSigmaAbsorption(), (std::vector<double>{3.0}));
}

TEST(PointwiseXSTest, InvalidSizesAreRejected)
{
  const auto Expect = [](const auto& modify)
  {
    auto data = TwoGroupData();
    modify(data);
    EXPECT_THROW(PointwiseXS{std::move(data)}, std::invalid_argument);
  };
  Expect([](XSData& data) { data.sigma_t = {1.0}; });
  Expect([](XSData& data) { data.sigma_t.clear(); });
  Expect([](XSData& data) { data.sigma_a = {1.0, 2.0, 3.0}; });
  Expect([](XSData& data) { data.chi = {1.0}; });
  Expect([](XSData& data) { data.custom_xs["bad"] = {1.0}; });
  Expect([](XSData& data) { data.production_matrix.pop_back(); });
  Expect([](XSData& data) { data.production_matrix[1] = {1.0}; });
  Expect([](XSData& data) { data.transfer_matrices.emplace_back(3, 3); });
}

TEST(PointwiseXSTest, EmptyCrossSection)
{
  const PointwiseXS xs;
  EXPECT_EQ(xs.GetNumGroups(), 0U);
  EXPECT_TRUE(xs.GetSigmaTotal().empty());
  EXPECT_TRUE(xs.GetTransferMatrices().empty());
  EXPECT_TRUE(xs.GetProductionMatrix().empty());
  EXPECT_TRUE(xs.GetPrecursors().empty());
  EXPECT_TRUE(xs.GetData().empty());
}

TEST(PointwiseXSTest, AdjointModeAppendsTransposes)
{
  PointwiseXS xs(TwoGroupData());
  const auto forward_size = xs.GetLayout().forward_size;
  xs.SetAdjointMode(true);
  const auto& layout = xs.GetLayout();
  EXPECT_TRUE(layout.has_transposes);
  EXPECT_EQ(layout.forward_size, forward_size);
  EXPECT_EQ(layout.transposed_production_offset, forward_size);
  EXPECT_EQ(layout.transposed_transfer_offset, forward_size + 4);
  EXPECT_EQ(layout.size, forward_size + 4 + 7);
  EXPECT_EQ(xs.GetData().size(), layout.size);

  EXPECT_EQ(Dense(xs.GetTransferMatrix(0)), Transposed(S0_DENSE));
  EXPECT_EQ(Dense(xs.GetTransferMatrix(1)), Transposed(S1_DENSE));
  EXPECT_EQ(Dense(xs.GetTransferMatrix(0, false)), S0_DENSE);
  EXPECT_EQ(xs.GetProductionMatrix(), Transposed({{0.234375, 0.46875}, {0.078125, 0.15625}}));
  // Transposed rows list the forward rows in ascending order.
  EXPECT_EQ(xs.GetTransferMatrix(0).RowIndices(0), (std::vector<std::size_t>{0, 1}));
  EXPECT_EQ(*xs.GetTransferPatterns(true)[0], xs.GetTransferPatterns(false)[0]->Transpose());

  // Leaving adjoint mode keeps the transposes.
  xs.SetAdjointMode(false);
  EXPECT_TRUE(xs.GetLayout().has_transposes);
  EXPECT_EQ(Dense(xs.GetTransferMatrix(0)), S0_DENSE);
  EXPECT_EQ(Dense(xs.GetTransferMatrix(0, true)), Transposed(S0_DENSE));
}

TEST(PointwiseXSTest, ScaleDoesNotCompound)
{
  PointwiseXS xs(TwoGroupData());
  for (const double factor : {2.0, 3.0, 0.5, 0.0, 1.0})
  {
    SCOPED_TRACE(factor);
    xs.Scale(factor);
    EXPECT_EQ(xs.GetSigmaTotal(), (std::vector<double>{factor * 1.0, factor * 2.0}));
    EXPECT_EQ(xs.GetSigmaAbsorption(), (std::vector<double>{factor * 0.375, factor * 0.75}));
    EXPECT_EQ(xs.GetSigmaFission(), (std::vector<double>{factor * 0.125, factor * 0.25}));
    EXPECT_EQ(xs.GetNuSigmaF(), (std::vector<double>{factor * 0.3125, factor * 0.625}));
    EXPECT_EQ(xs.GetCustomXS("heating"), (std::vector<double>{factor * 4.0, factor * 8.0}));
    EXPECT_EQ(xs.GetProductionMatrix()(0, 1), factor * 0.46875);
    EXPECT_EQ(xs.GetTransferMatrix(0).GetValueIJ(0, 1), factor * 0.25);
    EXPECT_EQ(xs.GetTransferMatrix(1).GetValueIJ(1, 0), factor * 0.03125);
    // Not scaled.
    EXPECT_EQ(xs.GetChi(), (std::vector<double>{0.75, 0.25}));
    EXPECT_EQ(xs.GetInverseVelocity(), (std::vector<double>{0.5, 0.25}));
    if (factor > 0.0)
      ExpectDerived(xs, factor);
  }
}

TEST(PointwiseXSTest, ScaleRebuildsTransposes)
{
  PointwiseXS xs(TwoGroupData());
  xs.SetAdjointMode(true);
  xs.Scale(2.0);
  EXPECT_TRUE(xs.GetAdjointMode());
  EXPECT_EQ(xs.GetTransferMatrix(1).GetValueIJ(0, 1), 2.0 * 0.03125);
  EXPECT_EQ(xs.GetProductionMatrix()(1, 0), 2.0 * 0.46875);
  EXPECT_EQ(xs.GetLayout().size, xs.GetLayout().forward_size + 4 + 7);
}

TEST(PointwiseXSTest, CopiesAreIndependent)
{
  PointwiseXS original(TwoGroupData());
  original.Scale(2.0);
  PointwiseXS copy = original;
  copy.Scale(3.0);
  EXPECT_EQ(original.GetSigmaTotal(), (std::vector<double>{2.0, 4.0}));
  EXPECT_EQ(copy.GetSigmaTotal(), (std::vector<double>{3.0, 6.0}));
  EXPECT_NE(copy.GetData().data(), original.GetData().data());

  PointwiseXS moved = std::move(copy);
  EXPECT_EQ(moved.GetSigmaTotal(), (std::vector<double>{3.0, 6.0}));
  // The unscaled data move with the values.
  moved.Scale(1.0);
  EXPECT_EQ(moved.GetSigmaTotal(), (std::vector<double>{1.0, 2.0}));
}

TEST(PointwiseXSTest, ReplaceContentsKeepsTheMode)
{
  PointwiseXS xs(TwoGroupData());
  xs.SetAdjointMode(true);
  auto data = TwoGroupData();
  data.sigma_t = {4.0, 8.0};
  xs.ReplaceContents(PointwiseXS(std::move(data)));
  EXPECT_TRUE(xs.GetAdjointMode());
  EXPECT_TRUE(xs.GetLayout().has_transposes);
  EXPECT_EQ(xs.GetSigmaTotal(), (std::vector<double>{4.0, 8.0}));
  EXPECT_EQ(Dense(xs.GetTransferMatrix(0)), Transposed(S0_DENSE));
}

TEST(PointwiseXSTest, ExtendTransferSparsityKeepsTheValues)
{
  PointwiseXS xs(TwoGroupData());
  xs.Scale(2.0);
  xs.SetAdjointMode(true);
  const auto before_derived = xs.GetSigmaTransport(false).ToVector();

  // Moment 1 gains the entry (0, 1); moment 0 already holds every entry.
  const auto& patterns = xs.GetTransferPatterns(false);
  const SparsityPattern full(2, 2, {{0, 1}, {0, 1}});
  const auto target0 = std::make_shared<const SparsityPattern>(*patterns[0]);
  const auto target1 =
    std::make_shared<const SparsityPattern>(SparsityPattern::Union(*patterns[1], full));
  xs.ExtendTransferSparsity({target0, target1});

  EXPECT_EQ(xs.GetTransferPatterns(false)[0].get(), target0.get());
  EXPECT_EQ(xs.GetTransferPatterns(false)[1].get(), target1.get());
  EXPECT_EQ(xs.GetLayout().moment_offsets, (std::vector<std::size_t>{0, 4, 8}));
  EXPECT_EQ(xs.GetLayout().size, xs.GetLayout().forward_size + 4 + 8);
  EXPECT_EQ(xs.GetTransferMatrix(1, false).GetNNZ(), 4U);

  Matrix expected_s1 = S1_DENSE;
  for (auto& row : expected_s1)
    for (auto& value : row)
      value *= 2.0;
  EXPECT_EQ(Dense(xs.GetTransferMatrix(1, false)), expected_s1);
  EXPECT_EQ(Dense(xs.GetTransferMatrix(1, true)), Transposed(expected_s1));
  EXPECT_EQ(xs.GetSigmaTransport(false), before_derived);

  // The unscaled data were extended too: scaling again starts from them.
  xs.Scale(1.0);
  EXPECT_EQ(Dense(xs.GetTransferMatrix(1, false)), S1_DENSE);
  EXPECT_EQ(Dense(xs.GetTransferMatrix(1, true)), Transposed(S1_DENSE));
  EXPECT_EQ(xs.GetTransferMatrix(1, false).GetValueIJ(0, 1), 0.0);
  ExpectDerived(xs, 1.0);
}

TEST(PointwiseXSTest, ExtendTransferSparsityWithEqualPatternsAdoptsThem)
{
  PointwiseXS xs(TwoGroupData());
  const auto values = xs.GetTransferMatrix(0).Values().ToVector();
  const auto* const data = xs.GetData().data();
  std::vector<std::shared_ptr<const SparsityPattern>> target;
  for (const auto& pattern : xs.GetTransferPatterns(false))
    target.push_back(std::make_shared<const SparsityPattern>(*pattern));
  xs.ExtendTransferSparsity(target);
  EXPECT_EQ(xs.GetTransferPatterns(false), target);
  EXPECT_EQ(xs.GetData().data(), data);
  EXPECT_EQ(xs.GetTransferMatrix(0).Values(), values);
}

TEST(PointwiseXSTest, ExtendTransferSparsityRejectsInvalidTargets)
{
  PointwiseXS xs(TwoGroupData());
  const auto patterns = xs.GetTransferPatterns(false);
  const auto layout = xs.GetLayout();
  const auto smaller = std::make_shared<const SparsityPattern>(
    SparsityPattern(2, 2, {{0}, {0, 1}})); // lacks (0, 1) of moment 0
  const auto wrong_size =
    std::make_shared<const SparsityPattern>(SparsityPattern(3, 3, {{0, 1}, {0, 1}, {}}));

  EXPECT_THROW(xs.ExtendTransferSparsity({patterns[0]}), std::invalid_argument);
  EXPECT_THROW(xs.ExtendTransferSparsity({patterns[0], nullptr}), std::invalid_argument);
  EXPECT_THROW(xs.ExtendTransferSparsity({smaller, patterns[1]}), std::invalid_argument);
  EXPECT_THROW(xs.ExtendTransferSparsity({patterns[0], wrong_size}), std::invalid_argument);
  // A rejected target leaves the cross section unchanged.
  EXPECT_EQ(xs.GetTransferPatterns(false), patterns);
  EXPECT_EQ(xs.GetLayout(), layout);
  EXPECT_EQ(Dense(xs.GetTransferMatrix(0)), S0_DENSE);
}
