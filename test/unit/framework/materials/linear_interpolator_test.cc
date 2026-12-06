// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/interpolator/cartesian_grid.h"
#include "framework/materials/interpolator/interp_xs.h"
#include "framework/materials/interpolator/linear_interpolator.h"
#include "framework/materials/pointwise_xs/pointwise_xs.h"
#include <gtest/gtest.h>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

// The test functions are linear in each coordinate, so multilinear interpolation reproduces them
// exactly; the tolerance covers the round-off of a few operations on values of order 1.
constexpr double TOL = 1.0e-13;

using Matrix = std::vector<std::vector<double>>;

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
Dense(const DenseMatrixView& matrix)
{
  Matrix dense;
  for (std::size_t g = 0; g < matrix.size(); ++g)
    dense.push_back(matrix[g].ToVector());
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

double
OneGroupTotal(double x, double y, double z)
{
  return 2.0 + 0.2 * x - 0.1 * y + 0.05 * z;
}

double
OneGroupScatter(double x, double y, double z)
{
  return 0.4 + 0.03 * x + 0.02 * y - 0.01 * z;
}

double
TwoGroupTotal(std::size_t g, double x, double y, double z)
{
  return 1.5 + 0.7 * static_cast<double>(g + 1) + 0.2 * x - 0.15 * y + 0.08 * z;
}

double
TwoGroupAbsorption(std::size_t g, double x, double y, double z)
{
  return 0.4 + 0.2 * static_cast<double>(g + 1) + 0.05 * x + 0.03 * y - 0.02 * z;
}

double
TwoGroupScatter(std::size_t ell, std::size_t row, std::size_t col, double x, double y, double z)
{
  return 0.1 * static_cast<double>(ell + 1) + 0.2 * static_cast<double>(row + 1) +
         0.3 * static_cast<double>(col + 1) + 0.04 * x - 0.01 * y + 0.02 * z;
}

double
TwoGroupProduction(std::size_t row, std::size_t col, double x, double y, double z)
{
  return 0.05 * static_cast<double>(row + 1) * static_cast<double>(col + 2) + 0.01 * x + 0.02 * y -
         0.005 * z;
}

std::shared_ptr<PointwiseXS>
MakeTwoGroupP2XS(double x, double y, double z)
{
  XSData data;
  data.properties.num_groups = 2;
  data.properties.scattering_order = 2;
  data.properties.is_fissionable = true;
  for (std::size_t g = 0; g < 2; ++g)
  {
    data.sigma_t.push_back(TwoGroupTotal(g, x, y, z));
    data.sigma_a.push_back(TwoGroupAbsorption(g, x, y, z));
  }
  data.inv_velocity = {0.5 + 0.01 * x, 0.25 - 0.01 * y};
  data.sigma_f = {0.1 + 0.01 * z, 0.2};
  data.nu_sigma_f = {0.25 + 0.025 * z, 0.5};
  data.chi = {1.0, 0.0};
  data.production_matrix.assign(2, std::vector<double>(2));
  for (std::size_t row = 0; row < 2; ++row)
    for (std::size_t col = 0; col < 2; ++col)
      data.production_matrix[row][col] = TwoGroupProduction(row, col, x, y, z);
  data.custom_xs["heating"] = {1.0 + x, 2.0 + y};
  for (std::size_t ell = 0; ell < 3; ++ell)
  {
    SparseMatrix matrix(2, 2);
    for (std::size_t row = 0; row < 2; ++row)
      for (std::size_t col = 0; col < 2; ++col)
        matrix.Insert(row, col, TwoGroupScatter(ell, row, col, x, y, z));
    data.transfer_matrices.push_back(matrix);
  }
  return std::make_shared<PointwiseXS>(std::move(data));
}

const std::vector<std::vector<double>> GRID_3D = {{0.0, 2.0}, {1.0, 3.0}, {-2.0, 1.0}};

std::shared_ptr<LinearInterpolator>
MakeTwoGroupInterpolator()
{
  std::vector<std::shared_ptr<PointwiseXS>> xs;
  for (const double x : GRID_3D[0])
    for (const double y : GRID_3D[1])
      for (const double z : GRID_3D[2])
        xs.push_back(MakeTwoGroupP2XS(x, y, z));
  return std::make_shared<LinearInterpolator>(CartesianGrid(GRID_3D), xs);
}

/// A one-group cross section on a one-dimensional grid point, with transfer pattern `rows`.
std::shared_ptr<PointwiseXS>
MakeTwoGroupWithPattern(const std::vector<std::vector<std::size_t>>& rows, const double scale)
{
  XSData data;
  data.properties.num_groups = 2;
  data.sigma_t = {scale * 2.0, scale * 3.0};
  data.sigma_a = {scale * 1.0, scale * 1.0};
  SparseMatrix matrix(2, 2);
  for (std::size_t row = 0; row < 2; ++row)
    for (const auto col : rows[row])
      matrix.Insert(
        row, col, scale * (0.1 + static_cast<double>(row) + 0.5 * static_cast<double>(col)));
  data.transfer_matrices.push_back(matrix);
  return std::make_shared<PointwiseXS>(std::move(data));
}

std::shared_ptr<PointwiseXS>
MakeOneGroupWithPrecursor(const double decay_constant, const double yield)
{
  XSData data;
  data.properties.num_groups = 1;
  data.properties.is_fissionable = true;
  data.properties.num_precursors = 1;
  data.sigma_t = {1.0};
  data.sigma_f = {0.1};
  data.nu_sigma_f = {0.25};
  data.nu_prompt_sigma_f = {0.24};
  data.nu_delayed_sigma_f = {0.01};
  data.chi = {1.0};
  data.production_matrix = {{0.24}};
  data.precursors.push_back({decay_constant, yield, {1.0}});
  return std::make_shared<PointwiseXS>(std::move(data));
}

} // namespace

TEST(LinearInterpolatorTest, InterpolatesOneGroupTotalAbsorptionAndScatter)
{
  const std::vector<std::vector<double>> grid_data = {{0.0, 1.5}, {-1.0, 2.0}, {10.0, 13.0}};
  std::vector<std::shared_ptr<PointwiseXS>> xs;
  for (const double x : grid_data[0])
    for (const double y : grid_data[1])
      for (const double z : grid_data[2])
      {
        const double sigma_t = OneGroupTotal(x, y, z);
        xs.push_back(std::make_shared<PointwiseXS>(
          PointwiseXS::CreateSimpleOneGroup(sigma_t, OneGroupScatter(x, y, z) / sigma_t)));
      }
  const auto interpolator = std::make_shared<LinearInterpolator>(CartesianGrid(grid_data), xs);

  const std::vector<double> p = {0.63, 0.4, 11.7};
  const InterpXS result(interpolator, p);
  const double total = OneGroupTotal(p[0], p[1], p[2]);
  const double scatter = OneGroupScatter(p[0], p[1], p[2]);
  ASSERT_EQ(result.GetNumGroups(), 1U);
  ASSERT_EQ(result.GetSigmaTotal().size(), 1U);
  ASSERT_EQ(result.GetTransferMatrices().size(), 1U);
  EXPECT_NEAR(result.GetSigmaTotal()[0], total, TOL);
  EXPECT_NEAR(result.GetSigmaAbsorption()[0], total - scatter, TOL);
  EXPECT_NEAR(result.GetTransferMatrix(0).GetValueIJ(0, 0), scatter, TOL);
  EXPECT_TRUE(result.GetInverseVelocity().empty());
  EXPECT_FALSE(result.IsFissionable());
}

TEST(LinearInterpolatorTest, InterpolatesEveryTwoGroupP2Value)
{
  const auto interpolator = MakeTwoGroupInterpolator();
  const std::vector<double> p = {0.7, 2.2, -0.4};
  const InterpXS result(interpolator, p);

  ASSERT_EQ(result.GetNumGroups(), 2U);
  ASSERT_EQ(result.GetScatteringOrder(), 2U);
  ASSERT_EQ(result.GetTransferMatrices().size(), 3U);
  for (std::size_t g = 0; g < 2; ++g)
  {
    EXPECT_NEAR(result.GetSigmaTotal()[g], TwoGroupTotal(g, p[0], p[1], p[2]), TOL);
    EXPECT_NEAR(result.GetSigmaAbsorption()[g], TwoGroupAbsorption(g, p[0], p[1], p[2]), TOL);
  }
  EXPECT_NEAR(result.GetInverseVelocity()[0], 0.5 + 0.01 * p[0], TOL);
  EXPECT_NEAR(result.GetInverseVelocity()[1], 0.25 - 0.01 * p[1], TOL);
  EXPECT_NEAR(result.GetNuSigmaF()[0], 0.25 + 0.025 * p[2], TOL);
  EXPECT_NEAR(result.GetChi()[0], 1.0, TOL);
  EXPECT_NEAR(result.GetCustomXS("heating")[1], 2.0 + p[1], TOL);
  EXPECT_NEAR(result.GetByName("heating")[0], 1.0 + p[0], TOL);
  const auto F = result.GetProductionMatrix();
  for (std::size_t row = 0; row < 2; ++row)
    for (std::size_t col = 0; col < 2; ++col)
      EXPECT_NEAR(F(row, col), TwoGroupProduction(row, col, p[0], p[1], p[2]), TOL);
  for (std::size_t ell = 0; ell < 3; ++ell)
    for (std::size_t row = 0; row < 2; ++row)
      for (std::size_t col = 0; col < 2; ++col)
      {
        const double expected = TwoGroupScatter(ell, row, col, p[0], p[1], p[2]);
        EXPECT_NEAR(result.GetTransferMatrix(ell).GetValueIJ(row, col), expected, TOL);
        EXPECT_NEAR(result.GetTransferMatrices()[ell].GetValueIJ(row, col), expected, TOL);
      }
}

TEST(LinearInterpolatorTest, GridPointsAndUpperBoundsGiveTheCornerValues)
{
  const auto interpolator = MakeTwoGroupInterpolator();
  for (const auto& p : std::vector<std::vector<double>>{{0.0, 1.0, -2.0}, {2.0, 3.0, 1.0}})
  {
    const InterpXS result(interpolator, p);
    const auto corner = MakeTwoGroupP2XS(p[0], p[1], p[2]);
    EXPECT_EQ(result.GetSigmaTotal(), corner->GetSigmaTotal());
    EXPECT_EQ(Dense(result.GetTransferMatrix(2)), Dense(corner->GetTransferMatrix(2)));
  }
}

TEST(LinearInterpolatorTest, DerivedValuesAreTheBlendOfTheCorners)
{
  // On a one-dimensional grid, every value is (1 - f) a + f b.
  const std::vector<std::shared_ptr<PointwiseXS>> xs = {MakeTwoGroupP2XS(0.0, 1.0, -2.0),
                                                        MakeTwoGroupP2XS(2.0, 1.5, 3.0)};
  const auto interpolator = std::make_shared<LinearInterpolator>(CartesianGrid({{1.0, 5.0}}), xs);
  const double f = 0.25;
  const InterpXS result(interpolator, std::vector<double>{2.0});
  const auto blend = [f](const XSSpan<double>& a, const XSSpan<double>& b, std::size_t g)
  { return (1.0 - f) * a[g] + f * b[g]; };
  for (const bool adjoint : {false, true})
    for (std::size_t g = 0; g < 2; ++g)
    {
      EXPECT_NEAR(result.GetSigmaTransport(adjoint)[g],
                  blend(xs[0]->GetSigmaTransport(adjoint), xs[1]->GetSigmaTransport(adjoint), g),
                  TOL);
      EXPECT_NEAR(
        result.GetDiffusionCoefficient(adjoint)[g],
        blend(xs[0]->GetDiffusionCoefficient(adjoint), xs[1]->GetDiffusionCoefficient(adjoint), g),
        TOL);
    }
  for (std::size_t g = 0; g < 2; ++g)
  {
    EXPECT_NEAR(result.GetSigmaRemoval()[g],
                blend(xs[0]->GetSigmaRemoval(), xs[1]->GetSigmaRemoval(), g),
                TOL);
    EXPECT_NEAR(
      result.GetSigmaSGtoG()[g], blend(xs[0]->GetSigmaSGtoG(), xs[1]->GetSigmaSGtoG(), g), TOL);
  }
  // The interpolated diffusion coefficient is not 1/(3 sigma_tr) of the interpolated sigma_tr.
  EXPECT_GT(std::abs(result.GetDiffusionCoefficient(false)[0] -
                     1.0 / 3.0 / result.GetSigmaTransport(false)[0]),
            1.0e-6);
}

TEST(LinearInterpolatorTest, TransferPatternsAreMerged)
{
  // Point a stores (0, 0), (1, 0), (1, 1); point b stores (0, 1), (0, 0), (1, 1).
  const auto a = MakeTwoGroupWithPattern({{0}, {0, 1}}, 1.0);
  const auto b = MakeTwoGroupWithPattern({{1, 0}, {1}}, 2.0);
  const auto interpolator = std::make_shared<LinearInterpolator>(
    CartesianGrid({{0.0, 1.0}}), std::vector<std::shared_ptr<PointwiseXS>>{a, b});
  const InterpXS result(interpolator, std::vector<double>{0.25});

  const auto S = result.GetTransferMatrix(0);
  ASSERT_EQ(S.GetNNZ(), 4U);
  EXPECT_EQ(S.RowIndices(0), (std::vector<std::size_t>{0, 1}));
  EXPECT_EQ(S.RowIndices(1), (std::vector<std::size_t>{0, 1}));
  const auto A = Dense(a->GetTransferMatrix(0));
  const auto B = Dense(b->GetTransferMatrix(0));
  for (std::size_t i = 0; i < 2; ++i)
    for (std::size_t j = 0; j < 2; ++j)
      EXPECT_NEAR(S.GetValueIJ(i, j), 0.75 * A[i][j] + 0.25 * B[i][j], TOL) << i << " " << j;
  // The inputs are unchanged.
  EXPECT_EQ(a->GetTransferMatrix(0).GetNNZ(), 3U);
  EXPECT_EQ(b->GetTransferMatrix(0).RowIndices(0), (std::vector<std::size_t>{1, 0}));
}

TEST(LinearInterpolatorTest, PrecursorsFollowTheCombineRule)
{
  const auto interpolator = std::make_shared<LinearInterpolator>(
    CartesianGrid({{0.0, 1.0}}),
    std::vector<std::shared_ptr<PointwiseXS>>{MakeOneGroupWithPrecursor(0.1, 1.0),
                                              MakeOneGroupWithPrecursor(0.2, 1.0)});
  EXPECT_EQ(interpolator->GetNumPrecursors(), 2U);

  const InterpXS result(interpolator, std::vector<double>{0.25});
  ASSERT_EQ(result.GetNumPrecursors(), 2U);
  const auto precursors = result.GetPrecursors();
  ASSERT_EQ(precursors.size(), 2U);
  EXPECT_EQ(precursors[0].decay_constant, 0.1);
  EXPECT_NEAR(precursors[0].fractional_yield, 0.75, TOL);
  EXPECT_EQ(precursors[1].decay_constant, 0.2);
  EXPECT_NEAR(precursors[1].fractional_yield, 0.25, TOL);
  EXPECT_EQ(precursors[1].emission_spectrum, (std::vector<double>{1.0}));

  // A grid point keeps both families; the other corner's has zero yield.
  const InterpXS at_point(interpolator, std::vector<double>{0.0});
  ASSERT_EQ(at_point.GetPrecursors().size(), 2U);
  EXPECT_EQ(at_point.GetPrecursors()[0].fractional_yield, 1.0);
  EXPECT_EQ(at_point.GetPrecursors()[1].fractional_yield, 0.0);

  // The same families as Combine with the corner weights as densities.
  const auto combined = PointwiseXS::Combine(
    {{MakeOneGroupWithPrecursor(0.1, 1.0), 0.75}, {MakeOneGroupWithPrecursor(0.2, 1.0), 0.25}});
  ASSERT_EQ(combined.GetPrecursors().size(), 2U);
  for (std::size_t j = 0; j < 2; ++j)
    EXPECT_NEAR(combined.GetPrecursors()[j].fractional_yield, precursors[j].fractional_yield, TOL);
}

TEST(LinearInterpolatorTest, AdjointModeGivesTheTransposes)
{
  const auto interpolator = MakeTwoGroupInterpolator();
  const std::vector<double> p = {1.3, 1.1, 0.2};
  InterpXS result(interpolator, p);
  EXPECT_TRUE(result.GetTransferMatrices(true).empty());
  EXPECT_TRUE(result.GetProductionMatrix(true).empty());

  result.SetAdjointMode(true);
  EXPECT_TRUE(result.GetAdjointMode());
  EXPECT_TRUE(interpolator->GetLayout().has_transposes);
  for (unsigned int ell = 0; ell < 3; ++ell)
    EXPECT_EQ(Dense(result.GetTransferMatrix(ell)),
              Transposed(Dense(result.GetTransferMatrix(ell, false))));
  EXPECT_EQ(Dense(result.GetProductionMatrix()),
            Transposed(Dense(result.GetProductionMatrix(false))));

  // The transposes are built in the shared interpolator, for every InterpXS that uses it.
  const InterpXS other(interpolator, std::vector<double>{0.1, 2.9, -1.0});
  EXPECT_FALSE(other.GetAdjointMode());
  EXPECT_EQ(other.GetTransferMatrices(true).size(), 3U);
}

TEST(LinearInterpolatorTest, InputsWithTransposesGiveTransposes)
{
  auto a = MakeTwoGroupWithPattern({{0}, {0, 1}}, 1.0);
  const auto b = MakeTwoGroupWithPattern({{1, 0}, {1}}, 2.0);
  a->SetAdjointMode(true);
  const auto interpolator = std::make_shared<LinearInterpolator>(
    CartesianGrid({{0.0, 1.0}}), std::vector<std::shared_ptr<PointwiseXS>>{a, b});
  EXPECT_TRUE(interpolator->GetLayout().has_transposes);
  const InterpXS result(interpolator, std::vector<double>{0.5});
  EXPECT_EQ(Dense(result.GetTransferMatrix(0, true)),
            Transposed(Dense(result.GetTransferMatrix(0, false))));
}

TEST(LinearInterpolatorTest, InterpolatorKeepsItsOwnCopies)
{
  const std::vector<std::shared_ptr<PointwiseXS>> xs = {MakeTwoGroupP2XS(0.0, 1.0, -2.0),
                                                        MakeTwoGroupP2XS(2.0, 1.0, -2.0)};
  const auto interpolator = std::make_shared<LinearInterpolator>(CartesianGrid({{0.0, 1.0}}), xs);
  const InterpXS result(interpolator, std::vector<double>{0.5});
  const auto before = result.GetSigmaTotal().ToVector();
  xs[0]->Scale(10.0);
  EXPECT_EQ(result.GetSigmaTotal(), before);
}

TEST(LinearInterpolatorTest, ViewsOwnTheirValues)
{
  XSSpan<double> sigma_t;
  SparseMatrixView S1;
  DenseMatrixView F;
  XSSpan<MultiGroupXS::Precursor> precursors;
  {
    auto interpolator = MakeTwoGroupInterpolator();
    const InterpXS result(std::move(interpolator), std::vector<double>{0.5, 1.5, 0.0});
    sigma_t = result.GetSigmaTotal();
    S1 = result.GetTransferMatrix(1);
    F = result.GetProductionMatrix();
    precursors = result.GetPrecursors();
  }
  EXPECT_TRUE(sigma_t.IsOwning());
  EXPECT_TRUE(S1.IsOwning());
  EXPECT_TRUE(F.IsOwning());
  EXPECT_NEAR(sigma_t[1], TwoGroupTotal(1, 0.5, 1.5, 0.0), TOL);
  EXPECT_NEAR(S1.GetValueIJ(1, 0), TwoGroupScatter(1, 1, 0, 0.5, 1.5, 0.0), TOL);
  EXPECT_NEAR(F(0, 1), TwoGroupProduction(0, 1, 0.5, 1.5, 0.0), TOL);
  EXPECT_TRUE(precursors.empty());
}

TEST(LinearInterpolatorTest, InterpXSIsACombineInput)
{
  const auto interpolator = MakeTwoGroupInterpolator();
  const std::vector<double> p = {1.0, 2.0, 0.0};
  // Combine requires equal inverse velocities, so the inputs are at the same state point.
  const auto interp = std::make_shared<InterpXS>(interpolator, p);
  const auto combined = PointwiseXS::Combine({{interp, 0.5}, {interp, 1.5}});
  for (std::size_t g = 0; g < 2; ++g)
    EXPECT_NEAR(combined.GetSigmaTotal()[g], 2.0 * TwoGroupTotal(g, p[0], p[1], p[2]), TOL);
  EXPECT_NEAR(combined.GetTransferMatrix(1).GetValueIJ(0, 1),
              2.0 * TwoGroupScatter(1, 0, 1, p[0], p[1], p[2]),
              TOL);
  EXPECT_EQ(combined.GetInverseVelocity(), interp->GetInverseVelocity());
}

TEST(LinearInterpolatorTest, RejectsIncoherentInputs)
{
  const CartesianGrid grid({{0.0, 1.0}});
  const auto good = MakeTwoGroupP2XS(0.0, 1.0, -2.0);
  const auto Make = [&](const std::shared_ptr<PointwiseXS>& other)
  { return LinearInterpolator(grid, {good, other}); };

  EXPECT_THROW(LinearInterpolator(grid, {good}), std::invalid_argument);
  EXPECT_THROW(Make(nullptr), std::invalid_argument);
  EXPECT_THROW(LinearInterpolator(CartesianGrid(), {good}), std::invalid_argument);
  // Different number of groups
  EXPECT_THROW(Make(std::make_shared<PointwiseXS>(PointwiseXS::CreateSimpleOneGroup(1.0, 0.5))),
               std::invalid_argument);
  const auto Modified = [](const auto& modify)
  {
    auto xs = MakeTwoGroupP2XS(0.0, 1.0, -2.0);
    XSData data;
    data.properties.num_groups = 2;
    data.properties.scattering_order = 2;
    data.properties.is_fissionable = true;
    data.sigma_t = xs->GetSigmaTotal().ToVector();
    data.sigma_a = xs->GetSigmaAbsorption().ToVector();
    data.inv_velocity = xs->GetInverseVelocity().ToVector();
    data.sigma_f = xs->GetSigmaFission().ToVector();
    data.nu_sigma_f = xs->GetNuSigmaF().ToVector();
    data.chi = xs->GetChi().ToVector();
    data.production_matrix = Dense(xs->GetProductionMatrix());
    data.custom_xs["heating"] = xs->GetCustomXS("heating").ToVector();
    for (unsigned int ell = 0; ell < 3; ++ell)
    {
      SparseMatrix matrix(2, 2);
      for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
          matrix.Insert(i, j, xs->GetTransferMatrix(ell).GetValueIJ(i, j));
      data.transfer_matrices.push_back(matrix);
    }
    modify(data);
    return std::make_shared<PointwiseXS>(std::move(data));
  };
  // The unmodified copy is accepted.
  EXPECT_NO_THROW(Make(Modified([](XSData&) {})));
  EXPECT_THROW(Make(Modified([](XSData& d) { d.inv_velocity.clear(); })), std::invalid_argument);
  EXPECT_THROW(Make(Modified([](XSData& d) { d.custom_xs.clear(); })), std::invalid_argument);
  EXPECT_THROW(Make(Modified([](XSData& d) { d.energy_deposition = {1.0, 2.0}; })),
               std::invalid_argument);
  EXPECT_THROW(Make(Modified(
                 [](XSData& d)
                 {
                   d.transfer_matrices.pop_back();
                   d.properties.scattering_order = 1;
                 })),
               std::invalid_argument);
  EXPECT_THROW(Make(Modified([](XSData& d) { d.properties.e_bounds = {3.0, 2.0, 1.0}; })),
               std::invalid_argument);
  // A different temperature is accepted: it may be an interpolation variable.
  EXPECT_NO_THROW(Make(Modified([](XSData& d) { d.properties.temperature = 600.0; })));
  // Different precursor counts
  EXPECT_THROW(LinearInterpolator(
                 grid,
                 {MakeOneGroupWithPrecursor(0.1, 1.0),
                  std::make_shared<PointwiseXS>(PointwiseXS::CreateSimpleOneGroup(1.0, 0.0))}),
               std::invalid_argument);
}

TEST(LinearInterpolatorTest, RejectsInvalidStatePoints)
{
  const auto interpolator = MakeTwoGroupInterpolator();
  EXPECT_THROW(InterpXS(interpolator, std::vector<double>{0.5, 1.5}), std::invalid_argument);
  EXPECT_THROW(InterpXS(interpolator, std::vector<double>{-0.1, 1.5, 0.0}), std::out_of_range);
  EXPECT_THROW(InterpXS(interpolator, std::vector<double>{0.5, 3.1, 0.0}), std::out_of_range);
  EXPECT_THROW(InterpXS(interpolator, std::vector<double>{0.5, 1.5, std::nan("")}),
               std::out_of_range);
  EXPECT_THROW(InterpXS(nullptr, std::vector<double>{0.5}), std::invalid_argument);
}

TEST(LinearInterpolatorTest, DerivedValuesRequireDiffusionData)
{
  // Empty cross sections have no derived values.
  const auto interpolator = std::make_shared<LinearInterpolator>(
    CartesianGrid({{0.0, 1.0}}),
    std::vector<std::shared_ptr<PointwiseXS>>{std::make_shared<PointwiseXS>(),
                                              std::make_shared<PointwiseXS>()});
  const InterpXS result(interpolator, std::vector<double>{0.5});
  EXPECT_TRUE(result.GetSigmaTotal().empty());
  EXPECT_THROW(result.GetSigmaTransport(false), std::logic_error);
  EXPECT_THROW(result.GetDiffusionCoefficient(true), std::logic_error);
  EXPECT_THROW(result.GetSigmaRemoval(), std::logic_error);
}
