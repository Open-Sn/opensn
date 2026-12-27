// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

/**
 * Loads a cross section with the given total cross sections and isotropic transfer matrix
 * transfer[g_to][g_from] from a temporary OpenSn cross-section file.
 */
MultiGroupXS
MakeXS(const std::vector<double>& sigma_t, const std::vector<std::vector<double>>& transfer)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_two_grid_spectrum_r" + std::to_string(mpi_comm.rank()) + "_" +
                     std::to_string(now) + ".xs");
  {
    std::ofstream out(path);
    out << std::setprecision(17);
    out << "NUM_GROUPS " << sigma_t.size() << "\nNUM_MOMENTS 1\n";
    out << "SIGMA_T_BEGIN\n";
    for (std::size_t g = 0; g < sigma_t.size(); ++g)
      out << g << " " << sigma_t[g] << "\n";
    out << "SIGMA_T_END\n";
    out << "TRANSFER_MOMENTS_BEGIN\n";
    for (std::size_t g_to = 0; g_to < transfer.size(); ++g_to)
      for (std::size_t g_from = 0; g_from < transfer[g_to].size(); ++g_from)
        if (transfer[g_to][g_from] != 0.0)
          out << "M_GFROM_GTO_VAL 0 " << g_from << " " << g_to << " " << transfer[g_to][g_from]
              << "\n";
    out << "TRANSFER_MOMENTS_END\n";
  }
  auto xs = MultiGroupXS::LoadFromOpenSn(path.string());
  std::filesystem::remove(path);
  return xs;
}

void
ExpectSpectrum(const std::vector<double>& spectrum, const std::vector<double>& expected)
{
  ASSERT_EQ(spectrum.size(), expected.size());
  for (std::size_t g = 0; g < expected.size(); ++g)
    EXPECT_NEAR(spectrum[g], expected[g], 1.0e-10) << "group " << g;
}

} // namespace

// Upscatter only, with converged within-group scattering (JFULL): the iteration matrix is strictly
// upper triangular, hence nilpotent, so there is no error mode to remove and the spectrum is flat.
TEST(TwoGridSpectrumTest, UpscatterOnlyIsFlat)
{
  const auto xs = MakeXS({1.0, 1.0, 1.0}, {{0.5, 0.3, 0.2}, {0.0, 0.5, 0.3}, {0.0, 0.0, 0.5}});
  const auto info = MakeTwoGridCollapsedInfo(
    xs, xs.GetDiffusionCoefficient(false), EnergyCollapseScheme::JFULL, 0, 2);
  ExpectSpectrum(info.spectrum, {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0});
}

// Downscatter only (JFULL): strictly lower triangular, nilpotent, flat spectrum.
TEST(TwoGridSpectrumTest, DownscatterOnlyIsFlat)
{
  const auto xs = MakeXS({1.0, 1.0, 1.0}, {{0.5, 0.0, 0.0}, {0.3, 0.5, 0.0}, {0.2, 0.3, 0.5}});
  const auto info = MakeTwoGridCollapsedInfo(
    xs, xs.GetDiffusionCoefficient(false), EnergyCollapseScheme::JFULL, 0, 2);
  ExpectSpectrum(info.spectrum, {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0});
}

// Two groups coupled by down- and upscatter (JFULL). With sigma_t = (1, 2) and
// S = [[0.5, 0.09], [0.45, 1.9]], the iteration matrix (diag(sigma_t) - diag(S))^-1 offdiag(S) is
// [[0, 0.18], [4.5, 0]] with eigenvalues +/-0.9. The Perron eigenvector satisfies
// 0.18 xi_1 = 0.9 xi_0, so xi = (1/6, 5/6).
TEST(TwoGridSpectrumTest, TwoGroupPerronVector)
{
  const auto xs = MakeXS({1.0, 2.0}, {{0.5, 0.09}, {0.45, 1.9}});
  const auto info = MakeTwoGridCollapsedInfo(
    xs, xs.GetDiffusionCoefficient(false), EnergyCollapseScheme::JFULL, 0, 1);
  ExpectSpectrum(info.spectrum, {1.0 / 6.0, 5.0 / 6.0});
}

// An isolated, purely elastic group has zero removal. The regular pair still
// determines the spectrum.
TEST(TwoGridSpectrumTest, ElasticSpectator)
{
  for (const double sigma : {0.0, 0.7})
  {
    const auto xs =
      MakeXS({1.0, 2.0, sigma}, {{0.5, 0.09, 0.0}, {0.45, 1.9, 0.0}, {0.0, 0.0, sigma}});
    const auto info =
      MakeTwoGridCollapsedInfo(xs, {2.0, 8.0, 9.0}, EnergyCollapseScheme::JFULL, 0, 2);
    ExpectSpectrum(info.spectrum, {1.0 / 6.0, 5.0 / 6.0, 0.0});
    EXPECT_DOUBLE_EQ(info.spectrum[2], 0.0);
    EXPECT_NEAR(info.collapsed_D, 7.0, 1.0e-10);
  }
}

// Transfer into a zero-removal group makes the Jacobi solve undefined. A zero-removal group that
// only feeds the pair has no input and no weight.
TEST(TwoGridSpectrumTest, ElasticReceiverAndSource)
{
  const auto receiver =
    MakeXS({1.0, 2.0, 0.7}, {{0.5, 0.09, 0.0}, {0.45, 1.9, 0.0}, {0.01, 0.0, 0.7}});
  const auto source =
    MakeXS({1.0, 2.0, 0.7}, {{0.5, 0.09, 0.01}, {0.45, 1.9, 0.0}, {0.0, 0.0, 0.7}});
  const std::vector<double> diffusion = {2.0, 8.0, 9.0};
  ExpectSpectrum(
    MakeTwoGridCollapsedInfo(receiver, diffusion, EnergyCollapseScheme::JFULL, 0, 2).spectrum,
    {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0});
  ExpectSpectrum(
    MakeTwoGridCollapsedInfo(source, diffusion, EnergyCollapseScheme::JFULL, 0, 2).spectrum,
    {1.0 / 6.0, 5.0 / 6.0, 0.0});
}

// Production of secondaries can give a negative Jacobi diagonal. With nonzero input it violates
// the nonnegative-mode assumption.
TEST(TwoGridSpectrumTest, MultiplyingReceiver)
{
  const auto xs = MakeXS({1.0, 2.0, 0.7}, {{0.5, 0.09, 0.02}, {0.45, 1.9, 0.0}, {0.01, 0.0, 0.71}});
  const auto info =
    MakeTwoGridCollapsedInfo(xs, {2.0, 8.0, 9.0}, EnergyCollapseScheme::JFULL, 0, 2);
  ExpectSpectrum(info.spectrum, {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0});
}

// A conservative material has a collapsed absorption of zero up to roundoff, which does not count
// as negative. A production that exceeds the absorption by 1e-10 of the total cross section does.
TEST(TwoGridSpectrumTest, NegativeAbsorption)
{
  constexpr std::size_t n = 6;
  bool negative_roundoff = false;
  for (int k = 0; k < 20; ++k)
  {
    std::vector<double> sigma_t(n);
    std::vector<std::vector<double>> transfer(n, std::vector<double>(n));
    for (std::size_t from = 0; from < n; ++from)
      for (std::size_t to = 0; to < n; ++to)
      {
        transfer[to][from] = 0.1 + 0.1 * static_cast<double>((7 * from + 3 * to + k * to) % 9);
        sigma_t[from] += transfer[to][from];
      }
    const auto collapse = [&]
    {
      const auto xs = MakeXS(sigma_t, transfer);
      return MakeTwoGridCollapsedInfo(
        xs, xs.GetDiffusionCoefficient(false), EnergyCollapseScheme::JFULL, 0, n - 1);
    };
    const auto conservative = collapse();
    EXPECT_NEAR(conservative.collapsed_sig_a, 0.0, 1.0e-13);
    EXPECT_FALSE(conservative.negative_sig_a);
    negative_roundoff = negative_roundoff or conservative.collapsed_sig_a < 0.0;

    for (std::size_t from = 0; from < n; ++from)
      transfer[(from + 1) % n][from] += 1.0e-10 * sigma_t[from];
    EXPECT_TRUE(collapse().negative_sig_a);
  }
  // Otherwise, the test does not cover roundoff.
  EXPECT_TRUE(negative_roundoff);
}

// Within-group scattering that dominates the total cross section must not hide a negative
// absorption, and the rounding of such a total must not look like one.
TEST(TwoGridSpectrumTest, NegativeAbsorptionBesideStrongSelfScatter)
{
  const auto collapse =
    [](const std::vector<double>& sigma_t, const std::vector<std::vector<double>>& transfer)
  {
    const auto xs = MakeXS(sigma_t, transfer);
    return MakeTwoGridCollapsedInfo(xs,
                                    std::vector<double>(sigma_t.size(), 1.0),
                                    EnergyCollapseScheme::JFULL,
                                    0,
                                    sigma_t.size() - 1);
  };

  // The removal is 1 in every group, so the collapsed absorption is (4 - 6) / 4 = -0.5.
  constexpr double self = 562949953421312.0; // 2^49
  EXPECT_TRUE(
    collapse(
      {1.0, 1.0, 1.0, self + 1.0},
      {{0.0, 0.0, 0.0, 0.0}, {0.5, 0.0, 0.0, 0.0}, {0.5, 0.0, 0.0, 0.0}, {0.0, 2.5, 2.5, self}})
      .negative_sig_a);

  // Conservative materials whose total is the rounded sum of 1e-4 and 1000 times 1e-4 or more.
  bool negative_roundoff = false;
  for (int k = 0; k < 20; ++k)
  {
    const double a = 0.1 + 0.07 * k;
    const double b = 0.2 + 0.03 * k;
    const double removal_a = (a + 1.0e-4) - a;
    const double removal_b = (b + 1.0e-4) - b;
    negative_roundoff = negative_roundoff or removal_a + removal_b < 2.0e-4;
    const auto info = collapse({a + 1.0e-4, b + 1.0e-4}, {{a, 1.0e-4}, {1.0e-4, b}});
    EXPECT_TRUE(std::isfinite(info.collapsed_sig_a));
    EXPECT_FALSE(info.negative_sig_a);
  }
  EXPECT_TRUE(negative_roundoff);
}

// Groups outside the reach of every cycle have exactly zero weight. Even
// weak input from the cycle must survive, including through a chain of groups. A chain that only
// feeds the cycle, as in the transposed matrix, has no weight.
TEST(TwoGridSpectrumTest, AcyclicBranches)
{
  for (const double feed : {0.0, 1.e-8, 1.e-24})
  {
    const std::vector<std::vector<double>> transfer = {{0.5, 0.25, 0., 0., 0.},
                                                       {0.25, 0.5, 0., 0., 0.},
                                                       {feed, 0., 0.5, 0., 0.},
                                                       {0., 0., 0.1, 0.5, 0.},
                                                       {0., 0., 0., 0.05, 0.5}};
    auto transposed = transfer;
    for (std::size_t g = 0; g < 5; ++g)
      for (std::size_t gp = 0; gp < 5; ++gp)
        transposed[g][gp] = transfer[gp][g];
    const std::vector<double> sigma_t(5, 1.0);
    const std::vector<double> diffusion(5, 1.0);
    const auto downstream = MakeTwoGridCollapsedInfo(
      MakeXS(sigma_t, transfer), diffusion, EnergyCollapseScheme::JFULL, 0, 4);
    // rho = 1/2. Each downstream component equals its driving transfer
    // times the preceding component divided by removal * rho = 1/4.
    const double x = 4.0 * feed;
    const double z = 2.0 + x * (1.0 + 0.4 + 0.08);
    ExpectSpectrum(downstream.spectrum, {1.0 / z, 1.0 / z, x / z, 0.4 * x / z, 0.08 * x / z});
    EXPECT_NEAR(downstream.spectrum[2], x / z, 1.e-10 * x);
    EXPECT_NEAR(downstream.spectrum[3], 0.4 * x / z, 1.e-10 * x);
    EXPECT_NEAR(downstream.spectrum[4], 0.08 * x / z, 1.e-10 * x);

    const auto upstream = MakeTwoGridCollapsedInfo(
      MakeXS(sigma_t, transposed), diffusion, EnergyCollapseScheme::JFULL, 0, 4);
    ExpectSpectrum(upstream.spectrum, {0.5, 0.5, 0.0, 0.0, 0.0});
    for (unsigned int g = 2; g < 5; ++g)
      EXPECT_DOUBLE_EQ(upstream.spectrum[g], 0.0);
  }
}

// The terminal row has a large norm, but no path back to the regular
// pair. Its removal must not dictate the shift in the power iteration.
TEST(TwoGridSpectrumTest, WeaklyAbsorbingTerminalGroup)
{
  constexpr double removal = 1.e-11;
  auto xs = MakeXS({1.0, 1.0, removal}, {{0.5, 0.25, 0.0}, {0.25, 0.5, 0.0}, {0.1, 0.0, 0.0}});
  const auto forward =
    MakeTwoGridCollapsedInfo(xs, {1.0, 1.0, 1.0}, EnergyCollapseScheme::JFULL, 0, 2);
  // rho=1/2; the third weight equals the first times 0.2/removal.
  const double norm = 2.0 * removal + 0.2;
  ExpectSpectrum(forward.spectrum, {removal / norm, removal / norm, 0.2 / norm});
  EXPECT_NEAR(forward.spectrum[0], removal / norm, 1.e-10 * removal);
}

// A long downstream chain amplifies the weights geometrically. Here rho = 0.01 on the pair, and
// each of the 200 chain groups has 0.9 / rho = 90 times the weight of the one before it, so the
// unnormalized weights overflow a double. The spectrum must keep the ratios, not fall back to a
// flat spectrum. Normalized, the last group has the weight 89/90 and the one before it 89/90^2,
// and the collapsed absorption is 1 - 0.9 (1/90) = 0.99.
TEST(TwoGridSpectrumTest, LongDownstreamChainDoesNotOverflow)
{
  constexpr std::size_t n = 202;
  std::vector<std::vector<double>> transfer(n, std::vector<double>(n, 0.0));
  transfer[0][1] = 0.01;
  transfer[1][0] = 0.01;
  transfer[2][0] = 0.9;
  for (std::size_t g = 3; g < n; ++g)
    transfer[g][g - 1] = 0.9;
  const auto xs = MakeXS(std::vector<double>(n, 1.0), transfer);
  const auto info = MakeTwoGridCollapsedInfo(xs,
                                             std::vector<double>(n, 1.0),
                                             EnergyCollapseScheme::JFULL,
                                             0,
                                             static_cast<unsigned int>(n - 1));
  ASSERT_EQ(info.spectrum.size(), n);
  EXPECT_NEAR(info.spectrum[n - 1], 89.0 / 90.0, 1.0e-12);
  EXPECT_NEAR(info.spectrum[n - 2], 89.0 / 8100.0, 1.0e-12);
  EXPECT_NEAR(info.collapsed_sig_a, 0.99, 1.0e-12);
}

// Two identical 250-group chains are fed from the two groups of the cycle above, and a 210-group
// tail with transfer 1e-24 follows the first chain. Each chain amplifies its input by 90^250, which
// exceeds the range of a double. The weights of the cycle must survive the first chain, so that the
// second chain gets the same weights as the first. Each chain terminal then has the weight 89/180,
// and every downstream group satisfies rho E(g) = sum_g' C(g,g') E(g') with rho = 0.01.
TEST(TwoGridSpectrumTest, LongDownstreamChainsKeepEqualWeights)
{
  constexpr std::size_t chain = 250;
  constexpr std::size_t tail = 210;
  constexpr std::size_t first_chain = 2;
  constexpr std::size_t first_tail = first_chain + chain;
  constexpr std::size_t second_chain = first_tail + tail;
  constexpr std::size_t n = second_chain + chain;
  std::vector<std::vector<double>> transfer(n, std::vector<double>(n, 0.0));
  transfer[0][1] = 0.01;
  transfer[1][0] = 0.01;
  transfer[first_chain][0] = 0.9;
  transfer[second_chain][1] = 0.9;
  for (std::size_t k = 1; k < chain; ++k)
  {
    transfer[first_chain + k][first_chain + k - 1] = 0.9;
    transfer[second_chain + k][second_chain + k - 1] = 0.9;
  }
  transfer[first_tail][first_tail - 1] = 1.0e-24;
  for (std::size_t k = 1; k < tail; ++k)
    transfer[first_tail + k][first_tail + k - 1] = 1.0e-24;
  const auto xs = MakeXS(std::vector<double>(n, 1.0), transfer);
  const auto info = MakeTwoGridCollapsedInfo(xs,
                                             std::vector<double>(n, 1.0),
                                             EnergyCollapseScheme::JFULL,
                                             0,
                                             static_cast<unsigned int>(n - 1));
  ASSERT_EQ(info.spectrum.size(), n);
  EXPECT_NEAR(info.spectrum[first_tail - 1], 89.0 / 180.0, 1.0e-12);
  EXPECT_NEAR(info.spectrum[n - 1], 89.0 / 180.0, 1.0e-12);
  constexpr double rho = 0.01;
  for (std::size_t g = first_chain; g < n; ++g)
  {
    double input = 0.0;
    for (std::size_t gp = 0; gp < n; ++gp)
      input += transfer[g][gp] * info.spectrum[gp];
    EXPECT_NEAR(rho * info.spectrum[g], input, 1.0e-12 * input + 1.0e-300) << "group " << g;
  }
}

// A downstream group with a removal near the smallest normal double has a Jacobi coefficient
// C(2,0) = 5.1 / sigma_t[2] of 1.7e308 for sigma_t[2] = 3e-308 and 2.04e308 for 2.5e-308. The
// second exceeds the range of a double itself. The pair has rho = 0.3 and weights (2/3, 1/3), so
// the weight of group 2 is C(2,0) (2/3) / 0.3, which exceeds the range of a double in both cases.
// Normalized, group 2 carries all but about 1e-308 of the weight, and D = (1, 1, 9) collapses to 9.
TEST(TwoGridSpectrumTest, LargeDownstreamCoefficientDoesNotOverflow)
{
  for (const double removal : {3.0e-308, 2.5e-308})
  {
    SCOPED_TRACE(removal);
    const auto xs =
      MakeXS({6.0, 6.0, removal}, {{0.0, 3.6, 0.0}, {0.9, 0.0, 0.0}, {5.1, 0.0, 0.0}});
    const auto info =
      MakeTwoGridCollapsedInfo(xs, {1.0, 1.0, 9.0}, EnergyCollapseScheme::JFULL, 0, 2);
    ExpectSpectrum(info.spectrum, {0.0, 0.0, 1.0});
    EXPECT_NEAR(info.collapsed_D, 9.0, 1.0e-12);
  }
}

// The collapsed diffusion coefficient weights the supplied coefficients, not those of the cross
// section, by the spectrum. For the two-group case above, xi = (1/6, 5/6), so D = (2, 8) collapses
// to 2/6 + 40/6 = 7.
TEST(TwoGridSpectrumTest, CollapsedDiffusionUsesSuppliedCoefficients)
{
  const auto xs = MakeXS({1.0, 2.0}, {{0.5, 0.09}, {0.45, 1.9}});
  const auto info = MakeTwoGridCollapsedInfo(xs, {2.0, 8.0}, EnergyCollapseScheme::JFULL, 0, 1);
  EXPECT_NEAR(info.collapsed_D, 7.0, 1.0e-10);
}

// A coefficient vector that does not have one entry per group of the cross section is rejected.
TEST(TwoGridSpectrumTest, WrongNumberOfDiffusionCoefficientsThrows)
{
  const auto xs = MakeXS({1.0, 2.0}, {{0.5, 0.09}, {0.45, 1.9}});
  EXPECT_THROW(MakeTwoGridCollapsedInfo(xs, {}, EnergyCollapseScheme::JFULL, 0, 1),
               std::logic_error);
  EXPECT_THROW(MakeTwoGridCollapsedInfo(xs, {2.0}, EnergyCollapseScheme::JFULL, 0, 1),
               std::logic_error);
  EXPECT_THROW(MakeTwoGridCollapsedInfo(xs, {2.0, 8.0, 1.0}, EnergyCollapseScheme::JFULL, 0, 1),
               std::logic_error);
}
