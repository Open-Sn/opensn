// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/xsfile.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <array>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <memory>
#include <vector>
#include <stdexcept>

using namespace opensn;

namespace
{

std::filesystem::path
MakeTempPath(const std::string& stem, const std::string& extension)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  return std::filesystem::temp_directory_path() /
         (stem + "_r" + std::to_string(mpi_comm.rank()) + "_" + std::to_string(now) + extension);
}

void
WriteU32(std::ostream& out, const std::uint32_t value)
{
  std::array<char, sizeof(value)> bytes{};
  std::memcpy(bytes.data(), &value, sizeof(value));
  out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

/// Writes a two-group OpenSn cross-section file. Empty bounds omit GROUP_STRUCTURE. The extra
/// text is appended verbatim.
std::string
MakeTempXSFile(const std::vector<double>& bounds = {1.0, 0.1, 0.01}, const std::string& extra = "")
{
  const auto path = MakeTempPath("opensn_xsfile_test", ".xs");

  std::ofstream out(path);
  out << std::setprecision(17);
  out << "NUM_GROUPS 2\n";
  if (not bounds.empty())
  {
    out << "GROUP_STRUCTURE_BEGIN\n";
    for (const double bound : bounds)
      out << bound << "\n";
    out << "GROUP_STRUCTURE_END\n";
  }
  out << "SIGMA_T_BEGIN\n";
  out << "0 1.0\n";
  out << "1 2.0\n";
  out << "SIGMA_T_END\n";
  out << "SIGMA_A_BEGIN\n";
  out << "0 0.5\n";
  out << "1 1.5\n";
  out << "SIGMA_A_END\n";
  out << extra;
  out.close();

  return path.string();
}

/// Writes a three-group OpenSn cross-section file with two scattering moments. The header text is
/// written before NUM_GROUPS and the extra text after the SIGMA_A block, both verbatim.
std::string
MakeTempThreeGroupXSFile(const std::string& extra, const std::string& header = "")
{
  const auto path = MakeTempPath("opensn_xsfile_3g_test", ".xs");

  std::ofstream out(path);
  out << header;
  out << "NUM_GROUPS 3\n";
  out << "NUM_MOMENTS 2\n";
  out << "SIGMA_T_BEGIN\n0 1.0\n1 2.0\n2 3.0\nSIGMA_T_END\n";
  out << "SIGMA_A_BEGIN\n0 0.5\n1 0.25\n2 0.125\nSIGMA_A_END\n";
  out << extra;
  out.close();

  return path.string();
}

/// Fission data for MakeTempThreeGroupXSFile: fission in the first two groups, born in the first.
std::string
ThreeGroupFission()
{
  return "SIGMA_F_BEGIN\n0 0.25\n1 0.5\n2 0.125\nSIGMA_F_END\n"
         "NU_BEGIN\n0 2.5\n1 2.5\n2 2.5\nNU_END\n"
         "CHI_BEGIN\n0 1.0\n1 0.0\n2 0.0\nCHI_END\n";
}

/// Returns an ENERGY_DEPOSITION block with one "g value" line per entry.
std::string
EnergyDepositionBlock(const std::vector<std::pair<unsigned int, std::string>>& entries)
{
  std::string block = "ENERGY_DEPOSITION_BEGIN\n";
  for (const auto& [g, value] : entries)
    block += std::to_string(g) + " " + value + "\n";
  return block + "ENERGY_DEPOSITION_END\n";
}

/// Reads the file with XSFile, removes it, and returns the reader.
std::unique_ptr<XSFile>
ReadAndRemove(const std::string& fname)
{
  auto xs = std::make_unique<XSFile>(fname);
  try
  {
    xs->Read();
  }
  catch (...)
  {
    std::filesystem::remove(fname);
    throw;
  }
  std::filesystem::remove(fname);
  return xs;
}

/// Loads the file as a MultiGroupXS and removes it.
MultiGroupXS
LoadAndRemove(const std::string& fname)
{
  try
  {
    auto xs = MultiGroupXS::LoadFromOpenSn(fname);
    std::filesystem::remove(fname);
    return xs;
  }
  catch (...)
  {
    std::filesystem::remove(fname);
    throw;
  }
}

/// Returns a one-dimensional section of a three-group file with the given line for group 1.
std::string
OneDimensionalSection(const std::string& keyword, const std::string& line)
{
  return keyword + "_BEGIN\n0 0.5\n" + line + "\n2 0.125\n" + keyword + "_END\n";
}

/// Expects the section with the given line to be refused with a message that contains the given
/// text and names the line of the file.
void
ExpectEntryRefused(const std::string& keyword, const std::string& line, const std::string& message)
{
  const auto fname = MakeTempThreeGroupXSFile(OneDimensionalSection(keyword, line));
  try
  {
    ReadAndRemove(fname);
    ADD_FAILURE() << keyword << " line \"" << line << "\" was accepted";
  }
  catch (const std::logic_error& err)
  {
    const std::string what = err.what();
    EXPECT_NE(what.find(message), std::string::npos) << what;
    // Twelve lines precede the section; the line comes after its BEGIN and the group 0 entry.
    EXPECT_NE(what.find("Line number 15\n"), std::string::npos) << what;
  }
  EXPECT_FALSE(std::filesystem::exists(fname));
}

} // namespace

TEST(XSFileTest, RejectsMissingTotalEvenWithAbsorption)
{
  const auto path = MakeTempPath("opensn_missing_total", ".xs");
  std::ofstream(path)
    << "NUM_GROUPS 1\nNUM_MOMENTS 1\n"
    << "SIGMA_A_BEGIN\n0 0.25\nSIGMA_A_END\n"
    << "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.5\nTRANSFER_MOMENTS_END\n";
  EXPECT_THROW(LoadAndRemove(path.string()), std::logic_error);
}

TEST(XSFileTest, ReadMinimalFile)
{
  const std::string fname = MakeTempXSFile();
  XSFile xs(fname);
  xs.Read();

  EXPECT_EQ(xs.num_groups_, 2U);
  ASSERT_EQ(xs.e_bounds_.size(), 3U);
  EXPECT_NEAR(xs.e_bounds_[0], 1.0, 1e-12);
  EXPECT_NEAR(xs.e_bounds_[1], 0.1, 1e-12);
  EXPECT_NEAR(xs.e_bounds_[2], 0.01, 1e-12);

  ASSERT_EQ(xs.sigma_t_.size(), 2U);
  EXPECT_NEAR(xs.sigma_t_[0], 1.0, 1e-12);
  EXPECT_NEAR(xs.sigma_t_[1], 2.0, 1e-12);

  ASSERT_EQ(xs.sigma_a_.size(), 2U);
  EXPECT_NEAR(xs.sigma_a_[0], 0.5, 1e-12);
  EXPECT_NEAR(xs.sigma_a_[1], 1.5, 1e-12);

  std::filesystem::remove(fname);
}

TEST(MultiGroupXSTest, CombineAllowsInputsWithoutEnergyBounds)
{
  const auto bounded_file = MakeTempXSFile();
  const auto unbounded_file = MakeTempXSFile({});
  const auto other_bounds_file = MakeTempXSFile({2.0, 0.1, 0.01});
  auto bounded = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(bounded_file));
  auto unbounded = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(unbounded_file));
  auto other_bounds =
    std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(other_bounds_file));
  std::filesystem::remove(bounded_file);
  std::filesystem::remove(unbounded_file);
  std::filesystem::remove(other_bounds_file);
  ASSERT_TRUE(bounded->HasEnergyGroupBounds());
  ASSERT_FALSE(unbounded->HasEnergyGroupBounds());

  // Bounds come from whichever input supplies them, regardless of order.
  for (const auto& combined : {MultiGroupXS::Combine({{bounded, 1.0}, {unbounded, 1.0}}),
                               MultiGroupXS::Combine({{unbounded, 1.0}, {bounded, 1.0}})})
  {
    ASSERT_TRUE(combined.HasEnergyGroupBounds());
    for (unsigned int g = 0; g < 2; ++g)
      EXPECT_EQ(combined.GetEnergyGroupBounds(g), bounded->GetEnergyGroupBounds(g));
    EXPECT_DOUBLE_EQ(combined.GetSigmaTotal()[1], 4.0);
  }

  const auto unbounded_only = MultiGroupXS::Combine({{unbounded, 1.0}, {unbounded, 1.0}});
  EXPECT_FALSE(unbounded_only.HasEnergyGroupBounds());

  EXPECT_THROW(MultiGroupXS::Combine({{bounded, 1.0}, {unbounded, 1.0}, {other_bounds, 1.0}}),
               std::logic_error);
}

TEST(MultiGroupXSTest, EnergyBoundsMatchWithinRoundoff)
{
  // Bounds that differ only by round-off must be accepted; a real mismatch must not.
  const auto bounded_file = MakeTempXSFile();
  const auto nearby_file = MakeTempXSFile({1.0 * (1.0 + 1.0e-9), 0.1 * (1.0 - 1.0e-9), 0.01});
  const auto different_file = MakeTempXSFile({1.0, 0.1 * (1.0 + 1.0e-3), 0.01});
  auto bounded = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(bounded_file));
  auto nearby = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(nearby_file));
  auto different = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(different_file));
  std::filesystem::remove(bounded_file);
  std::filesystem::remove(nearby_file);
  std::filesystem::remove(different_file);
  ASSERT_NE(bounded->GetEnergyGroupBounds(0), nearby->GetEnergyGroupBounds(0));

  EXPECT_NO_THROW(MultiGroupXS::Combine({{bounded, 1.0}, {nearby, 1.0}}));
  EXPECT_THROW(MultiGroupXS::Combine({{bounded, 1.0}, {different, 1.0}}), std::logic_error);

  EXPECT_NO_THROW(MultiGroupXS::ResolveEnergyGroupStructure({{0, bounded}, {1, nearby}}, 2));
  EXPECT_THROW(MultiGroupXS::ResolveEnergyGroupStructure({{0, bounded}, {1, different}}, 2),
               std::invalid_argument);
}

TEST(MultiGroupXSTest, AdjointModeWithoutTransferMatrices)
{
  // A file without a TRANSFER_MOMENTS block describes a material with no scattering, so it has
  // no transfer matrices. Its adjoint has no scattering either.
  const auto fname = MakeTempXSFile();
  auto xs = MultiGroupXS::LoadFromOpenSn(fname);
  std::filesystem::remove(fname);
  ASSERT_TRUE(xs.GetTransferMatrices().empty());

  for (const bool adjoint : {true, false, true})
  {
    xs.SetAdjointMode(adjoint);
    EXPECT_EQ(xs.GetAdjointMode(), adjoint);
    for (const auto& S_ell : xs.GetTransferMatrices())
      for (unsigned int g = 0; g < xs.GetNumGroups(); ++g)
        for (const auto& entry : S_ell.Row(g))
          EXPECT_EQ(entry.value, 0.0);
    ASSERT_EQ(xs.GetSigmaTotal().size(), 2U);
    EXPECT_EQ(xs.GetSigmaTotal()[0], 1.0);
    EXPECT_EQ(xs.GetSigmaTotal()[1], 2.0);
  }
}

TEST(MultiGroupXSTest, AdjointProductionWithoutTransferMatrices)
{
  // A fissionable material without scattering has no transfer matrices, but adjoint mode must
  // still transpose its production matrix, and scaling must scale the transpose. NUM_MOMENTS 2
  // without a TRANSFER_MOMENTS block gives scattering order 1 and still no transfer matrices.
  const auto fname = MakeTempXSFile({1.0, 0.1, 0.01},
                                    "NUM_MOMENTS 2\n"
                                    "SIGMA_F_BEGIN\n0 0.25\n1 0.5\nSIGMA_F_END\n"
                                    "NU_BEGIN\n0 2.5\n1 2.0\nNU_END\n"
                                    "CHI_BEGIN\n0 0.75\n1 0.25\nCHI_END\n");
  auto xs = MultiGroupXS::LoadFromOpenSn(fname);
  std::filesystem::remove(fname);
  ASSERT_TRUE(xs.IsFissionable());
  ASSERT_TRUE(xs.GetTransferMatrices().empty());

  // F[g][g'] = chi[g] * nu_sigma_f[g'], with chi = (0.75, 0.25) and nu_sigma_f = (0.625, 1.0).
  // These values and their doubles are exact in binary.
  using Matrix = std::vector<std::vector<double>>;
  const Matrix F = {{0.46875, 0.75}, {0.15625, 0.25}};
  const Matrix F_transpose = {{0.46875, 0.15625}, {0.75, 0.25}};
  const Matrix twice_F = {{0.9375, 1.5}, {0.3125, 0.5}};
  const Matrix twice_F_transpose = {{0.9375, 0.3125}, {1.5, 0.5}};
  EXPECT_EQ(xs.GetProductionMatrix(), F);

  xs.SetAdjointMode(true);
  EXPECT_TRUE(xs.GetTransferMatrices().empty());
  EXPECT_EQ(xs.GetProductionMatrix(), F_transpose);

  xs.Scale(2.0);
  EXPECT_TRUE(xs.GetAdjointMode());
  EXPECT_TRUE(xs.GetTransferMatrices().empty());
  EXPECT_EQ(xs.GetNuSigmaF(), (std::vector<double>{1.25, 2.0}));
  EXPECT_EQ(xs.GetProductionMatrix(), twice_F_transpose);

  xs.SetAdjointMode(false);
  EXPECT_EQ(xs.GetProductionMatrix(), twice_F);
  xs.SetAdjointMode(true);
  EXPECT_EQ(xs.GetProductionMatrix(), twice_F_transpose);
}

TEST(MultiGroupXSTest, AdjointModeTransposesEveryTransferMoment)
{
  // Adjoint mode transposes every transfer matrix that the file defines, here P0 and P1, and
  // scaling in adjoint mode scales them.
  const auto fname = MakeTempXSFile({1.0, 0.1, 0.01},
                                    "NUM_MOMENTS 2\n"
                                    "TRANSFER_MOMENTS_BEGIN\n"
                                    "M_GFROM_GTO_VAL 0 0 0 0.25\n"
                                    "M_GFROM_GTO_VAL 0 0 1 0.125\n"
                                    "M_GFROM_GTO_VAL 0 1 1 0.375\n"
                                    "M_GFROM_GTO_VAL 1 0 0 0.0625\n"
                                    "M_GFROM_GTO_VAL 1 0 1 0.03125\n"
                                    "M_GFROM_GTO_VAL 1 1 1 0.09375\n"
                                    "TRANSFER_MOMENTS_END\n");
  auto xs = MultiGroupXS::LoadFromOpenSn(fname);
  std::filesystem::remove(fname);

  // S[ell][g][g'] is the moment-ell transfer from group g' to group g.
  const std::vector<std::vector<std::vector<double>>> S = {{{0.25, 0.0}, {0.125, 0.375}},
                                                           {{0.0625, 0.0}, {0.03125, 0.09375}}};
  const auto check = [&](const bool adjoint, const double factor)
  {
    ASSERT_EQ(xs.GetTransferMatrices().size(), 2U);
    for (unsigned int ell = 0; ell < 2; ++ell)
      for (unsigned int g = 0; g < 2; ++g)
        for (unsigned int gp = 0; gp < 2; ++gp)
          EXPECT_EQ(xs.GetTransferMatrix(ell).GetValueIJ(g, gp),
                    factor * (adjoint ? S[ell][gp][g] : S[ell][g][gp]));
  };

  check(false, 1.0);
  xs.SetAdjointMode(true);
  check(true, 1.0);
  xs.Scale(2.0);
  check(true, 2.0);
  xs.SetAdjointMode(false);
  check(false, 2.0);
}

TEST(MultiGroupXSTest, AdjointModeWithNumMomentsAfterTransferMoments)
{
  // The reader sizes the TRANSFER_MOMENTS block by the NUM_MOMENTS read before it, or one moment
  // if none was. With NUM_MOMENTS 2 after the block, the file yields one transfer matrix and
  // scattering order 1. Adjoint mode must transpose the transfer matrix that exists, and scaling
  // in adjoint mode must scale it.
  const auto fname = MakeTempXSFile({1.0, 0.1, 0.01},
                                    "TRANSFER_MOMENTS_BEGIN\n"
                                    "M_GFROM_GTO_VAL 0 0 0 0.25\n"
                                    "M_GFROM_GTO_VAL 0 0 1 0.125\n"
                                    "M_GFROM_GTO_VAL 0 1 1 0.375\n"
                                    "TRANSFER_MOMENTS_END\n"
                                    "NUM_MOMENTS 2\n");
  auto xs = MultiGroupXS::LoadFromOpenSn(fname);
  std::filesystem::remove(fname);
  ASSERT_EQ(xs.GetScatteringOrder(), 1U);

  // S[g][g'] is the P0 transfer from group g' to group g.
  const std::vector<std::vector<double>> S = {{0.25, 0.0}, {0.125, 0.375}};
  const auto check = [&](const bool adjoint, const double factor)
  {
    ASSERT_EQ(xs.GetTransferMatrices().size(), 1U);
    for (unsigned int g = 0; g < 2; ++g)
      for (unsigned int gp = 0; gp < 2; ++gp)
        EXPECT_EQ(xs.GetTransferMatrix(0).GetValueIJ(g, gp),
                  factor * (adjoint ? S[gp][g] : S[g][gp]));
  };

  check(false, 1.0);
  xs.SetAdjointMode(true);
  check(true, 1.0);
  xs.Scale(2.0);
  check(true, 2.0);
  xs.SetAdjointMode(false);
  check(false, 2.0);
}

TEST(MultiGroupXSTest, AdjointModeAfterScalingInForwardMode)
{
  // Scaling in forward mode must reach the transposes built by an earlier switch to adjoint mode.
  // After adjoint, forward, Scale, and adjoint again, the transfer and production matrices must be
  // the transposes of the scaled data.
  const auto fname = MakeTempXSFile({1.0, 0.1, 0.01},
                                    "NUM_MOMENTS 2\n"
                                    "TRANSFER_MOMENTS_BEGIN\n"
                                    "M_GFROM_GTO_VAL 0 0 0 0.25\n"
                                    "M_GFROM_GTO_VAL 0 0 1 0.125\n"
                                    "M_GFROM_GTO_VAL 0 1 1 0.375\n"
                                    "M_GFROM_GTO_VAL 1 0 0 0.0625\n"
                                    "M_GFROM_GTO_VAL 1 0 1 0.03125\n"
                                    "M_GFROM_GTO_VAL 1 1 1 0.09375\n"
                                    "TRANSFER_MOMENTS_END\n"
                                    "SIGMA_F_BEGIN\n0 0.25\n1 0.5\nSIGMA_F_END\n"
                                    "NU_BEGIN\n0 2.5\n1 2.0\nNU_END\n"
                                    "CHI_BEGIN\n0 0.75\n1 0.25\nCHI_END\n");
  auto xs = MultiGroupXS::LoadFromOpenSn(fname);
  std::filesystem::remove(fname);
  ASSERT_TRUE(xs.IsFissionable());

  // S[ell][g][g'] is the moment-ell transfer from group g' to group g, and
  // F[g][g'] = chi[g] * nu_sigma_f[g']. These values and their doubles are exact in binary.
  const std::vector<std::vector<std::vector<double>>> S = {{{0.25, 0.0}, {0.125, 0.375}},
                                                           {{0.0625, 0.0}, {0.03125, 0.09375}}};
  const std::vector<std::vector<double>> F = {{0.46875, 0.75}, {0.15625, 0.25}};
  const auto check = [&](const bool adjoint, const double factor)
  {
    ASSERT_EQ(xs.GetAdjointMode(), adjoint);
    ASSERT_EQ(xs.GetTransferMatrices().size(), 2U);
    for (unsigned int ell = 0; ell < 2; ++ell)
      for (unsigned int g = 0; g < 2; ++g)
        for (unsigned int gp = 0; gp < 2; ++gp)
          EXPECT_EQ(xs.GetTransferMatrix(ell).GetValueIJ(g, gp),
                    factor * (adjoint ? S[ell][gp][g] : S[ell][g][gp]));
    const auto& P = xs.GetProductionMatrix();
    ASSERT_EQ(P.size(), 2U);
    for (unsigned int g = 0; g < 2; ++g)
    {
      ASSERT_EQ(P[g].size(), 2U);
      for (unsigned int gp = 0; gp < 2; ++gp)
        EXPECT_EQ(P[g][gp], factor * (adjoint ? F[gp][g] : F[g][gp]));
    }
  };

  check(false, 1.0);
  xs.SetAdjointMode(true);
  check(true, 1.0);
  xs.SetAdjointMode(false);
  xs.Scale(2.0);
  check(false, 2.0);
  xs.SetAdjointMode(true);
  check(true, 2.0);
}

TEST(CEPXS, CoupledEnergyBounds)
{
  // In this 40-electron/40-photon library both species share the upper energy.
  // The first photon group must not start at the electron cutoff (0.01 MeV).
  const auto path = std::string(OPENSN_TEST_ROOT) + "/assets/xs/Cu_40ge_40gp_p15_CEPXS_CSDA.bxslib";
  EXPECT_THROW(MultiGroupXS::LoadFromCEPXS(path, 0, true), std::invalid_argument);
  const auto xs = MultiGroupXS::LoadFromCEPXS(path, 0, true, {"electron", "photon"});
  EXPECT_TRUE(xs.HasEnergyGroupBounds());
  const auto [upper_e, lower_e] = xs.GetEnergyGroupBounds(0);
  const auto [upper_p, lower_p] = xs.GetEnergyGroupBounds(40);
  EXPECT_DOUBLE_EQ(upper_p, upper_e);
  EXPECT_NEAR(lower_p, 0.987468344135375, 1.e-14);
  EXPECT_NEAR(0.5 * (upper_p + lower_p), 1.0, 1.e-8);
  EXPECT_NEAR(xs.GetDeltaE()[40], upper_e - lower_p, 1.e-14);
  EXPECT_GT(upper_e, lower_e);
  EXPECT_THROW(xs.GetEnergyGroupBounds(xs.GetNumGroups()), std::out_of_range);

  const auto& particle_types = xs.GetParticleTypes();
  ASSERT_EQ(particle_types.size(), 80);
  EXPECT_TRUE(std::all_of(particle_types.begin(),
                          particle_types.begin() + 40,
                          [](const auto type) { return type == ParticleType::ELECTRON; }));
  EXPECT_TRUE(std::all_of(particle_types.begin() + 40,
                          particle_types.end(),
                          [](const auto type) { return type == ParticleType::PHOTON; }));

  EXPECT_NO_THROW(MultiGroupXS::LoadFromCEPXS(path, 0, true, {"electron", "photon"}));
  EXPECT_THROW(MultiGroupXS::LoadFromCEPXS(path, 0, true, {"electron"}), std::invalid_argument);
  EXPECT_THROW(MultiGroupXS::LoadFromCEPXS(path, 0, true, {"photon", "electron"}),
               std::invalid_argument);
  EXPECT_THROW(MultiGroupXS::LoadFromCEPXS(path, 0, true, {"electron", "electron"}),
               std::invalid_argument);
  EXPECT_THROW(MultiGroupXS::LoadFromCEPXS(path, 0, true, {"electron", "muon"}),
               std::invalid_argument);
}

TEST(CEPXS, RejectsMalformedFortranRecords)
{
  const auto fixture =
    std::filesystem::path(OPENSN_TEST_ROOT) / "assets/xs/cepxs_synthetic_csda_3g.bxslib";

  const auto partial_header = MakeTempPath("opensn_cepxs_partial_header", ".bxslib");
  std::filesystem::copy_file(fixture, partial_header);
  {
    std::ofstream out(partial_header, std::ios::binary | std::ios::app);
    out.put('\0');
  }
  EXPECT_THROW(MultiGroupXS::LoadFromCEPXS(partial_header.string(), 0, true), std::runtime_error);
  std::filesystem::remove(partial_header);

  const auto oversized_record = MakeTempPath("opensn_cepxs_oversized_record", ".bxslib");
  {
    std::ofstream out(oversized_record, std::ios::binary);
    const std::uint32_t title_size = 1;
    WriteU32(out, title_size);
    out.put('X');
    WriteU32(out, title_size);
    const std::uint32_t oversized_marker = std::numeric_limits<std::uint32_t>::max();
    WriteU32(out, oversized_marker);
  }
  EXPECT_THROW(MultiGroupXS::LoadFromCEPXS(oversized_record.string(), 0, true), std::runtime_error);
  std::filesystem::remove(oversized_record);
}

TEST(CEPXS, ScaleAndCombine)
{
  for (const bool csda : {false, true})
  {
    SCOPED_TRACE(csda);
    const auto original = MultiGroupXS::LoadFromCEPXS(
      std::string(OPENSN_TEST_ROOT) + "/assets/xs/Cu_40ge_40gp_p15_CEPXS_CSDA.bxslib",
      0,
      csda,
      csda ? std::vector<std::string>{"electron", "photon"} : std::vector<std::string>{});
    // Only the CSDA row layout carries stopping power; legacy imports leave it absent.
    EXPECT_EQ(original.GetStoppingPower().empty(), not csda);
    EXPECT_EQ(original.GetByName("stopping_power") == nullptr, not csda);
    ASSERT_TRUE(original.HasCustomXS("cepxs_charge_deposition"));
    ASSERT_TRUE(original.HasCustomXS("cepxs_secondary_production"));
    EXPECT_EQ(original.GetCustomXS("charge_deposition"),
              original.GetCustomXS("cepxs_charge_deposition"));

    const auto CheckScaled = [&](const MultiGroupXS& xs, const double factor)
    {
      const auto CheckVector = [factor](const auto& actual, const auto& base)
      {
        ASSERT_EQ(actual.size(), base.size());
        for (size_t i = 0; i < base.size(); ++i)
          EXPECT_NEAR(
            actual[i], factor * base[i], 1.e-12 * std::max(1.0, std::abs(factor * base[i])));
      };
      CheckVector(xs.GetSigmaTotal(), original.GetSigmaTotal());
      CheckVector(xs.GetSigmaAbsorption(), original.GetSigmaAbsorption());
      CheckVector(xs.GetEnergyDeposition(), original.GetEnergyDeposition());
      CheckVector(xs.GetStoppingPower(), original.GetStoppingPower());
      for (const auto& name : original.GetCustomXSNames())
        CheckVector(xs.GetCustomXS(name), original.GetCustomXS(name));
      ASSERT_EQ(xs.GetTransferMatrices().size(), original.GetTransferMatrices().size());
      for (size_t m = 0; m < original.GetTransferMatrices().size(); ++m)
        for (unsigned int g = 0; g < original.GetNumGroups(); ++g)
        {
          const auto& actual = xs.GetTransferMatrices()[m];
          const auto& base = original.GetTransferMatrices()[m];
          EXPECT_EQ(actual.rowI_indices[g], base.rowI_indices[g]);
          CheckVector(actual.rowI_values[g], base.rowI_values[g]);
        }
      for (unsigned int g = 0; g < original.GetNumGroups(); ++g)
        EXPECT_EQ(xs.GetEnergyGroupBounds(g), original.GetEnergyGroupBounds(g));
      EXPECT_EQ(xs.GetDeltaE(), original.GetDeltaE());
    };

    auto first = std::make_shared<MultiGroupXS>(original);
    first->Scale(2.0);
    CheckScaled(*first, 2.0);
    first->Scale(3.0);
    CheckScaled(*first, 3.0); // Factors are absolute, not cumulative.
    auto second = std::make_shared<MultiGroupXS>(original);
    second->Scale(0.5);
    auto combined = MultiGroupXS::Combine({{first, 0.25}, {second, 0.5}});
    CheckScaled(combined, 1.0); // 0.25 * 3 + 0.5 * 0.5 = 1.
    combined.Scale(2.0);
    CheckScaled(combined, 2.0);
    combined.Scale(1.0);
    CheckScaled(combined, 1.0);
    CheckScaled(*first, 3.0);
    CheckScaled(*second, 0.5);
    first->Scale(0.0);
    CheckScaled(*first, 0.0);
    first->Scale(1.0);
    CheckScaled(*first, 1.0);
  }
}

TEST(XSFileTest, ReadEnergyDeposition)
{
  // The values must be stored as parsed, in their own groups, whatever the line order, the number
  // of moments, and the other sections of the file.
  const std::vector<std::string> text = {"0.1", "-2.5e-3", "0.12345678901234567"};
  const auto xs = LoadAndRemove(MakeTempThreeGroupXSFile(
    EnergyDepositionBlock({{2, text[2]}, {0, text[0]}, {1, text[1]}}) + "# trailing comment\n"));

  const auto& ed = xs.GetEnergyDeposition();
  ASSERT_EQ(ed.size(), 3U);
  for (unsigned int g = 0; g < 3; ++g)
    EXPECT_EQ(ed[g], std::stod(text[g])) << "group " << g;
  EXPECT_EQ(xs.GetSigmaAbsorption(), (std::vector<double>{0.5, 0.25, 0.125}));
  EXPECT_EQ(xs.GetSigmaTotal(), (std::vector<double>{1.0, 2.0, 3.0}));
  EXPECT_EQ(xs.GetScatteringOrder(), 1U);
}

TEST(XSFileTest, EnergyDepositionBeforeOtherSections)
{
  // The section may come right after NUM_GROUPS, and omitted groups read as zero.
  const auto path = MakeTempPath("opensn_xsfile_ed_first_test", ".xs");
  {
    std::ofstream out(path);
    out << "NUM_GROUPS 2\n"
           "ENERGY_DEPOSITION_BEGIN\n1 0.75\nENERGY_DEPOSITION_END\n"
           "SIGMA_T_BEGIN\n0 1.0\n1 2.0\nSIGMA_T_END\n"
           "SIGMA_A_BEGIN\n0 0.5\n1 1.5\nSIGMA_A_END\n";
  }
  const auto xs = LoadAndRemove(path.string());
  EXPECT_EQ(xs.GetEnergyDeposition(), (std::vector<double>{0.0, 0.75}));
  EXPECT_EQ(xs.GetSigmaTotal(), (std::vector<double>{1.0, 2.0}));
  EXPECT_EQ(xs.GetSigmaAbsorption(), (std::vector<double>{0.5, 1.5}));
}

TEST(XSFileTest, EnergyDepositionKeepsEverySignAndZero)
{
  // Any finite value is accepted, of either sign, and a uniformly zero section is kept.
  const auto mixed = LoadAndRemove(
    MakeTempThreeGroupXSFile(EnergyDepositionBlock({{0, "-1.5"}, {1, "0.0"}, {2, "2.0"}})));
  EXPECT_EQ(mixed.GetEnergyDeposition(), (std::vector<double>{-1.5, 0.0, 2.0}));

  const auto zero = LoadAndRemove(
    MakeTempThreeGroupXSFile(EnergyDepositionBlock({{0, "0.0"}, {1, "0.0"}, {2, "0.0"}})));
  EXPECT_EQ(zero.GetEnergyDeposition(), (std::vector<double>{0.0, 0.0, 0.0}));
  const auto* by_name = zero.GetByName("energy_deposition");
  ASSERT_NE(by_name, nullptr);
  EXPECT_EQ(*by_name, (std::vector<double>{0.0, 0.0, 0.0}));
}

TEST(XSFileTest, EnergyDepositionRefusals)
{
  const auto ExpectRefused = [](const std::string& extra, const std::string& header = "")
  {
    const auto fname = MakeTempThreeGroupXSFile(extra, header);
    EXPECT_THROW(ReadAndRemove(fname), std::logic_error) << extra;
    EXPECT_FALSE(std::filesystem::exists(fname));
  };
  const auto block = EnergyDepositionBlock({{0, "0.1"}, {1, "0.2"}, {2, "0.3"}});

  // Non-finite and unparsable values.
  for (const std::string bad : {"nan", "inf", "-inf", "1e400", "-1e400", "abc"})
    ExpectRefused(EnergyDepositionBlock({{0, "0.1"}, {1, bad}, {2, "0.3"}}));

  // A duplicate section.
  ExpectRefused(block + block);
  ExpectRefused(block + EnergyDepositionBlock({{0, "0.4"}}));

  // More entries than groups: a group index out of range, or a group given twice.
  ExpectRefused(EnergyDepositionBlock({{0, "0.1"}, {1, "0.2"}, {2, "0.3"}, {3, "0.4"}}));
  ExpectRefused(EnergyDepositionBlock({{0, "0.1"}, {1, "0.2"}, {2, "0.3"}, {1, "0.4"}}));

  // A line without a value, and a section that does not end.
  ExpectRefused("ENERGY_DEPOSITION_BEGIN\n0 0.1\n1\n2 0.3\nENERGY_DEPOSITION_END\n");
  ExpectRefused("ENERGY_DEPOSITION_BEGIN\n0 0.1\n1 0.2\n2 0.3\n");

  // The section before NUM_GROUPS, with entries and without.
  ExpectRefused("", block);
  ExpectRefused("", "ENERGY_DEPOSITION_BEGIN\nENERGY_DEPOSITION_END\n");
  {
    const auto fname = MakeTempThreeGroupXSFile("", block);
    try
    {
      ReadAndRemove(fname);
      ADD_FAILURE() << "a section before NUM_GROUPS was accepted";
    }
    catch (const std::logic_error& err)
    {
      EXPECT_NE(std::string(err.what()).find("NUM_GROUPS must be specified"), std::string::npos)
        << err.what();
    }
  }
}

TEST(XSFileTest, OneDimensionalEntryMessages)
{
  // Every one-dimensional section reads "<index> <value>" lines the same way, and each refusal
  // states its own cause.
  for (const std::string keyword : {"ENERGY_DEPOSITION", "INV_VELOCITY"})
  {
    SCOPED_TRACE(keyword);
    const auto index_message = [&keyword](const std::string& index, const std::string& cause)
    {
      std::ostringstream message;
      message << "Index \"" << index << "\" in " << keyword << " " << cause;
      return message.str();
    };

    // The index is written with digits only.
    for (const std::string bad : {"-1", "+1"})
      ExpectEntryRefused(
        keyword, bad + " 0.25", index_message(bad, "does not start with a digit."));
    for (const std::string bad : {"1.5", "1.0", "1e0", "0x1"})
      ExpectEntryRefused(keyword, bad + " 0.25", index_message(bad, "is not an integer."));
    const std::string huge = "99999999999999999999999";
    ExpectEntryRefused(keyword, huge + " 0.25", index_message(huge, "is out of range."));

    // The value follows the index on the same line and is a number.
    for (const std::string line : {"1", "1   ", "1 # no value"})
      ExpectEntryRefused(keyword, line, "Missing value after index 1 in " + keyword + ".");
    for (const std::string bad : {"abc", "-"})
      ExpectEntryRefused(keyword,
                         "1 " + bad,
                         "Failed parsing indexed 1D data line in " + keyword +
                           ": the value after index 1 is not a number.");
  }
}

TEST(XSFileTest, OneDimensionalEntryTrailingText)
{
  // Only whitespace or a comment may follow the value of a one-dimensional entry.
  const std::vector<std::pair<std::string, std::string>> refused = {
    {"1 0.01abc", "abc"}, {"1 0.01 0.02", "0.02"}, {"1 2,5e-3", ",5e-3"}, {"1 0x1p3", "x1p3"}};
  for (const std::string keyword : {"ENERGY_DEPOSITION", "INV_VELOCITY"})
  {
    SCOPED_TRACE(keyword);
    for (const auto& [line, text] : refused)
    {
      std::ostringstream message;
      message << "Unexpected text \"" << text << "\" after the value of index 1 in " << keyword
              << ". Only whitespace or a comment may follow the value.";
      ExpectEntryRefused(keyword, line, message.str());
    }

    for (const std::string line :
         {"1 0.25", "1 0.25   ", "1\t0.25\t", "1 0.25 # comment", "1 0.25#comment", "1 0.25 #"})
    {
      const auto xs = ReadAndRemove(MakeTempThreeGroupXSFile(OneDimensionalSection(keyword, line)));
      const auto& data = keyword == "INV_VELOCITY" ? xs->inv_velocity_ : xs->energy_deposition_;
      EXPECT_EQ(data, (std::vector<double>{0.5, 0.25, 0.125})) << line;
    }
  }
}

TEST(MultiGroupXSTest, LoadEnergyDepositionFromOpenSn)
{
  // A file without the section has no energy deposition; one with it gives the values read, for a
  // material without fission and for a fissionable one.
  const auto none = LoadAndRemove(MakeTempThreeGroupXSFile(""));
  EXPECT_TRUE(none.GetEnergyDeposition().empty());
  EXPECT_EQ(none.GetByName("energy_deposition"), nullptr);

  const std::vector<std::string> text = {"0.1", "-2.5e-3", "0.12345678901234567"};
  const auto block = EnergyDepositionBlock({{0, text[0]}, {1, text[1]}, {2, text[2]}});
  const std::vector<double> expected = {std::stod(text[0]), std::stod(text[1]), std::stod(text[2])};
  for (const bool fissionable : {false, true})
  {
    SCOPED_TRACE(fissionable);
    const auto xs =
      LoadAndRemove(MakeTempThreeGroupXSFile(fissionable ? ThreeGroupFission() + block : block));
    ASSERT_EQ(xs.IsFissionable(), fissionable);
    EXPECT_EQ(xs.GetEnergyDeposition(), expected);
    const auto* by_name = xs.GetByName("energy_deposition");
    ASSERT_NE(by_name, nullptr);
    EXPECT_EQ(*by_name, expected);
    EXPECT_EQ(xs.GetSigmaAbsorption(), (std::vector<double>{0.5, 0.25, 0.125}));
  }
}

TEST(MultiGroupXSTest, CombineAndScaleEnergyDeposition)
{
  // Combine weights each input's energy deposition by its density, and Scale multiplies it.
  const auto a = std::make_shared<MultiGroupXS>(LoadAndRemove(MakeTempThreeGroupXSFile(
    EnergyDepositionBlock({{0, "0.1"}, {1, "-2.5e-3"}, {2, "0.12345678901234567"}}))));
  const auto b = std::make_shared<MultiGroupXS>(LoadAndRemove(MakeTempThreeGroupXSFile(
    ThreeGroupFission() + EnergyDepositionBlock({{0, "0.3"}, {1, "0.7"}, {2, "1.1"}}))));
  ASSERT_EQ(a->GetEnergyDeposition().size(), 3U);
  ASSERT_EQ(b->GetEnergyDeposition().size(), 3U);
  ASSERT_FALSE(a->IsFissionable());
  ASSERT_TRUE(b->IsFissionable());

  auto combined = MultiGroupXS::Combine({{a, 0.3}, {b, 0.7}});
  std::vector<double> expected(3);
  for (unsigned int g = 0; g < 3; ++g)
    expected[g] = 0.3 * a->GetEnergyDeposition()[g] + 0.7 * b->GetEnergyDeposition()[g];
  EXPECT_EQ(combined.GetEnergyDeposition(), expected);
  ASSERT_NE(combined.GetByName("energy_deposition"), nullptr);
  EXPECT_EQ(*combined.GetByName("energy_deposition"), expected);

  combined.Scale(2.0);
  std::vector<double> doubled(3);
  for (unsigned int g = 0; g < 3; ++g)
    doubled[g] = 2.0 * expected[g];
  EXPECT_EQ(combined.GetEnergyDeposition(), doubled);
  combined.Scale(1.0);
  EXPECT_EQ(combined.GetEnergyDeposition(), expected);

  auto scaled = *a;
  scaled.Scale(2.0);
  for (unsigned int g = 0; g < 3; ++g)
    EXPECT_EQ(scaled.GetEnergyDeposition()[g], 2.0 * a->GetEnergyDeposition()[g]);
}

// Values too small for a normal double read as the nearest subnormal value or zero on every
// platform. With libc++, reading them with operator>> failed, so these files could not be read on
// macOS. The file has them in the group structure, a one-dimensional section, the transfer matrix
// and the production matrix, which are read by the four routines that parse values.
TEST(XSFileTest, ReadsSubnormalValues)
{
  const double denorm_min = std::numeric_limits<double>::denorm_min();
  const auto fname = MakeTempThreeGroupXSFile("GROUP_STRUCTURE_BEGIN\n1.0\n0.5\n0.1\n1e-310\n"
                                              "GROUP_STRUCTURE_END\n"
                                              "ENERGY_DEPOSITION_BEGIN\n0 1e-310\n"
                                              "1 4.9406564584124654e-324\n2 1e-400\n"
                                              "ENERGY_DEPOSITION_END\n"
                                              "TRANSFER_MOMENTS_BEGIN\n"
                                              "M_GFROM_GTO_VAL 0 0 0 0.25\n"
                                              "M_GFROM_GTO_VAL 0 0 1 2.2e-308\n"
                                              "M_GFROM_GTO_VAL 1 1 2 1e-320\n"
                                              "TRANSFER_MOMENTS_END\n"
                                              "PRODUCTION_MATRIX_BEGIN\n"
                                              "GPRIME_G_VAL 0 0 1.0\n"
                                              "GPRIME_G_VAL 1 0 3e-315\n"
                                              "PRODUCTION_MATRIX_END\n");
  const auto xs = ReadAndRemove(fname);

  ASSERT_EQ(xs->e_bounds_.size(), 4U);
  EXPECT_EQ(xs->e_bounds_[3], 1e-310);

  ASSERT_EQ(xs->energy_deposition_.size(), 3U);
  EXPECT_EQ(xs->energy_deposition_[0], 1e-310);
  EXPECT_EQ(xs->energy_deposition_[1], denorm_min);
  EXPECT_EQ(xs->energy_deposition_[2], 0.0);

  ASSERT_EQ(xs->transfer_matrices_.size(), 2U);
  EXPECT_EQ(xs->transfer_matrices_[0].GetValueIJ(0, 0), 0.25);
  EXPECT_EQ(xs->transfer_matrices_[0].GetValueIJ(1, 0), 2.2e-308);
  EXPECT_EQ(xs->transfer_matrices_[1].GetValueIJ(2, 1), 1e-320);

  ASSERT_EQ(xs->production_matrix_.size(), 3U);
  EXPECT_EQ(xs->production_matrix_[0][0], 1.0);
  EXPECT_EQ(xs->production_matrix_[1][0], 3e-315);
}

TEST(XSFileTest, SimpleOneGroupRejectsInvalidInputs)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  for (const double value : {nan, inf, -inf, -0.4})
  {
    EXPECT_THROW(MultiGroupXS::CreateSimpleOneGroup(value, 0.0), std::invalid_argument);
    EXPECT_THROW(MultiGroupXS::CreateSimpleOneGroup(1.0, value), std::invalid_argument);
  }
  for (const double value : {nan, inf, -inf})
    EXPECT_THROW(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.0, value), std::invalid_argument);
  EXPECT_NO_THROW(MultiGroupXS::CreateSimpleOneGroup(0.0, 0.0));
  EXPECT_NO_THROW(MultiGroupXS::CreateSimpleOneGroup(1.0, 1.0, 2.0));
  const auto multiplying = MultiGroupXS::CreateSimpleOneGroup(0.7, 1.15);
  EXPECT_DOUBLE_EQ(multiplying.GetSigmaAbsorption().at(0), 0.7 * (1.0 - 1.15));
}

TEST(XSFileTest, RejectsMissingDelayedSpectrum)
{
  const std::string delayed =
    "NUM_PRECURSORS 1\n"
    "SIGMA_F_BEGIN\n0 0.125\n1 0.25\nSIGMA_F_END\n"
    "NU_PROMPT_BEGIN\n0 2.375\n1 2.5\nNU_PROMPT_END\n"
    "NU_DELAYED_BEGIN\n0 0.015625\n1 0.015625\nNU_DELAYED_END\n"
    "CHI_PROMPT_BEGIN\n0 0.875\n1 0.125\nCHI_PROMPT_END\n"
    "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.5\nPRECURSOR_DECAY_CONSTANTS_END\n"
    "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 1\nPRECURSOR_FRACTIONAL_YIELDS_END\n";
  EXPECT_THROW(LoadAndRemove(MakeTempXSFile({}, delayed)), std::logic_error);
}

TEST(XSFileTest, ExportPreservesVoidAndResponseData)
{
  const auto path = MakeTempPath("opensn_export", ".cxs").string();
  auto empty = MultiGroupXS::CreateSimpleOneGroup(1.0, 0.25);
  empty.Scale(0.0);
  empty.ExportToOpenSnXSFile(path);
  const auto vacuum = LoadAndRemove(path);
  EXPECT_EQ(vacuum.GetSigmaTotal(), std::vector<double>{0.0});
  EXPECT_EQ(vacuum.GetSigmaAbsorption(), std::vector<double>{0.0});

  const auto multiplying = MultiGroupXS::CreateSimpleOneGroup(1.0, 1.125);
  multiplying.ExportToOpenSnXSFile(path);
  EXPECT_EQ(LoadAndRemove(path).GetSigmaAbsorption(), multiplying.GetSigmaAbsorption());

  const auto xs = LoadAndRemove(
    MakeTempXSFile({2.0e7, 0.12345678901234567, 0.0},
                   "INV_VELOCITY_BEGIN\n0 3.141592653589793e-9\n1 4.3e-6\nINV_VELOCITY_END\n"
                   "ENERGY_DEPOSITION_BEGIN\n0 0\n1 -0.125\nENERGY_DEPOSITION_END\n"));
  xs.ExportToOpenSnXSFile(path);
  const auto copy = LoadAndRemove(path);
  ASSERT_TRUE(copy.HasEnergyGroupBounds());
  for (unsigned int g = 0; g < xs.GetNumGroups(); ++g)
    EXPECT_EQ(copy.GetEnergyGroupBounds(g), xs.GetEnergyGroupBounds(g));
  EXPECT_EQ(copy.GetInverseVelocity(), xs.GetInverseVelocity());
  EXPECT_EQ(copy.GetEnergyDeposition(), xs.GetEnergyDeposition());
}

TEST(XSFileTest, ExportPreservesFissionSpectra)
{
  const auto path = MakeTempPath("opensn_fission", ".cxs").string();
  const auto prompt = LoadAndRemove(MakeTempThreeGroupXSFile(ThreeGroupFission()));
  prompt.ExportToOpenSnXSFile(path);
  const auto copy = LoadAndRemove(path);
  EXPECT_EQ(copy.GetChi(), prompt.GetChi());
  EXPECT_EQ(copy.GetProductionMatrix(), prompt.GetProductionMatrix());

  const auto make_delayed = [](const std::string& spectrum, const std::string& fission)
  {
    return LoadAndRemove(MakeTempXSFile(
      {},
      "NUM_PRECURSORS 1\n"
      "SIGMA_F_BEGIN\n" +
        fission +
        "SIGMA_F_END\n"
        "NU_PROMPT_BEGIN\n0 2.375\n1 2.5\nNU_PROMPT_END\n"
        "NU_DELAYED_BEGIN\n0 0.015625\n1 0.015625\nNU_DELAYED_END\n"
        "CHI_PROMPT_BEGIN\n" +
        spectrum +
        "CHI_PROMPT_END\n"
        "CHI_DELAYED_BEGIN\nG_PRECURSOR_VAL 0 0 0.25\nG_PRECURSOR_VAL 1 0 0.75\nCHI_DELAYED_END\n"
        "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.5\nPRECURSOR_DECAY_CONSTANTS_END\n"
        "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 1\nPRECURSOR_FRACTIONAL_YIELDS_END\n"));
  };
  auto xs = make_delayed("0 0.875\n1 0.125\n", "0 0.125\n1 0.25\n");
  xs.SetAdjointMode(true);
  xs.ExportToOpenSnXSFile(path, 0.5);
  const auto scaled = LoadAndRemove(path);
  ASSERT_EQ(scaled.GetPrecursors().size(), 1);
  EXPECT_EQ(scaled.GetPrecursors()[0].emission_spectrum, (std::vector<double>{0.25, 0.75}));
  EXPECT_EQ(scaled.GetPrecursors()[0].decay_constant, 0.5);
  for (unsigned int g = 0; g < 2; ++g)
  {
    EXPECT_EQ(scaled.GetNuPromptSigmaF()[g], 0.5 * xs.GetNuPromptSigmaF()[g]);
    EXPECT_EQ(scaled.GetNuDelayedSigmaF()[g], 0.5 * xs.GetNuDelayedSigmaF()[g]);
    for (unsigned int gp = 0; gp < 2; ++gp)
      EXPECT_EQ(scaled.GetProductionMatrix()[g][gp], 0.5 * xs.GetProductionMatrix(false)[g][gp]);
  }
  xs.ExportToOpenSnXSFile(path, 0.0);
  EXPECT_FALSE(LoadAndRemove(path).IsFissionable());

  auto a = std::make_shared<MultiGroupXS>(std::move(xs));
  auto b = std::make_shared<MultiGroupXS>(make_delayed("0 0.125\n1 0.875\n", "0 0.25\n1 0.125\n"));
  const auto mixture = MultiGroupXS::Combine({{a, 0.5}, {b, 0.5}});
  EXPECT_THROW(mixture.ExportToOpenSnXSFile(path), std::logic_error);
  EXPECT_FALSE(std::filesystem::exists(path));
}

/// A fission spectrum is divided by its sum. A spectrum whose sum overflows, though each entry is
/// finite, is first divided by its largest entry, so CHI, CHI_PROMPT and each spectrum of
/// CHI_DELAYED of (1e308, 1e308) are (0.5, 0.5), not zero. Any other spectrum keeps the arithmetic
/// of the division by its sum: (0.3, 0.6) is (0.3 / 0.9, 0.6 / 0.9) with 0.9 the sum 0.3 + 0.6,
/// bitwise.
TEST(XSFileTest, NormalizesFissionSpectraWhoseSumOverflows)
{
  const auto steady = [](const std::string& chi)
  {
    return LoadAndRemove(MakeTempXSFile({},
                                        "SIGMA_F_BEGIN\n0 0.125\n1 0.25\nSIGMA_F_END\n"
                                        "NU_BEGIN\n0 2.5\n1 2.5\nNU_END\nCHI_BEGIN\n" +
                                          chi + "CHI_END\n"));
  };
  EXPECT_EQ(steady("0 1.0e+308\n1 1.0e+308\n").GetChi(), (std::vector<double>{0.5, 0.5}));
  EXPECT_EQ(steady("0 1.0e+308\n1 0.0\n").GetChi(), (std::vector<double>{1.0, 0.0}));
  const double sum = 0.0 + 0.3 + 0.6;
  EXPECT_EQ(steady("0 0.3\n1 0.6\n").GetChi(), (std::vector<double>{0.3 / sum, 0.6 / sum}));

  const auto delayed = LoadAndRemove(
    MakeTempXSFile({},
                   "NUM_PRECURSORS 1\n"
                   "SIGMA_F_BEGIN\n0 0.125\n1 0.25\nSIGMA_F_END\n"
                   "NU_PROMPT_BEGIN\n0 2.375\n1 2.5\nNU_PROMPT_END\n"
                   "NU_DELAYED_BEGIN\n0 0.015625\n1 0.015625\nNU_DELAYED_END\n"
                   "CHI_PROMPT_BEGIN\n0 1.0e+308\n1 1.0e+308\nCHI_PROMPT_END\n"
                   "CHI_DELAYED_BEGIN\nG_PRECURSOR_VAL 0 0 1.0e+308\nG_PRECURSOR_VAL 1 0 1.0e+308\n"
                   "CHI_DELAYED_END\n"
                   "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.5\nPRECURSOR_DECAY_CONSTANTS_END\n"
                   "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 1\nPRECURSOR_FRACTIONAL_YIELDS_END\n"));
  ASSERT_EQ(delayed.GetPrecursors().size(), 1);
  EXPECT_EQ(delayed.GetPrecursors()[0].emission_spectrum, (std::vector<double>{0.5, 0.5}));
  // Both groups are born with half of the prompt neutrons of each fissioning group.
  const auto& production = delayed.GetProductionMatrix(false);
  for (unsigned int gp = 0; gp < 2; ++gp)
  {
    EXPECT_GT(production[0][gp], 0.0) << "from group " << gp;
    EXPECT_EQ(production[0][gp], production[1][gp]) << "from group " << gp;
  }
}

TEST(XSFileTest, RejectsConflictingVelocitySections)
{
  const std::string velocity = "VELOCITY_BEGIN\n0 1.0\n1 2.0\n2 4.0\nVELOCITY_END\n";
  const std::string inv_velocity = "INV_VELOCITY_BEGIN\n0 1.0\n1 1.0\n2 1.0\nINV_VELOCITY_END\n";
  EXPECT_THROW(ReadAndRemove(MakeTempThreeGroupXSFile(velocity + inv_velocity)), std::logic_error);
  EXPECT_THROW(ReadAndRemove(MakeTempThreeGroupXSFile(inv_velocity + velocity)), std::logic_error);
  EXPECT_THROW(ReadAndRemove(MakeTempThreeGroupXSFile(velocity + velocity)), std::logic_error);
  const auto xs = ReadAndRemove(MakeTempThreeGroupXSFile(velocity));
  EXPECT_EQ(xs->inv_velocity_, (std::vector<double>{1.0, 0.5, 0.25}));
}

TEST(XSFileTest, RejectedScalingPreservesCrossSections)
{
  auto xs = MultiGroupXS::CreateSimpleOneGroup(2.2, 0.3);
  xs.Scale(0.7);
  const auto sigma_before = xs.GetSigmaTotal();
  const auto infinity = std::numeric_limits<double>::infinity();
  const auto nan = std::numeric_limits<double>::quiet_NaN();
  for (const auto factor : {nan, infinity, -0.5})
  {
    EXPECT_THROW(xs.Scale(factor), std::invalid_argument);
    EXPECT_EQ(xs.GetSigmaTotal(), sigma_before);
    EXPECT_DOUBLE_EQ(xs.GetScaleFactor(), 0.7);
  }
  xs.Scale(0.0);
  EXPECT_DOUBLE_EQ(xs.GetSigmaTotal().at(0), 0.0);
  xs.Scale(0.17);
  EXPECT_DOUBLE_EQ(xs.GetSigmaTotal().at(0), 0.17 * 2.2);
}

TEST(MultiGroupXSTest, CombinePreservesMissingFissionSpectrum)
{
  const std::string fission = "SIGMA_F_BEGIN\n0 0.25\n1 0.5\nSIGMA_F_END\n";
  const auto make_xs = [&](const std::string& production)
  {
    return std::make_shared<MultiGroupXS>(LoadAndRemove(MakeTempXSFile({}, fission + production)));
  };
  const auto spectrum = make_xs("NU_BEGIN\n0 2\n1 2\nNU_END\n"
                                "CHI_BEGIN\n0 0.75\n1 0.25\nCHI_END\n");
  // The two incident groups emit different spectra, so there is no single chi.
  const auto matrix = make_xs("PRODUCTION_MATRIX_BEGIN\n"
                              "GPRIME_G_VAL 0 0 0.375\nGPRIME_G_VAL 0 1 0.25\n"
                              "GPRIME_G_VAL 1 0 0.125\nGPRIME_G_VAL 1 1 0.75\n"
                              "PRODUCTION_MATRIX_END\n");
  ASSERT_TRUE(matrix->GetChi().empty());
  EXPECT_TRUE(MultiGroupXS::Combine({{matrix, 1.0}}).GetChi().empty());
  EXPECT_EQ(MultiGroupXS::Combine({{spectrum, 1.0}, {matrix, 0.0}}).GetChi(), spectrum->GetChi());

  const std::vector<std::vector<double>> expected = {{0.375, 0.375}, {0.125, 0.625}};
  for (const auto& combined : {MultiGroupXS::Combine({{spectrum, 0.25}, {matrix, 0.75}}),
                               MultiGroupXS::Combine({{matrix, 0.75}, {spectrum, 0.25}})})
  {
    EXPECT_TRUE(combined.GetChi().empty());
    EXPECT_EQ(combined.GetByName("chi"), nullptr);
    EXPECT_EQ(combined.GetProductionMatrix(false), expected);
  }
}

TEST(XSFileTest, CombineWithNegligibleFissileDensity)
{
  const auto other = std::make_shared<MultiGroupXS>(LoadAndRemove(MakeTempThreeGroupXSFile("")));
  const auto fissile =
    std::make_shared<MultiGroupXS>(LoadAndRemove(MakeTempThreeGroupXSFile(ThreeGroupFission())));
  ASSERT_TRUE(fissile->IsFissionable());
  for (const double density : {0.0, 1.0e-15})
  {
    const auto combined = MultiGroupXS::Combine({{other, 1.0}, {fissile, density}});
    EXPECT_FALSE(combined.IsFissionable());
    EXPECT_TRUE(combined.GetSigmaFission().empty());
    EXPECT_TRUE(combined.GetProductionMatrix(false).empty());
    EXPECT_DOUBLE_EQ(combined.GetSigmaTotal()[0], 1.0 + density);
  }
  const auto active = MultiGroupXS::Combine({{other, 1.0}, {fissile, 0.25}});
  ASSERT_TRUE(active.IsFissionable());
  EXPECT_DOUBLE_EQ(active.GetSigmaFission()[0], 0.25 * fissile->GetSigmaFission()[0]);
}

TEST(XSFileTest, CombineRejectsNullComponentsAndNonFiniteWeights)
{
  const auto xs = std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.0));
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  EXPECT_THROW(MultiGroupXS::Combine({{nullptr, 1.0}}), std::invalid_argument);
  for (const double weight : {nan, inf, -inf})
    EXPECT_THROW(MultiGroupXS::Combine({{xs, 1.0}, {xs, weight}}), std::invalid_argument);
  EXPECT_DOUBLE_EQ(MultiGroupXS::Combine({{xs, 2.0}}).GetSigmaTotal()[0], 2.0);
}

TEST(XSFileTest, CombineChecksInverseVelocityRegardlessOfOrder)
{
  const auto untimed = std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.0));
  const auto timed =
    std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(2.0, 0.0, 3.0));
  EXPECT_THROW(MultiGroupXS::Combine({{untimed, 0.5}, {timed, 0.5}}), std::logic_error);
  EXPECT_THROW(MultiGroupXS::Combine({{timed, 0.5}, {untimed, 0.5}}), std::logic_error);
  EXPECT_TRUE(MultiGroupXS::Combine({{untimed, 1.0}}).GetInverseVelocity().empty());
  EXPECT_EQ(MultiGroupXS::Combine({{timed, 0.25}, {timed, 0.75}}).GetInverseVelocity(),
            timed->GetInverseVelocity());
}
