// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <ios>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

constexpr std::size_t NUM_GROUPS = 5;
constexpr std::size_t NUM_MATERIALS = 2;

/// One group-to-group transfer. An empty moment list writes a zero placeholder for that material.
struct Transfer
{
  int from;
  int to;
  std::vector<std::vector<double>> moments;
};

/**
 * Writes a photon (2 groups) and electron (3 groups) library for two materials in the FMAC-M
 * layout of Radiant's write_fmac_m, with Legendre order 1. Photon groups span
 * [1, 0.1, 0.01] MeV and electron groups span [2, 1, 0.5, 0.1] MeV. The options create the
 * defects that the reader must reject.
 */
struct RadiantLibrary
{
  bool group_stopping_power = true;
  bool momentum_transfer = false;
  bool photon_stopping_power = false;
  bool unsupported_record = false;
  bool duplicate_transfer = false;
  bool corrupt_real = false;
  bool truncate = false;
  /// Real field width; 12 is standard FMAC-M and 25 is the OpenSn CSDA full-precision format.
  int real_width = 12;
  /// Added to every total cross section, to test values that need more than six digits.
  double total_offset = 0.0;
  std::string identification = "FMAC-M                       5";

  std::vector<Transfer> transfers = {{0, 0, {{0.3, 0.1}, {}}},
                                     {0, 2, {{0.2}, {0.4, -0.05}}},
                                     {2, 3, {{0.5, 0.2}, {0.6, 0.25}}},
                                     {3, 1, {{0.05}, {}}}};

  std::string Write() const
  {
    std::vector<std::string> lines;
    const auto ints = [&lines](const std::vector<long long>& values)
    {
      std::ostringstream line;
      for (std::size_t i = 0; i < values.size(); ++i)
      {
        line << std::setw(12) << values[i];
        if ((i + 1) % 6 == 0 or i + 1 == values.size())
        {
          lines.push_back(line.str());
          line.str("");
        }
      }
    };
    const auto reals = [&lines, this](const std::vector<double>& values)
    {
      std::ostringstream line;
      line << std::uppercase << std::scientific << std::setprecision(real_width == 12 ? 5 : 16);
      for (std::size_t i = 0; i < values.size(); ++i)
      {
        line << std::setw(real_width) << values[i];
        if ((i + 1) % 6 == 0 or i + 1 == values.size())
        {
          lines.push_back(line.str());
          line.str("");
        }
      }
    };
    // Group-wise data with materials varying fastest.
    const auto per_group = [](const auto& value)
    {
      std::vector<double> values;
      for (std::size_t g = 0; g < NUM_GROUPS; ++g)
        for (std::size_t n = 0; n < NUM_MATERIALS; ++n)
          values.push_back(value(static_cast<double>(g), static_cast<double>(n)));
      return values;
    };
    const auto is_photon = [](const double g) { return g < 2.0; };

    lines.push_back(identification);
    lines.emplace_back("");
    lines.emplace_back("");
    ints({1, 0, 0, 0, 0, 0, 0, 0, 0, 0});
    lines.emplace_back("NGCAP");

    std::vector<long long> params(40, 0);
    params[0] = NUM_GROUPS;
    params[1] = 2;
    params[14] = NUM_MATERIALS;
    params[16] = group_stopping_power ? 39 : 38;
    params[19] = 2;
    params[39] = real_width == 12 ? 0 : real_width;
    ints(params);

    const long long per_group_length = NUM_GROUPS * NUM_MATERIALS;
    std::vector<long long> lengths(params[16], 0);
    lengths[0] = 12;
    lengths[1] = 2;
    lengths[2] = 2;
    lengths[4] = NUM_GROUPS + 2;
    lengths[14] = per_group_length;
    if (unsupported_record)
      lengths[15] = per_group_length;
    lengths[34] = (NUM_GROUPS + 2) * NUM_MATERIALS;
    lengths[35] = per_group_length;
    lengths[36] = per_group_length;
    lengths[37] = per_group_length;
    if (group_stopping_power)
      lengths[38] = per_group_length;
    ints(lengths);

    lines.emplace_back("Coupled multigroup cross-sections produced with Radiant.jl");
    ints({2, 3});
    lines.emplace_back("GAMA  BETA  ");
    reals({1.0, 0.1, 2.0, 1.0, 0.5, 0.1, 0.01});
    reals(per_group([this](double g, double n) { return 1.0 + g + 10.0 * n + total_offset; }));
    if (corrupt_real)
      lines.back().replace(0, 12, " 1.00000X+00");
    if (unsupported_record)
      reals(per_group([](double, double) { return 0.5; }));

    // Boundary stopping powers, then the cutoff values in reverse particle order.
    auto boundary_sp =
      per_group([&](double g, double n) { return is_photon(g) ? 0.0 : 3.0 + g + 10.0 * n; });
    for (std::size_t n = 0; n < NUM_MATERIALS; ++n)
      boundary_sp.push_back(9.0 + 10.0 * static_cast<double>(n));
    for (std::size_t n = 0; n < NUM_MATERIALS; ++n)
      boundary_sp.push_back(0.0);
    reals(boundary_sp);
    reals(per_group([&](double g, double n)
                    { return momentum_transfer and g == 3.0 and n == 0.0 ? 1.0e-3 : 0.0; }));
    reals(per_group([](double g, double n) { return 0.5 * g + 10.0 * n; }));
    reals(per_group([&](double g, double n) { return is_photon(g) ? -0.25 - n : 0.125 * g + n; }));
    if (group_stopping_power)
      reals(per_group(
        [&](double g, double n)
        {
          if (is_photon(g))
            return photon_stopping_power and g == 0.0 and n == 0.0 ? 0.7 : 0.0;
          return 2.5 + g + 10.0 * n;
        }));

    auto records = transfers;
    if (duplicate_transfer)
      records.push_back(transfers.front());
    for (const auto& transfer : records)
    {
      std::vector<long long> header = {transfer.from + 1, transfer.to + 1};
      std::vector<double> moments;
      long long total = 0;
      for (const auto& material_moments : transfer.moments)
      {
        const auto count = static_cast<long long>(material_moments.size());
        header.push_back(count == 0 ? 0 : -count);
        total += count == 0 ? 1 : count;
        if (count == 0)
          moments.push_back(0.0);
        else
          moments.insert(moments.end(), material_moments.begin(), material_moments.end());
      }
      header.push_back(total);
      ints(header);
      reals(moments);
    }
    if (truncate)
      lines.pop_back();

    const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = std::filesystem::temp_directory_path() /
                      ("opensn_radiant_test_r" + std::to_string(mpi_comm.rank()) + "_" +
                       std::to_string(now) + ".fmac");
    std::ofstream out(path);
    for (const auto& line : lines)
      out << line << "\n";
    return path.string();
  }
};

/// Loads a library written from the given description and removes the file.
MultiGroupXS
Load(const RadiantLibrary& library, const int material_id = 0)
{
  const auto path = library.Write();
  struct Remove
  {
    std::string path;
    ~Remove() { std::filesystem::remove(path); }
  } remove{path};
  return MultiGroupXS::LoadFromRadiant(path, material_id);
}

} // namespace

TEST(RadiantImport, ReadsSpeciesBoundsAndData)
{
  const RadiantLibrary library;
  const auto xs = Load(library);

  ASSERT_EQ(xs.GetNumGroups(), NUM_GROUPS);
  EXPECT_EQ(xs.GetScatteringOrder(), 1U);
  EXPECT_FALSE(xs.IsFissionable());

  // Each species keeps its own maximum energy and cutoff.
  const std::vector<std::pair<double, double>> bounds = {
    {1.0, 0.1}, {0.1, 0.01}, {2.0, 1.0}, {1.0, 0.5}, {0.5, 0.1}};
  const std::vector<ParticleType> types = {ParticleType::PHOTON,
                                           ParticleType::PHOTON,
                                           ParticleType::ELECTRON,
                                           ParticleType::ELECTRON,
                                           ParticleType::ELECTRON};
  ASSERT_TRUE(xs.HasEnergyGroupBounds());
  for (unsigned int g = 0; g < NUM_GROUPS; ++g)
  {
    EXPECT_EQ(xs.GetEnergyGroupBounds(g), bounds[g]) << "group " << g;
    EXPECT_EQ(xs.GetParticleTypes()[g], types[g]) << "group " << g;
  }

  const std::vector<double> sigma_t = {1.0, 2.0, 3.0, 4.0, 5.0};
  const std::vector<double> stopping_power = {0.0, 0.0, 4.5, 5.5, 6.5};
  const std::vector<double> energy_deposition = {0.0, 0.5, 1.0, 1.5, 2.0};
  const std::vector<double> charge_deposition = {-0.25, -0.25, 0.25, 0.375, 0.5};
  // Absorption is the total minus the zeroth moment leaving each group for a group of the same
  // species: the photon-to-electron transfer 0 -> 2 and the electron-to-photon transfer 3 -> 1
  // are not absorption.
  const std::vector<double> sigma_a = {0.7, 2.0, 2.5, 4.0, 5.0};
  ASSERT_EQ(xs.GetStoppingPower().size(), NUM_GROUPS);
  ASSERT_TRUE(xs.HasCustomXS("charge_deposition"));
  for (unsigned int g = 0; g < NUM_GROUPS; ++g)
  {
    EXPECT_DOUBLE_EQ(xs.GetSigmaTotal()[g], sigma_t[g]) << "group " << g;
    EXPECT_DOUBLE_EQ(xs.GetStoppingPower()[g], stopping_power[g]) << "group " << g;
    EXPECT_DOUBLE_EQ(xs.GetEnergyDeposition()[g], energy_deposition[g]) << "group " << g;
    EXPECT_DOUBLE_EQ(xs.GetCustomXS("charge_deposition")[g], charge_deposition[g]) << "group " << g;
    EXPECT_NEAR(xs.GetSigmaAbsorption()[g], sigma_a[g], 1.0e-14) << "group " << g;
  }
  const std::vector<std::pair<unsigned int, unsigned int>> charged = {{2, 5}};
  EXPECT_EQ(xs.GetStoppingPowerGroupRanges(), charged);

  // Transfer matrices are indexed (destination, source).
  const auto& transfer = xs.GetTransferMatrices();
  ASSERT_EQ(transfer.size(), 2U);
  EXPECT_DOUBLE_EQ(transfer[0].GetValueIJ(0, 0), 0.3);
  EXPECT_DOUBLE_EQ(transfer[1].GetValueIJ(0, 0), 0.1);
  EXPECT_DOUBLE_EQ(transfer[0].GetValueIJ(2, 0), 0.2);
  EXPECT_DOUBLE_EQ(transfer[1].GetValueIJ(2, 0), 0.0);
  EXPECT_DOUBLE_EQ(transfer[0].GetValueIJ(3, 2), 0.5);
  EXPECT_DOUBLE_EQ(transfer[1].GetValueIJ(3, 2), 0.2);
  EXPECT_DOUBLE_EQ(transfer[0].GetValueIJ(1, 3), 0.05);
  EXPECT_DOUBLE_EQ(transfer[0].GetValueIJ(2, 3), 0.0);
}

TEST(RadiantImport, SelectsMaterial)
{
  const RadiantLibrary library;
  const auto xs = Load(library, 1);

  const std::vector<double> sigma_t = {11.0, 12.0, 13.0, 14.0, 15.0};
  const std::vector<double> stopping_power = {0.0, 0.0, 14.5, 15.5, 16.5};
  const std::vector<double> sigma_a = {11.0, 12.0, 12.4, 14.0, 15.0};
  for (unsigned int g = 0; g < NUM_GROUPS; ++g)
  {
    EXPECT_DOUBLE_EQ(xs.GetSigmaTotal()[g], sigma_t[g]) << "group " << g;
    EXPECT_DOUBLE_EQ(xs.GetStoppingPower()[g], stopping_power[g]) << "group " << g;
    EXPECT_NEAR(xs.GetSigmaAbsorption()[g], sigma_a[g], 1.0e-14) << "group " << g;
  }

  const auto& transfer = xs.GetTransferMatrices();
  EXPECT_DOUBLE_EQ(transfer[0].GetValueIJ(0, 0), 0.0);
  EXPECT_DOUBLE_EQ(transfer[0].GetValueIJ(2, 0), 0.4);
  EXPECT_DOUBLE_EQ(transfer[1].GetValueIJ(2, 0), -0.05);
  EXPECT_DOUBLE_EQ(transfer[0].GetValueIJ(3, 2), 0.6);
  EXPECT_DOUBLE_EQ(transfer[1].GetValueIJ(3, 2), 0.25);
  EXPECT_DOUBLE_EQ(transfer[0].GetValueIJ(1, 3), 0.0);
}

TEST(RadiantImport, RejectsMaterialOutOfRange)
{
  const RadiantLibrary library;
  EXPECT_THROW(Load(library, -1), std::invalid_argument);
  EXPECT_THROW(Load(library, 2), std::invalid_argument);
}

TEST(RadiantImport, RejectsLibrariesWithoutOpenSnCSDAData)
{
  RadiantLibrary no_group_stopping_power;
  no_group_stopping_power.group_stopping_power = false;
  EXPECT_THROW(Load(no_group_stopping_power), std::runtime_error);

  RadiantLibrary momentum_transfer;
  momentum_transfer.momentum_transfer = true;
  EXPECT_THROW(Load(momentum_transfer), std::runtime_error);

  RadiantLibrary photon_stopping_power;
  photon_stopping_power.photon_stopping_power = true;
  EXPECT_THROW(Load(photon_stopping_power), std::runtime_error);
}

TEST(RadiantImport, RejectsMalformedFiles)
{
  EXPECT_THROW(MultiGroupXS::LoadFromRadiant("opensn_radiant_test_missing.fmac"),
               std::runtime_error);

  RadiantLibrary not_fmac;
  not_fmac.identification = "MATXS";
  EXPECT_THROW(Load(not_fmac), std::runtime_error);

  RadiantLibrary corrupt_real;
  corrupt_real.corrupt_real = true;
  EXPECT_THROW(Load(corrupt_real), std::runtime_error);

  RadiantLibrary truncated;
  truncated.truncate = true;
  EXPECT_THROW(Load(truncated), std::runtime_error);

  RadiantLibrary unsupported_record;
  unsupported_record.unsupported_record = true;
  EXPECT_THROW(Load(unsupported_record), std::runtime_error);

  RadiantLibrary duplicate_transfer;
  duplicate_transfer.duplicate_transfer = true;
  EXPECT_THROW(Load(duplicate_transfer), std::runtime_error);

  RadiantLibrary bad_group;
  bad_group.transfers.push_back({5, 0, {{1.0}, {1.0}}});
  EXPECT_THROW(Load(bad_group), std::runtime_error);
}

TEST(RadiantImport, ReadsFullPrecisionReals)
{
  RadiantLibrary library;
  library.real_width = 25;
  library.total_offset = 1.0 / 3.0;
  const auto xs = Load(library);

  // The 25-character fields carry 17 significant digits, which reproduce doubles exactly.
  for (unsigned int g = 0; g < NUM_GROUPS; ++g)
    EXPECT_EQ(xs.GetSigmaTotal()[g], 1.0 + static_cast<double>(g) + 1.0 / 3.0) << "group " << g;
  EXPECT_EQ(xs.GetStoppingPower()[2], 4.5);
  EXPECT_EQ(xs.GetTransferMatrices()[1].GetValueIJ(0, 0), 0.1);

  // The same values in standard fields keep only six significant digits.
  library.real_width = 12;
  const auto rounded = Load(library);
  EXPECT_NE(rounded.GetSigmaTotal()[0], 1.0 + 1.0 / 3.0);
  EXPECT_NEAR(rounded.GetSigmaTotal()[0], 1.0 + 1.0 / 3.0, 5.0e-6);
}

TEST(RadiantImport, RejectsUnsupportedRealWidth)
{
  RadiantLibrary library;
  library.real_width = 20;
  EXPECT_THROW(Load(library), std::runtime_error);
}
