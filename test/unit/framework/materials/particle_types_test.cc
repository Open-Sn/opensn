// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/materials/multi_group_xs/xsfile.h"
#include "framework/utils/hdf_utils.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

constexpr auto N = ParticleType::NEUTRON;
constexpr auto P = ParticleType::PHOTON;
constexpr auto E = ParticleType::ELECTRON;
constexpr auto U = ParticleType::UNKNOWN;

/// A fresh path of this rank in the temporary directory.
std::filesystem::path
FreshPath(const std::string& stem, const std::string& extension)
{
  static int counter = 0;
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  return std::filesystem::temp_directory_path() /
         (stem + "_r" + std::to_string(mpi_comm.rank()) + "_" + std::to_string(now) + "_" +
          std::to_string(counter++) + extension);
}

/// Loads the text with LoadFromOpenSn from a file of this rank. Throws what the loader throws.
MultiGroupXS
LoadText(const std::string& text)
{
  const auto path = FreshPath("opensn_species_absorption", ".xs");
  {
    std::ofstream out(path);
    out << text;
  }
  try
  {
    auto xs = MultiGroupXS::LoadFromOpenSn(path.string());
    std::filesystem::remove(path);
    return xs;
  }
  catch (...)
  {
    std::filesystem::remove(path);
    throw;
  }
}

/// Reads a whole text file.
std::string
ReadText(const std::filesystem::path& path)
{
  std::ifstream in(path);
  std::stringstream text;
  text << in.rdbuf();
  return text.str();
}

/// Exports the cross sections and returns the text of the exported file.
std::string
ExportText(const MultiGroupXS& xs)
{
  const auto path = FreshPath("opensn_species_export", ".xs");
  xs.ExportToOpenSnXSFile(path.string());
  const auto text = ReadText(path);
  std::filesystem::remove(path);
  return text;
}

/// Exports the cross sections and loads the exported file. The text of the file is stored in
/// `exported`.
MultiGroupXS
ExportAndLoad(const MultiGroupXS& xs, std::string& exported)
{
  exported = ExportText(xs);
  return LoadText(exported);
}

/// Reads the text with XSFile from a file of this rank and returns the message of the logic error
/// it raises, or the empty string when it reads without error. The path is stored in `path_read`.
std::string
ReadError(const std::string& text, std::string* path_read = nullptr)
{
  const auto path = FreshPath("opensn_particle_types_read", ".xs").string();
  if (path_read)
    *path_read = path;
  std::ofstream(path) << text;
  std::string message;
  try
  {
    XSFile xsf(path);
    xsf.Read();
  }
  catch (const std::logic_error& err)
  {
    message = err.what();
    if (message.empty())
      message = "(empty message)";
  }
  std::filesystem::remove(path);
  return message;
}

/// A transfer of moment 0 as (from group, to group, value).
using Transfer = std::tuple<unsigned int, unsigned int, double>;

/// The text of a native file with one moment.
std::string
NativeText(const std::vector<double>& sigma_t,
           const std::vector<double>& sigma_a,
           const std::vector<Transfer>& transfers,
           const std::vector<std::string>& species,
           const std::string& extra = "")
{
  std::ostringstream text;
  text.precision(17);
  text << "NUM_GROUPS " << sigma_t.size() << "\nNUM_MOMENTS 1\n";
  if (not species.empty())
  {
    text << "PARTICLE_TYPES_BEGIN\n";
    for (size_t g = 0; g < species.size(); ++g)
      text << g << " " << species[g] << "\n";
    text << "PARTICLE_TYPES_END\n";
  }
  text << "SIGMA_T_BEGIN\n";
  for (size_t g = 0; g < sigma_t.size(); ++g)
    text << g << " " << sigma_t[g] << "\n";
  text << "SIGMA_T_END\n";
  if (not sigma_a.empty())
  {
    text << "SIGMA_A_BEGIN\n";
    for (size_t g = 0; g < sigma_a.size(); ++g)
      text << g << " " << sigma_a[g] << "\n";
    text << "SIGMA_A_END\n";
  }
  text << "TRANSFER_MOMENTS_BEGIN\n";
  for (const auto& [from, to, value] : transfers)
    text << "M_GFROM_GTO_VAL 0 " << from << " " << to << " " << value << "\n";
  text << "TRANSFER_MOMENTS_END\n" << extra;
  return text.str();
}

// H2: a neutron group fed by a unit source and a photon group fed by the neutron-to-photon
// transfer 0 -> 1 of 0.3. SIGMA_A (0.5, 0.08) is the same-species value.
const std::vector<double> kH2SigmaT = {1.0, 0.1};
const std::vector<double> kH2SigmaA = {0.5, 0.08};
const std::vector<Transfer> kH2Transfers = {{0, 0, 0.5}, {0, 1, 0.3}, {1, 1, 0.02}};
const std::vector<std::string> kNP = {"neutron", "photon"};

// K4: the fuel and reflector of a two-neutron-group, two-photon-group slab.
const std::vector<std::string> kNNPP = {"neutron", "neutron", "photon", "photon"};
const std::vector<double> kFuelSigmaT = {0.20, 0.80, 0.05, 0.10};
const std::vector<double> kFuelSigmaA = {0.015, 0.10, 0.035, 0.08};
const std::vector<Transfer> kFuelTransfers = {{0, 0, 0.17},
                                              {0, 1, 0.015},
                                              {1, 1, 0.70},
                                              {2, 2, 0.005},
                                              {2, 3, 0.01},
                                              {3, 3, 0.02},
                                              {0, 2, 0.002},
                                              {0, 3, 0.006},
                                              {1, 2, 0.02},
                                              {1, 3, 0.06}};
const std::string kFuelFission = "SIGMA_F_BEGIN\n0 0.004\n1 0.08\n2 0.0\n3 0.0\nSIGMA_F_END\n"
                                 "NU_BEGIN\n0 2.43\n1 2.43\n2 0.0\n3 0.0\nNU_END\n"
                                 "CHI_BEGIN\n0 1.0\n1 0.0\n2 0.0\n3 0.0\nCHI_END\n";
const std::vector<double> kReflectorSigmaT = {0.25, 1.20, 0.05, 0.10};
const std::vector<double> kReflectorSigmaA = {0.002, 0.02, 0.035, 0.08};
const std::vector<Transfer> kReflectorTransfers = {{0, 0, 0.22},
                                                   {0, 1, 0.028},
                                                   {1, 1, 1.18},
                                                   {2, 2, 0.005},
                                                   {2, 3, 0.01},
                                                   {3, 3, 0.02},
                                                   {1, 2, 0.004},
                                                   {1, 3, 0.012}};

bool
Contains(const std::string& text, const std::string& part)
{
  return text.find(part) != std::string::npos;
}

/// True when `text` holds `field` with no letter, digit or underscore just before or after it, so
/// that "sigma_f" is not found in "nu_sigma_f" nor "group 1" in "group 10".
bool
HasField(const std::string& text, const std::string& field)
{
  const auto word = [](const char c)
  { return std::isalnum(static_cast<unsigned char>(c)) != 0 or c == '_'; };
  for (auto pos = text.find(field); pos != std::string::npos; pos = text.find(field, pos + 1))
  {
    const auto end = pos + field.size();
    if ((pos == 0 or not word(text[pos - 1])) and (end == text.size() or not word(text[end])))
      return true;
  }
  return false;
}

/// Succeeds when the message names every diagnostic field (a file, a data set, a quantity, a
/// group, a species). The wording around them is not checked.
testing::AssertionResult
Names(const std::string& message, const std::vector<std::string>& fields)
{
  for (const auto& field : fields)
    if (not HasField(message, field))
      return testing::AssertionFailure()
             << "\"" << field << "\" is not named in \"" << message << "\"";
  return testing::AssertionSuccess();
}

/// Reads the text with XSFile and returns the message of the logic error it raises after checking
/// that the message names the file.
std::string
RefusalNamingTheFile(const std::string& text)
{
  std::string path;
  const auto message = ReadError(text, &path);
  EXPECT_TRUE(Contains(message, "\"" + path + "\"")) << message;
  return message;
}

std::string
Section(const std::string& name, const std::vector<std::string>& entries)
{
  std::string text = name + "_BEGIN\n";
  for (const auto& entry : entries)
    text += entry + "\n";
  return text + name + "_END\n";
}

/// Four groups with every entry of a 1D section given.
const std::string kFourGroupHeader = "NUM_GROUPS 4\n"
                                     "NUM_MOMENTS 1\n"
                                     "SIGMA_T_BEGIN\n"
                                     "0 1.0\n"
                                     "1 2.0\n"
                                     "2 0.5\n"
                                     "3 0.25\n"
                                     "SIGMA_T_END\n";

const std::string kFourGroupAbsorption = "SIGMA_A_BEGIN\n"
                                         "0 0.5\n"
                                         "1 1.0\n"
                                         "2 0.25\n"
                                         "3 0.125\n"
                                         "SIGMA_A_END\n";

/// A valid section for four groups, listed out of order with comments.
const std::string kFourGroupTypes = "PARTICLE_TYPES_BEGIN\n"
                                    "# group species\n"
                                    "3 positron\n"
                                    "0 neutron   # fast\n"
                                    "\n"
                                    "2 electron\n"
                                    "1 photon\n"
                                    "PARTICLE_TYPES_END\n";

const std::vector<ParticleType> kFourGroupExpected = {
  ParticleType::NEUTRON, ParticleType::PHOTON, ParticleType::ELECTRON, ParticleType::POSITRON};

/// Two neutron groups followed by two photon groups.
const std::string kNNPPTypes =
  Section("PARTICLE_TYPES", {"0 neutron", "1 neutron", "2 photon", "3 photon"});

/// Transfers of two moments with neutron-to-photon yields in moment 0, listed out of order, and a
/// neutron-to-photon transfer in moment 1 too.
const std::string kCrossingTransfers = "TRANSFER_MOMENTS_BEGIN\n"
                                       "M_GFROM_GTO_VAL 0 0 0 0.5\n"
                                       "M_GFROM_GTO_VAL 0 0 1 0.125\n"
                                       "M_GFROM_GTO_VAL 0 1 1 1.5\n"
                                       "M_GFROM_GTO_VAL 0 2 2 0.125\n"
                                       "M_GFROM_GTO_VAL 0 1 2 0.25\n"
                                       "M_GFROM_GTO_VAL 0 2 3 0.0625\n"
                                       "M_GFROM_GTO_VAL 0 0 3 0.0625\n"
                                       "M_GFROM_GTO_VAL 0 0 2 0.03125\n"
                                       "M_GFROM_GTO_VAL 0 1 3 0.125\n"
                                       "M_GFROM_GTO_VAL 0 3 3 0.125\n"
                                       "M_GFROM_GTO_VAL 1 0 0 0.25\n"
                                       "M_GFROM_GTO_VAL 1 1 2 0.0078125\n"
                                       "TRANSFER_MOMENTS_END\n";

/// Two moments; only moment 1 crosses species.
const std::string kMomentOneCrossing = "TRANSFER_MOMENTS_BEGIN\n"
                                       "M_GFROM_GTO_VAL 0 0 0 0.5\n"
                                       "M_GFROM_GTO_VAL 0 0 1 0.125\n"
                                       "M_GFROM_GTO_VAL 0 1 1 1.5\n"
                                       "M_GFROM_GTO_VAL 0 2 2 0.125\n"
                                       "M_GFROM_GTO_VAL 0 2 3 0.0625\n"
                                       "M_GFROM_GTO_VAL 0 3 3 0.125\n"
                                       "M_GFROM_GTO_VAL 1 0 0 0.25\n"
                                       "M_GFROM_GTO_VAL 1 1 3 0.0625\n"
                                       "M_GFROM_GTO_VAL 1 0 2 0.03125\n"
                                       "TRANSFER_MOMENTS_END\n";

/// Two groups, a neutron group and a photon group, with SIGMA_A given.
const std::string kTwoGroupBase = "NUM_GROUPS 2\n"
                                  "SIGMA_T_BEGIN\n"
                                  "0 1.0\n"
                                  "1 0.5\n"
                                  "SIGMA_T_END\n"
                                  "SIGMA_A_BEGIN\n"
                                  "0 0.5\n"
                                  "1 0.25\n"
                                  "SIGMA_A_END\n";

const std::string kNPTypes = Section("PARTICLE_TYPES", {"0 neutron", "1 photon"});

/// Concatenates the parts.
template <typename... Parts>
std::string
Cat(const Parts&... parts)
{
  std::string text;
  (text += ... += parts);
  return text;
}

/// The message of the exception of type T that `f` throws; fails the test when it throws none.
template <typename T, typename F>
std::string
MessageOf(const F& f)
{
  try
  {
    f();
  }
  catch (const T& err)
  {
    return err.what();
  }
  ADD_FAILURE() << "no exception of the expected type";
  return "";
}

/**
 * Absorption inferred from the moment-0 transfers of `xs` with the given species: sigma_t minus
 * the transfers out of each group into groups of the same species, summed in the order of the
 * destination group. The scale of each group, max(sigma_t, sum of the absolute moment-0 transfers
 * out of the group), is stored in `scale`.
 */
std::vector<double>
ReferenceAbsorption(const MultiGroupXS& xs,
                    const std::vector<ParticleType>& species,
                    std::vector<double>& scale)
{
  const auto num_groups = xs.GetNumGroups();
  const auto& S0 = xs.GetTransferMatrix(0, false);
  std::vector<double> removal(num_groups, 0.0);
  std::vector<double> magnitude(num_groups, 0.0);
  for (size_t to = 0; to < S0.GetNumRows(); ++to)
    for (size_t k = 0; k < S0.rowI_indices[to].size(); ++k)
    {
      const auto from = S0.rowI_indices[to][k];
      const auto value = S0.rowI_values[to][k];
      magnitude[from] += std::fabs(value);
      if (species.empty() or species[from] == species[to])
        removal[from] += value;
    }
  std::vector<double> sigma_a(num_groups);
  scale.assign(num_groups, 0.0);
  for (unsigned int g = 0; g < num_groups; ++g)
  {
    sigma_a[g] = xs.GetSigmaTotal()[g] - removal[g];
    scale[g] = std::max(xs.GetSigmaTotal()[g], magnitude[g]);
  }
  return sigma_a;
}

/// Path of a CEPXS library of the test assets.
std::string
CEPXSAsset(const std::string& name)
{
  return (std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "xs" / name).string();
}

bool
WriteStringAttribute(hid_t id, const std::string& name, const std::string& value)
{
  const hid_t type = H5Tcopy(H5T_C_S1);
  H5Tset_size(type, value.size());
  H5Tset_strpad(type, H5T_STR_NULLTERM);
  const hid_t space = H5Screate(H5S_SCALAR);
  const hid_t attribute = H5Acreate2(id, name.c_str(), type, space, H5P_DEFAULT, H5P_DEFAULT);
  const bool ok = attribute >= 0 and H5Awrite(attribute, type, value.c_str()) >= 0;
  if (attribute >= 0)
    H5Aclose(attribute);
  H5Sclose(space);
  H5Tclose(type);
  return ok;
}

/// One OpenMC cross-section set "h2" at 294 K, isotropic, with every scattering pair stored.
struct OpenMCSet
{
  std::vector<double> total;
  std::vector<Transfer> transfers;
  bool fissionable = false;
  std::vector<double> fission;
  std::vector<double> nu_fission;
  std::vector<double> chi;
};

/// Writes an OpenMC MGXS library of this rank holding the set "h2" and returns its path.
std::string
WriteOpenMCFile(const OpenMCSet& set)
{
  const auto path = FreshPath("opensn_species_openmc", ".h5");
  const auto num_groups = set.total.size();
  const H5FileHandle file(H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  EXPECT_GE(file.Id(), 0);
  EXPECT_TRUE(WriteStringAttribute(file.Id(), "filetype", "mgxs"));
  EXPECT_TRUE(H5CreateAttribute<std::int64_t>(
    file.Id(), "energy_groups", static_cast<std::int64_t>(num_groups)));
  EXPECT_TRUE(H5CreateAttribute<std::int64_t>(file.Id(), "delayed_groups", 0));

  EXPECT_TRUE(H5CreateGroup(file.Id(), "/h2"));
  const hid_t group = H5Gopen2(file.Id(), "/h2", H5P_DEFAULT);
  EXPECT_GE(group, 0);
  EXPECT_TRUE(H5CreateAttribute<unsigned int>(group, "order", 0));
  EXPECT_TRUE(H5CreateAttribute<bool>(group, "fissionable", set.fissionable));
  EXPECT_TRUE(WriteStringAttribute(group, "scatter_shape", "[G][G'][Order]"));
  H5Gclose(group);

  EXPECT_TRUE(H5CreateGroup(file.Id(), "/h2/294K"));
  EXPECT_TRUE(H5CreateGroup(file.Id(), "/h2/294K/scatter_data"));
  const hid_t xs = H5Gopen2(file.Id(), "/h2/294K", H5P_DEFAULT);
  EXPECT_GE(xs, 0);
  EXPECT_TRUE(H5WriteDataset1D<double>(xs, "total", set.total));
  if (set.fissionable)
  {
    EXPECT_TRUE(H5WriteDataset1D<double>(xs, "fission", set.fission));
    EXPECT_TRUE(H5WriteDataset1D<double>(xs, "nu-fission", set.nu_fission));
    EXPECT_TRUE(H5WriteDataset1D<double>(xs, "chi", set.chi));
  }
  // OpenMC stores, for each incoming group, the outgoing groups g_min..g_max (1-based). Every
  // pair is stored, so the pairs without a transfer are explicit zeros.
  std::vector<std::vector<double>> scatter(num_groups, std::vector<double>(num_groups, 0.0));
  for (const auto& [from, to, value] : set.transfers)
    scatter[from][to] = value;
  std::vector<double> flat;
  for (const auto& row : scatter)
    flat.insert(flat.end(), row.begin(), row.end());
  EXPECT_TRUE(H5WriteDataset1D<int>(xs, "scatter_data/g_min", std::vector<int>(num_groups, 1)));
  EXPECT_TRUE(H5WriteDataset1D<int>(
    xs, "scatter_data/g_max", std::vector<int>(num_groups, static_cast<int>(num_groups))));
  EXPECT_TRUE(H5WriteDataset1D<double>(xs, "scatter_data/scatter_matrix", flat));
  H5Gclose(xs);
  return path.string();
}

/// Loads the set "h2" of the library written for `set` with the given particle types.
MultiGroupXS
LoadOpenMC(const OpenMCSet& set, const std::vector<std::string>& particle_types, std::string* path)
{
  const auto file_name = WriteOpenMCFile(set);
  if (path)
    *path = file_name;
  try
  {
    auto xs = MultiGroupXS::LoadFromOpenMC(file_name, "h2", 294.0, {}, particle_types);
    std::filesystem::remove(file_name);
    return xs;
  }
  catch (...)
  {
    std::filesystem::remove(file_name);
    throw;
  }
}

/// The warnings that `f` logs on this rank and that hold `part`, each on one line, without the
/// colors, the rank and time stamps, and the line breaks of the log.
template <typename F>
std::vector<std::string>
WarningsWith(const std::string& part, const F& f)
{
  testing::internal::CaptureStdout();
  std::string error;
  try
  {
    f();
  }
  catch (const std::exception& err)
  {
    error = err.what();
  }
  auto text = testing::internal::GetCapturedStdout();
  EXPECT_EQ(error, "");
  text = std::regex_replace(text, std::regex("\x1b\\[[0-9;]*m"), "");
  text = std::regex_replace(text, std::regex("(^|\n)\\[[0-9]+\\] +[0-9:.]+"), " ");
  text = std::regex_replace(text, std::regex("\\s+"), " ");
  const std::string begin = "*** WARNING ***";
  std::vector<std::string> warnings;
  for (auto start = text.find(begin); start != std::string::npos;)
  {
    const auto next = text.find(begin, start + begin.size());
    const auto warning = text.substr(start, next == std::string::npos ? next : next - start);
    if (Contains(warning, part))
      warnings.push_back(warning);
    start = next;
  }
  return warnings;
}

/// Writes the text to a file of this rank, loads it and returns the warnings about its SIGMA_A.
/// The absorption loaded is stored in `sigma_a`.
std::vector<std::string>
AbsorptionWarnings(const std::string& text, std::vector<double>& sigma_a)
{
  return WarningsWith("SIGMA_A in ", [&] { sigma_a = LoadText(text).GetSigmaAbsorption(); });
}

const OpenMCSet kOpenMCH2 = {kH2SigmaT, kH2Transfers};

} // namespace

TEST(ParticleTypesTest, ExistingParticleTypesKeepTheirValues)
{
  // NEUTRON is appended, so the values of the CEPXS species are unchanged.
  EXPECT_EQ(static_cast<int>(ParticleType::UNKNOWN), 0);
  EXPECT_EQ(static_cast<int>(ParticleType::PHOTON), 1);
  EXPECT_EQ(static_cast<int>(ParticleType::ELECTRON), 2);
  EXPECT_EQ(static_cast<int>(ParticleType::POSITRON), 3);
  EXPECT_EQ(static_cast<int>(ParticleType::NEUTRON), 4);
}

TEST(ParticleTypesTest, ReadsTheSection)
{
  const std::string with = kFourGroupHeader + kFourGroupTypes + kFourGroupAbsorption;
  const std::string without = kFourGroupHeader + kFourGroupAbsorption;

  const auto xs = LoadText(with);
  EXPECT_EQ(xs.GetParticleTypes(), kFourGroupExpected);

  // The section adds the species and changes no other data.
  const auto plain = LoadText(without);
  EXPECT_TRUE(plain.GetParticleTypes().empty());
  EXPECT_EQ(xs.GetNumGroups(), plain.GetNumGroups());
  EXPECT_EQ(xs.GetSigmaTotal(), plain.GetSigmaTotal());
  EXPECT_EQ(xs.GetSigmaAbsorption(), plain.GetSigmaAbsorption());
  EXPECT_EQ(xs.IsFissionable(), plain.IsFissionable());
  EXPECT_EQ(xs.GetTransferMatrices().size(), plain.GetTransferMatrices().size());
}

TEST(ParticleTypesTest, RefusesMalformedSections)
{
  // Each section is refused, with a message naming the reason.
  const std::vector<std::pair<std::string, std::string>> cases = {
    {"0 neutron\n1 photon\n2 gamma\n3 photon\n", "Unknown particle name \"gamma\""},
    {"0 Neutron\n1 photon\n2 photon\n3 photon\n", "Unknown particle name \"Neutron\""},
    {"0 neutron\n1 PHOTON\n2 photon\n3 photon\n", "Unknown particle name \"PHOTON\""},
    {"0 neutron\n1 photon\n2 photon\n3 Electron\n", "Unknown particle name \"Electron\""},
    {"0 neutron\n1 neutron\n3 photon\n", "Group 2 is missing"},
    {"0 neutron\n1 neutron\n2 photon\n", "Group 3 is missing"},
    {"0 neutron\n1 neutron\n2 photon\n3 photon\n1 photon\n", "Duplicate group index 1"},
    {"0 neutron\n1 neutron\n0 neutron\n2 photon\n3 photon\n", "Duplicate group index 0"},
    {"0 neutron\n1 neutron\n2 photon\n4 photon\n", "out of range"},
    {"0 neutron\n1 neutron\n2 photon\n-3 photon\n", "is not a non-negative integer"},
    {"0 neutron\n1 neutron\n2\n3 photon\n", "Missing particle name after group index 2"},
    {"0 neutron\n1 neutron\n2 photon photon\n3 photon\n", "Unexpected text \"photon\""},
  };
  for (const auto& [body, reason] : cases)
  {
    SCOPED_TRACE(body);
    const auto text = Cat(kFourGroupHeader,
                          kFourGroupAbsorption,
                          "PARTICLE_TYPES_BEGIN\n",
                          body,
                          "PARTICLE_TYPES_END\n");
    const auto message = RefusalNamingTheFile(text);
    EXPECT_TRUE(Contains(message, reason)) << message;
    EXPECT_THROW(LoadText(text), std::logic_error);
  }

  // A second section is refused even when both are valid and equal.
  const auto twice = kFourGroupHeader + kFourGroupTypes + kFourGroupAbsorption + kFourGroupTypes;
  const auto message = RefusalNamingTheFile(twice);
  EXPECT_TRUE(Contains(message, "Duplicate section \"PARTICLE_TYPES_BEGIN\"")) << message;
  EXPECT_THROW(LoadText(twice), std::logic_error);

  // The section needs NUM_GROUPS first and must be closed.
  EXPECT_FALSE(ReadError(kFourGroupTypes + kFourGroupHeader + kFourGroupAbsorption).empty());
  EXPECT_FALSE(ReadError(kFourGroupHeader + kFourGroupAbsorption +
                         "PARTICLE_TYPES_BEGIN\n0 neutron\n1 neutron\n2 photon\n3 photon\n")
                 .empty());
}

TEST(ParticleTypesTest, CombineMergesNeutronsLikeOtherSpecies)
{
  const auto np = std::make_shared<MultiGroupXS>(LoadText(kTwoGroupBase + kNPTypes));
  const auto pp = std::make_shared<MultiGroupXS>(
    LoadText(kTwoGroupBase + Section("PARTICLE_TYPES", {"0 photon", "1 photon"})));
  const auto nn = std::make_shared<MultiGroupXS>(
    LoadText(kTwoGroupBase + Section("PARTICLE_TYPES", {"0 neutron", "1 neutron"})));
  const auto none = std::make_shared<MultiGroupXS>(LoadText(kTwoGroupBase));
  ASSERT_TRUE(none->GetParticleTypes().empty());

  const std::vector<ParticleType> expected_np = {ParticleType::NEUTRON, ParticleType::PHOTON};
  const std::vector<ParticleType> expected_nn = {ParticleType::NEUTRON, ParticleType::NEUTRON};
  EXPECT_EQ(np->GetParticleTypes(), expected_np);

  // A material without species takes the species of the others, in either order.
  EXPECT_EQ(MultiGroupXS::Combine({{np, 0.25}, {none, 0.75}}).GetParticleTypes(), expected_np);
  EXPECT_EQ(MultiGroupXS::Combine({{none, 0.75}, {np, 0.25}}).GetParticleTypes(), expected_np);
  EXPECT_EQ(MultiGroupXS::Combine({{np, 0.5}, {np, 0.5}}).GetParticleTypes(), expected_np);
  EXPECT_EQ(MultiGroupXS::Combine({{nn, 0.5}, {none, 0.5}, {nn, 0.5}}).GetParticleTypes(),
            expected_nn);

  // Neutron and photon species in the same group conflict, in either order.
  EXPECT_THROW(MultiGroupXS::Combine({{np, 0.5}, {pp, 0.5}}), std::logic_error);
  EXPECT_THROW(MultiGroupXS::Combine({{pp, 0.5}, {np, 0.5}}), std::logic_error);
  EXPECT_THROW(MultiGroupXS::Combine({{nn, 0.5}, {np, 0.5}}), std::logic_error);
  EXPECT_THROW(MultiGroupXS::Combine({{np, 0.5}, {nn, 0.5}}), std::logic_error);
  EXPECT_THROW(MultiGroupXS::Combine({{none, 0.5}, {np, 0.5}, {pp, 0.5}}), std::logic_error);
}

TEST(ParticleTypesTest, CrossingTransfersAreLeftOutOfTheAbsorption)
{
  // Without SIGMA_A a file whose transfers cross species loads. A moment-0 transfer to a group of
  // another species produces that species, so only the transfers to groups of the same species
  // are subtracted from sigma_t (values exact in binary).
  const auto header2 = std::string("NUM_GROUPS 4\nNUM_MOMENTS 2\n") +
                       "SIGMA_T_BEGIN\n0 1.0\n1 2.0\n2 0.5\n3 0.25\nSIGMA_T_END\n";
  const std::vector<ParticleType> nnpp = {
    ParticleType::NEUTRON, ParticleType::NEUTRON, ParticleType::PHOTON, ParticleType::PHOTON};
  {
    const auto message = ReadError(header2 + kNNPPTypes + kCrossingTransfers);
    ASSERT_TRUE(message.empty()) << message;
    const auto typed = LoadText(header2 + kNNPPTypes + kCrossingTransfers);
    EXPECT_EQ(typed.GetParticleTypes(), nnpp);
    // Group 0 keeps 0 -> 0 and 0 -> 1 (0.625) and leaves out 0 -> 2 and 0 -> 3; group 1 keeps
    // 1 -> 1 (1.5) and leaves out 1 -> 2 and 1 -> 3; the photon groups transfer only to photons.
    EXPECT_EQ(typed.GetSigmaAbsorption(), (std::vector<double>{0.375, 0.5, 0.3125, 0.125}));
    // Without the section every transfer counts.
    const auto plain = LoadText(header2 + kCrossingTransfers);
    EXPECT_EQ(plain.GetSigmaAbsorption(), (std::vector<double>{0.28125, 0.125, 0.3125, 0.125}));
    // The section order in the file does not matter.
    const auto later = LoadText(header2 + kCrossingTransfers + kNNPPTypes);
    EXPECT_EQ(later.GetSigmaAbsorption(), typed.GetSigmaAbsorption());
  }

  // Only moment 0 counts: when only moment 1 crosses species, the absorption is that of the file
  // without the section.
  {
    const auto typed = LoadText(header2 + kMomentOneCrossing + kNNPPTypes);
    const auto plain = LoadText(header2 + kMomentOneCrossing);
    EXPECT_EQ(typed.GetSigmaAbsorption(), (std::vector<double>{0.375, 0.5, 0.3125, 0.125}));
    EXPECT_EQ(typed.GetSigmaAbsorption(), plain.GetSigmaAbsorption());
  }

  // A photon-to-neutron transfer is left out of the photon group's absorption.
  {
    const std::string reverse = "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.5\n"
                                "M_GFROM_GTO_VAL 0 3 1 0.0625\nTRANSFER_MOMENTS_END\n";
    EXPECT_EQ(LoadText(header2 + kNNPPTypes + reverse).GetSigmaAbsorption(),
              (std::vector<double>{0.5, 2.0, 0.5, 0.25}));
    EXPECT_EQ(LoadText(header2 + reverse).GetSigmaAbsorption(),
              (std::vector<double>{0.5, 2.0, 0.5, 0.1875}));
  }

  // A negative crossing entry is left out like a positive one.
  {
    const std::string negative = "TRANSFER_MOMENTS_BEGIN\n"
                                 "M_GFROM_GTO_VAL 0 0 0 0.5\n"
                                 "M_GFROM_GTO_VAL 0 0 2 -0.0625\n"
                                 "M_GFROM_GTO_VAL 0 2 3 0.0625\n"
                                 "M_GFROM_GTO_VAL 1 0 2 -0.0625\n"
                                 "TRANSFER_MOMENTS_END\n";
    EXPECT_EQ(LoadText(header2 + kNNPPTypes + negative).GetSigmaAbsorption(),
              (std::vector<double>{0.5, 2.0, 0.4375, 0.25}));
    EXPECT_EQ(LoadText(header2 + negative).GetSigmaAbsorption(),
              (std::vector<double>{0.5625, 2.0, 0.4375, 0.25}));
  }

  // An explicit SIGMA_A is kept as given, whatever the transfers.
  {
    const auto xs = LoadText(header2 + kNNPPTypes + kCrossingTransfers + kFourGroupAbsorption);
    EXPECT_EQ(xs.GetSigmaAbsorption(), (std::vector<double>{0.5, 1.0, 0.25, 0.125}));
    EXPECT_EQ(xs.GetParticleTypes(), nnpp);
    const auto xs1 = LoadText(header2 + kMomentOneCrossing + kFourGroupAbsorption + kNNPPTypes);
    EXPECT_EQ(xs1.GetSigmaAbsorption(), (std::vector<double>{0.5, 1.0, 0.25, 0.125}));
    const auto plain = LoadText(header2 + kCrossingTransfers + kFourGroupAbsorption);
    EXPECT_EQ(plain.GetSigmaAbsorption(), (std::vector<double>{0.5, 1.0, 0.25, 0.125}));
  }

  // One species everywhere: every transfer counts, as without the section.
  {
    const auto neutrons =
      Section("PARTICLE_TYPES", {"0 neutron", "1 neutron", "2 neutron", "3 neutron"});
    EXPECT_EQ(LoadText(header2 + neutrons + kCrossingTransfers).GetSigmaAbsorption(),
              (std::vector<double>{0.28125, 0.125, 0.3125, 0.125}));
  }
}

/// The reader keeps a given SIGMA_A. In a file with particle types it warns, once per file and on
/// rank 0 only, when the values differ, below or above, from the total minus the transfers to
/// groups of the same species: the usual mistake is an absorption that is also net of the transfers
/// to other species.
TEST(ParticleTypesTest, WarnsOfAnAbsorptionNetOfCrossingTransfers)
{
  const bool root = mpi_comm.rank() == 0;
  std::vector<double> sigma_a;

  // 1.0 - 0.5 - 0.3 = 0.2 in the neutron group, where 1.0 - 0.5 = 0.5 is inferred.
  const std::vector<double> net = {0.2, 0.08};
  auto warnings = AbsorptionWarnings(NativeText(kH2SigmaT, net, kH2Transfers, kNP), sigma_a);
  EXPECT_EQ(sigma_a, net);
  ASSERT_EQ(warnings.size(), root ? 1U : 0U);
  if (root)
  {
    EXPECT_TRUE(Contains(warnings[0], "opensn_species_absorption")) << warnings[0];
    EXPECT_TRUE(Names(warnings[0], {"group 0", "0.2", "0.5", "1 of 2 groups"}));
  }

  // A value above the inferred one warns too: 0.75 in the neutron group, where 0.5 is inferred. The
  // warning names the cause of such a value, the extra neutrons of (n,xn) transfers.
  const std::vector<double> above = {0.75, 0.08};
  warnings = AbsorptionWarnings(NativeText(kH2SigmaT, above, kH2Transfers, kNP), sigma_a);
  EXPECT_EQ(sigma_a, above);
  ASSERT_EQ(warnings.size(), root ? 1U : 0U);
  if (root)
  {
    EXPECT_TRUE(Names(warnings[0], {"group 0", "0.75", "0.5", "1 of 2 groups"}));
    EXPECT_TRUE(Contains(warnings[0], "(n,xn)")) << warnings[0];
  }

  // Two groups differ, the second by more: one warning, which gives the larger difference.
  const std::vector<double> two = {0.4, 0.5, 0.25, 0.25};
  const std::vector<double> total = {1.0, 1.0, 0.5, 0.5};
  const std::vector<std::string> npnp = {"neutron", "photon", "neutron", "photon"};
  const std::vector<Transfer> transfers = {
    {0, 0, 0.5}, {0, 1, 0.1}, {1, 1, 0.25}, {1, 2, 0.25}, {2, 2, 0.25}, {3, 3, 0.25}};
  warnings = AbsorptionWarnings(NativeText(total, two, transfers, npnp), sigma_a);
  EXPECT_EQ(sigma_a, two);
  ASSERT_EQ(warnings.size(), root ? 1U : 0U);
  if (root)
  {
    EXPECT_TRUE(Names(warnings[0], {"group 1", "0.5", "0.75", "2 of 4 groups"}));
    EXPECT_FALSE(HasField(warnings[0], "group 0")) << warnings[0];
  }

  // Silent: the same-species absorption, the same in a file whose numbers have five significant
  // digits, a file without particle types, and a file without SIGMA_A, whose absorption is
  // inferred with the usual warning.
  for (const auto& text :
       {NativeText(kH2SigmaT, kH2SigmaA, kH2Transfers, kNP),
        NativeText({1.2346, 0.12346}, {0.41153, 0.10288}, {{0, 0, 0.82304}, {1, 1, 0.020576}}, kNP),
        NativeText(kH2SigmaT, net, kH2Transfers, {}),
        NativeText(kH2SigmaT, {0.375, 0.0625}, kH2Transfers, {}),
        NativeText(kH2SigmaT, {}, kH2Transfers, kNP)})
  {
    SCOPED_TRACE(text);
    EXPECT_TRUE(AbsorptionWarnings(text, sigma_a).empty());
  }
  warnings = WarningsWith("Estimating absorption from the transfer matrices",
                          [&] { LoadText(NativeText(kH2SigmaT, {}, kH2Transfers, kNP)); });
  EXPECT_EQ(warnings.size(), root ? 1U : 0U);
}

TEST(ParticleTypesTest, FissionDataMustVanishOutsideNeutronGroups)
{
  const std::string precursors1 = "NUM_PRECURSORS 1\n"
                                  "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.1\n"
                                  "PRECURSOR_DECAY_CONSTANTS_END\n"
                                  "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 1.0\n"
                                  "PRECURSOR_FRACTIONAL_YIELDS_END\n";
  const std::string precursors2 = "NUM_PRECURSORS 2\n"
                                  "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.1\n1 1.0\n"
                                  "PRECURSOR_DECAY_CONSTANTS_END\n"
                                  "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 0.5\n1 0.5\n"
                                  "PRECURSOR_FRACTIONAL_YIELDS_END\n";
  const auto sigma_f = Section("SIGMA_F", {"0 0.1", "1 0.0"});

  // (data, the fields the refusal names: the quantity, the group or matrix entry, and the species
  // where a group is named). Without the section every file loads.
  const std::vector<std::pair<std::string, std::vector<std::string>>> cases = {
    {Section("SIGMA_F", {"0 0.1", "1 0.05"}) + Section("NU", {"0 2.5", "1 2.5"}) +
       Section("CHI", {"0 1.0", "1 0.0"}),
     {"SIGMA_F", "group 1", "photon"}},
    {Section("NU_SIGMA_F", {"0 0.25", "1 0.125"}) + Section("NU", {"0 2.5", "1 2.5"}) +
       Section("CHI", {"0 1.0", "1 0.0"}),
     {"NU_SIGMA_F", "group 1", "photon"}},
    {sigma_f + Section("NU", {"0 2.5", "1 2.0"}) + Section("CHI", {"0 1.0", "1 0.0"}),
     {"NU", "group 1", "photon"}},
    {sigma_f + Section("NU_PROMPT", {"0 2.5", "1 2.0"}) + Section("CHI_PROMPT", {"0 1.0", "1 0.0"}),
     {"NU_PROMPT", "group 1", "photon"}},
    {precursors1 + sigma_f + Section("NU_PROMPT", {"0 2.5", "1 0.0"}) +
       Section("NU_DELAYED", {"0 0.01", "1 0.02"}) + Section("CHI_PROMPT", {"0 1.0", "1 0.0"}) +
       "CHI_DELAYED_BEGIN\nG_PRECURSOR_VAL 0 0 1.0\nCHI_DELAYED_END\n",
     {"NU_DELAYED", "group 1", "photon"}},
    {sigma_f + Section("NU", {"0 2.5", "1 0.0"}) + Section("CHI", {"0 0.75", "1 0.25"}),
     {"CHI", "group 1", "photon"}},
    {sigma_f + Section("NU_PROMPT", {"0 2.5", "1 0.0"}) +
       Section("CHI_PROMPT", {"0 0.75", "1 0.25"}),
     {"CHI_PROMPT", "group 1", "photon"}},
    {precursors2 + sigma_f + Section("NU_PROMPT", {"0 2.5", "1 0.0"}) +
       Section("NU_DELAYED", {"0 0.01", "1 0.0"}) + Section("CHI_PROMPT", {"0 1.0", "1 0.0"}) +
       "CHI_DELAYED_BEGIN\nG_PRECURSOR_VAL 0 0 1.0\nG_PRECURSOR_VAL 0 1 0.75\n"
       "G_PRECURSOR_VAL 1 1 0.25\nCHI_DELAYED_END\n",
     {"CHI_DELAYED", "precursor 1", "group 1", "photon"}},
    {sigma_f + "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 0.25\nGPRIME_G_VAL 1 0 0.05\n"
               "PRODUCTION_MATRIX_END\n",
     {"PRODUCTION_MATRIX", "(1, 0)"}},
    {sigma_f + "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 0.25\nGPRIME_G_VAL 0 1 1.5\n"
               "PRODUCTION_MATRIX_END\n",
     {"PRODUCTION_MATRIX", "(0, 1)"}},
  };
  for (const auto& [data, fields] : cases)
  {
    SCOPED_TRACE(data);
    const auto message = RefusalNamingTheFile(Cat(kTwoGroupBase, kNPTypes, data));
    EXPECT_TRUE(Names(message, fields));
    EXPECT_THROW(LoadText(Cat(kTwoGroupBase, data, kNPTypes)), std::logic_error);

    // The same data without the section load as before.
    EXPECT_TRUE(ReadError(Cat(kTwoGroupBase, data)).empty());
    EXPECT_NO_THROW(LoadText(Cat(kTwoGroupBase, data)));
  }

  // Any species other than neutron counts, and the refusal names it.
  {
    const auto data = Section("SIGMA_F", {"0 0.1", "1 0.05"}) + Section("NU", {"0 2.5", "1 2.5"}) +
                      Section("CHI", {"0 1.0", "1 0.0"});
    for (const std::string name : {"electron", "photon", "positron"})
    {
      SCOPED_TRACE(name);
      const auto message = RefusalNamingTheFile(
        Cat(kTwoGroupBase, Section("PARTICLE_TYPES", {"0 neutron", "1 " + name}), data));
      EXPECT_TRUE(Names(message, {"SIGMA_F", "group 1", name}));
    }
  }

  // Fission data with explicit zeros in the photon group are accepted.
  const auto fissile =
    LoadText(kTwoGroupBase + kNPTypes + sigma_f + Section("NU", {"0 2.5", "1 0.0"}) +
             Section("CHI", {"0 1.0", "1 0.0"}));
  EXPECT_TRUE(fissile.IsFissionable());
  const std::vector<ParticleType> expected_np = {ParticleType::NEUTRON, ParticleType::PHOTON};
  EXPECT_EQ(fissile.GetParticleTypes(), expected_np);
  const auto plain = LoadText(kTwoGroupBase + sigma_f + Section("NU", {"0 2.5", "1 0.0"}) +
                              Section("CHI", {"0 1.0", "1 0.0"}));
  EXPECT_EQ(fissile.GetNuSigmaF(), plain.GetNuSigmaF());
  EXPECT_EQ(fissile.GetProductionMatrix(), plain.GetProductionMatrix());
}

TEST(ParticleTypesTest, ElectronGroupsWithoutStoppingPowerLeaveCSDAOff)
{
  // Declaring electron groups in a native file imports no stopping power.
  const auto xs = LoadText(kTwoGroupBase + Section("PARTICLE_TYPES", {"0 photon", "1 electron"}) +
                           "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 1 0.125\n"
                           "TRANSFER_MOMENTS_END\n");
  const std::vector<ParticleType> expected = {ParticleType::PHOTON, ParticleType::ELECTRON};
  EXPECT_EQ(xs.GetParticleTypes(), expected);
  EXPECT_TRUE(xs.GetStoppingPower().empty());
  EXPECT_TRUE(xs.GetStoppingPowerGroupRanges().empty());
  EXPECT_EQ(xs.GetByName("stopping_power"), nullptr);
  const std::vector<double> sigma_a = {0.5, 0.25};
  EXPECT_EQ(xs.GetSigmaAbsorption(), sigma_a);
}

TEST(ParticleTypesTest, ReadsWithEnergyDepositionInEitherOrder)
{
  // PARTICLE_TYPES and ENERGY_DEPOSITION are independent sections: with both in a file, in either
  // order, adjacent or apart, each gives the data it gives alone.
  const auto deposition =
    Section("ENERGY_DEPOSITION", {"3 0.12345678901234567", "0 0.1", "2 0.0", "1 -2.5e-3"});
  const std::vector<double> expected_ed = {0.1, -2.5e-3, 0.0, 0.12345678901234567};

  const std::vector<std::pair<std::string, std::string>> files = {
    {"PARTICLE_TYPES first",
     Cat(kFourGroupHeader, kFourGroupTypes, deposition, kFourGroupAbsorption)},
    {"ENERGY_DEPOSITION first",
     Cat(kFourGroupHeader, deposition, kFourGroupTypes, kFourGroupAbsorption)},
    {"PARTICLE_TYPES first, apart",
     Cat(kFourGroupHeader, kFourGroupTypes, kFourGroupAbsorption, deposition)},
    {"ENERGY_DEPOSITION first, apart",
     Cat(kFourGroupHeader, deposition, kFourGroupAbsorption, kFourGroupTypes)},
  };
  const auto plain = LoadText(kFourGroupHeader + kFourGroupAbsorption);
  for (const auto& [label, text] : files)
  {
    SCOPED_TRACE(label);
    const auto xs = LoadText(text);
    EXPECT_EQ(xs.GetParticleTypes(), kFourGroupExpected);
    EXPECT_EQ(xs.GetEnergyDeposition(), expected_ed);
    const auto* by_name = xs.GetByName("energy_deposition");
    ASSERT_NE(by_name, nullptr);
    EXPECT_EQ(*by_name, expected_ed);
    EXPECT_EQ(xs.GetSigmaTotal(), plain.GetSigmaTotal());
    EXPECT_EQ(xs.GetSigmaAbsorption(), plain.GetSigmaAbsorption());
  }

  // Each section alone gives the same data and leaves the other empty.
  const auto types_only = LoadText(kFourGroupHeader + kFourGroupTypes + kFourGroupAbsorption);
  EXPECT_EQ(types_only.GetParticleTypes(), kFourGroupExpected);
  EXPECT_TRUE(types_only.GetEnergyDeposition().empty());
  const auto ed_only = LoadText(kFourGroupHeader + deposition + kFourGroupAbsorption);
  EXPECT_EQ(ed_only.GetEnergyDeposition(), expected_ed);
  EXPECT_TRUE(ed_only.GetParticleTypes().empty());

  // Combine keeps the species and weights the energy deposition by density; Scale multiplies the
  // energy deposition and leaves the species.
  const auto a = std::make_shared<MultiGroupXS>(LoadText(files[0].second));
  const auto b = std::make_shared<MultiGroupXS>(
    LoadText(Cat(kFourGroupHeader,
                 Section("ENERGY_DEPOSITION", {"0 0.5", "1 0.25", "2 -0.125", "3 2.0"}),
                 kFourGroupTypes,
                 kFourGroupAbsorption)));
  auto combined = MultiGroupXS::Combine({{a, 0.25}, {b, 0.75}});
  std::vector<double> weighted(4);
  for (unsigned int g = 0; g < 4; ++g)
    weighted[g] = 0.25 * a->GetEnergyDeposition()[g] + 0.75 * b->GetEnergyDeposition()[g];
  EXPECT_EQ(combined.GetParticleTypes(), kFourGroupExpected);
  EXPECT_EQ(combined.GetEnergyDeposition(), weighted);
  combined.Scale(2.0);
  for (unsigned int g = 0; g < 4; ++g)
    EXPECT_EQ(combined.GetEnergyDeposition()[g], 2.0 * weighted[g]) << "group " << g;
  EXPECT_EQ(combined.GetParticleTypes(), kFourGroupExpected);
}

TEST(ParticleTypesTest, DelayedNeutronDataInNeutronGroupsLoad)
{
  // A coupled neutron-photon file with delayed neutron precursors loads when the fission and
  // precursor data vanish in the photon groups, here written as explicit zeros. There are more
  // precursors than neutron groups, so a precursor index is also the index of a photon group.
  const auto header2 = std::string("NUM_GROUPS 4\nNUM_MOMENTS 2\n") +
                       "SIGMA_T_BEGIN\n0 1.0\n1 2.0\n2 0.5\n3 0.25\nSIGMA_T_END\n";
  const std::string delayed =
    Cat(std::string("NUM_PRECURSORS 3\n"),
        "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.0125\n1 0.25\n2 2.0\n"
        "PRECURSOR_DECAY_CONSTANTS_END\n",
        "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 0.25\n1 0.5\n2 0.25\n"
        "PRECURSOR_FRACTIONAL_YIELDS_END\n",
        Section("SIGMA_F", {"0 0.125", "1 0.0625", "2 0.0", "3 0.0"}),
        Section("NU_PROMPT", {"0 2.5", "1 2.25", "2 0.0", "3 0.0"}),
        Section("NU_DELAYED", {"0 0.0078125", "1 0.015625", "2 0.0", "3 0.0"}),
        Section("CHI_PROMPT", {"0 0.75", "1 0.25", "2 0.0", "3 0.0"}),
        "CHI_DELAYED_BEGIN\n"
        "G_PRECURSOR_VAL 0 0 0.5\nG_PRECURSOR_VAL 1 0 0.5\nG_PRECURSOR_VAL 2 0 0.0\n"
        "G_PRECURSOR_VAL 1 1 1.0\nG_PRECURSOR_VAL 3 1 0.0\n"
        "G_PRECURSOR_VAL 0 2 0.25\nG_PRECURSOR_VAL 1 2 0.75\n"
        "CHI_DELAYED_END\n");
  const auto body = Cat(kCrossingTransfers, kFourGroupAbsorption, delayed);
  const std::vector<ParticleType> nnpp = {
    ParticleType::NEUTRON, ParticleType::NEUTRON, ParticleType::PHOTON, ParticleType::PHOTON};

  const auto message = ReadError(header2 + kNNPPTypes + body);
  ASSERT_TRUE(message.empty()) << message;
  const auto typed = LoadText(header2 + kNNPPTypes + body);
  const auto plain = LoadText(header2 + body);
  EXPECT_EQ(typed.GetParticleTypes(), nnpp);
  ASSERT_TRUE(typed.IsFissionable());

  // The precursors as given (yields and spectra already normalized).
  const std::vector<double> decay = {0.0125, 0.25, 2.0};
  const std::vector<double> yields = {0.25, 0.5, 0.25};
  const std::vector<std::vector<double>> spectra = {
    {0.5, 0.5, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.25, 0.75, 0.0, 0.0}};
  ASSERT_EQ(typed.GetNumPrecursors(), 3U);
  ASSERT_EQ(typed.GetPrecursors().size(), 3U);
  for (size_t j = 0; j < 3; ++j)
  {
    SCOPED_TRACE(j);
    EXPECT_EQ(typed.GetPrecursors()[j].decay_constant, decay[j]);
    EXPECT_EQ(typed.GetPrecursors()[j].fractional_yield, yields[j]);
    EXPECT_EQ(typed.GetPrecursors()[j].emission_spectrum, spectra[j]);
    EXPECT_EQ(plain.GetPrecursors()[j].emission_spectrum, spectra[j]);
  }

  // The production data are exact in binary: sigma_f times the yields.
  const std::vector<double> nu_prompt_sigma_f = {0.3125, 0.140625, 0.0, 0.0};
  const std::vector<double> nu_delayed_sigma_f = {0.0009765625, 0.0009765625, 0.0, 0.0};
  const std::vector<double> nu_sigma_f = {0.3134765625, 0.1416015625, 0.0, 0.0};
  EXPECT_EQ(typed.GetNuPromptSigmaF(), nu_prompt_sigma_f);
  EXPECT_EQ(typed.GetNuDelayedSigmaF(), nu_delayed_sigma_f);
  EXPECT_EQ(typed.GetNuSigmaF(), nu_sigma_f);
  EXPECT_EQ(typed.GetSigmaAbsorption(), (std::vector<double>{0.5, 1.0, 0.25, 0.125}));

  // The section changes none of the data.
  EXPECT_EQ(typed.GetNumPrecursors(), plain.GetNumPrecursors());
  EXPECT_EQ(typed.GetNuPromptSigmaF(), plain.GetNuPromptSigmaF());
  EXPECT_EQ(typed.GetNuDelayedSigmaF(), plain.GetNuDelayedSigmaF());
  EXPECT_EQ(typed.GetNuSigmaF(), plain.GetNuSigmaF());
  EXPECT_EQ(typed.GetProductionMatrix(), plain.GetProductionMatrix());
  EXPECT_EQ(typed.GetSigmaAbsorption(), plain.GetSigmaAbsorption());
}

TEST(ParticleTypesTest, NeutronOnlyProductionMatrixLoads)
{
  // An explicit production matrix with neutron-to-neutron entries only (and explicit zeros in
  // photon rows and columns) loads with the section, as without it.
  const auto header2 = std::string("NUM_GROUPS 4\nNUM_MOMENTS 2\n") +
                       "SIGMA_T_BEGIN\n0 1.0\n1 2.0\n2 0.5\n3 0.25\nSIGMA_T_END\n";
  const std::string production = Cat(Section("SIGMA_F", {"0 0.125", "1 0.0625", "2 0.0", "3 0.0"}),
                                     std::string("PRODUCTION_MATRIX_BEGIN\n"),
                                     "GPRIME_G_VAL 0 0 0.25\nGPRIME_G_VAL 0 1 0.125\n"
                                     "GPRIME_G_VAL 1 0 0.0625\nGPRIME_G_VAL 1 1 0.03125\n"
                                     "GPRIME_G_VAL 2 0 0.0\nGPRIME_G_VAL 1 3 0.0\n"
                                     "PRODUCTION_MATRIX_END\n");
  const auto body = Cat(kCrossingTransfers, kFourGroupAbsorption, production);
  const std::vector<ParticleType> nnpp = {
    ParticleType::NEUTRON, ParticleType::NEUTRON, ParticleType::PHOTON, ParticleType::PHOTON};

  const auto message = ReadError(header2 + kNNPPTypes + body);
  ASSERT_TRUE(message.empty()) << message;
  const auto typed = LoadText(header2 + kNNPPTypes + body);
  const auto plain = LoadText(header2 + body);
  EXPECT_EQ(typed.GetParticleTypes(), nnpp);
  ASSERT_TRUE(typed.IsFissionable());
  EXPECT_EQ(typed.GetNumPrecursors(), 0U);

  const std::vector<std::vector<double>> matrix = {{0.25, 0.125, 0.0, 0.0},
                                                   {0.0625, 0.03125, 0.0, 0.0},
                                                   {0.0, 0.0, 0.0, 0.0},
                                                   {0.0, 0.0, 0.0, 0.0}};
  EXPECT_EQ(typed.GetProductionMatrix(), matrix);
  // nu_sigma_f sums each column of the matrix: nu = 2.5 in both neutron groups.
  EXPECT_EQ(typed.GetNuSigmaF(), (std::vector<double>{0.3125, 0.15625, 0.0, 0.0}));
  EXPECT_EQ(typed.GetSigmaFission(), (std::vector<double>{0.125, 0.0625, 0.0, 0.0}));

  EXPECT_EQ(typed.GetProductionMatrix(), plain.GetProductionMatrix());
  EXPECT_EQ(typed.GetNuSigmaF(), plain.GetNuSigmaF());
  EXPECT_EQ(typed.GetSigmaAbsorption(), plain.GetSigmaAbsorption());
}

TEST(ParticleTypesTest, NamesAreExactLowerCase)
{
  const std::vector<std::pair<ParticleType, std::string>> names = {
    {N, "neutron"}, {P, "photon"}, {E, "electron"}, {ParticleType::POSITRON, "positron"}};
  for (const auto& [type, name] : names)
  {
    EXPECT_EQ(ParticleTypeName(type), name);
    const auto parsed = ParticleTypeFromName(name);
    EXPECT_EQ(parsed, std::optional<ParticleType>(type)) << name;
  }
  EXPECT_EQ(ParticleTypeName(U), "unknown");
  for (const std::string name : {"unknown", "Neutron", "PHOTON", "gamma", "", " neutron"})
    EXPECT_FALSE(ParticleTypeFromName(name).has_value()) << "\"" << name << "\"";
}

TEST(ParticleTypesTest, OpenMCParticleTypesApplyBeforeAbsorption)
{
  // H2 written as an OpenMC library. With particle types the absorption is the same-species value
  // bitwise; without them every transfer counts. Every scattering pair is stored, so the photon
  // to neutron pair is an explicit zero.
  const auto typed = LoadOpenMC(kOpenMCH2, kNP, nullptr);
  EXPECT_EQ(typed.GetParticleTypes(), (std::vector<ParticleType>{N, P}));
  EXPECT_EQ(typed.GetSigmaAbsorption(), kH2SigmaA);

  const auto plain = LoadOpenMC(kOpenMCH2, {}, nullptr);
  EXPECT_TRUE(plain.GetParticleTypes().empty());
  EXPECT_EQ(plain.GetSigmaAbsorption(), (std::vector<double>{1.0 - (0.5 + 0.3), 0.1 - 0.02}));

  // The particle types change nothing else.
  EXPECT_EQ(typed.GetSigmaTotal(), plain.GetSigmaTotal());
  ASSERT_EQ(typed.GetTransferMatrices(false).size(), plain.GetTransferMatrices(false).size());
  EXPECT_EQ(typed.GetTransferMatrix(0, false).rowI_values,
            plain.GetTransferMatrix(0, false).rowI_values);

  // A photon-to-neutron transfer is left out of the photon group's absorption too.
  const OpenMCSet reverse = {{1.0, 0.1}, {{0, 0, 0.5}, {1, 0, 0.03}}};
  EXPECT_EQ(LoadOpenMC(reverse, {"photon", "neutron"}, nullptr).GetSigmaAbsorption(),
            (std::vector<double>{1.0 - 0.5, 0.1}));
  EXPECT_EQ(LoadOpenMC(reverse, {"neutron", "photon"}, nullptr).GetSigmaAbsorption(),
            (std::vector<double>{1.0 - 0.5, 0.1}));
  EXPECT_EQ(LoadOpenMC(reverse, {"neutron", "neutron"}, nullptr).GetSigmaAbsorption(),
            (std::vector<double>{1.0 - 0.5, 0.1 - 0.03}));

  // Fission data in the neutron groups only load with particle types.
  OpenMCSet fissile = kOpenMCH2;
  fissile.fissionable = true;
  fissile.fission = {0.1, 0.0};
  fissile.nu_fission = {0.25, 0.0};
  fissile.chi = {1.0, 0.0};
  const auto fuel = LoadOpenMC(fissile, kNP, nullptr);
  EXPECT_TRUE(fuel.IsFissionable());
  EXPECT_EQ(fuel.GetSigmaAbsorption(), kH2SigmaA);
  EXPECT_EQ(fuel.GetNuSigmaF(), (std::vector<double>{0.25, 0.0}));
}

TEST(ParticleTypesTest, OpenMCParticleTypesAreChecked)
{
  std::string path;

  // One entry per group.
  for (const auto& types :
       std::vector<std::vector<std::string>>{{"neutron"}, {"neutron", "photon", "photon"}})
  {
    const auto message =
      MessageOf<std::invalid_argument>([&] { LoadOpenMC(kOpenMCH2, types, &path); });
    EXPECT_TRUE(Contains(message, path));
    EXPECT_TRUE(Names(message, {"particle_types", std::to_string(types.size())}));
  }

  // Exact lower-case names of the four species; "unknown" is not a name to give.
  for (const std::string name : {"gamma", "Photon", "unknown", ""})
  {
    const auto message =
      MessageOf<std::invalid_argument>([&] { LoadOpenMC(kOpenMCH2, {"neutron", name}, &path); });
    EXPECT_TRUE(Names(message, {"\"" + name + "\"", "particle_types"}));
  }

  // Fission data must vanish outside the neutron groups, as for native files.
  OpenMCSet fissile = kOpenMCH2;
  fissile.fissionable = true;
  fissile.fission = {0.1, 0.05};
  fissile.nu_fission = {0.25, 0.125};
  fissile.chi = {1.0, 0.0};
  {
    const auto message = MessageOf<std::invalid_argument>([&] { LoadOpenMC(fissile, kNP, &path); });
    EXPECT_TRUE(Contains(message, path));
    EXPECT_TRUE(Names(message, {"\"h2\"", "fission", "group 1", "photon"}));
  }
  {
    const auto message = MessageOf<std::invalid_argument>(
      [&] { LoadOpenMC(fissile, {"neutron", "electron"}, &path); });
    EXPECT_TRUE(Contains(message, path));
    EXPECT_TRUE(Names(message, {"\"h2\"", "fission", "group 1", "electron"}));
  }
  fissile.fission = {0.1, 0.0};
  fissile.nu_fission = {0.25, 0.0};
  fissile.chi = {0.75, 0.25};
  {
    const auto message = MessageOf<std::invalid_argument>([&] { LoadOpenMC(fissile, kNP, &path); });
    EXPECT_TRUE(Contains(message, path));
    EXPECT_TRUE(Names(message, {"\"h2\"", "chi", "group 1", "photon"}));
  }
  // Without particle types the same data load.
  EXPECT_NO_THROW(LoadOpenMC(fissile, {}, nullptr));
  EXPECT_NO_THROW(LoadOpenMC(fissile, {"neutron", "neutron"}, nullptr));
}

/// An OpenMC set flagged as fissionable whose fission or production cross section is nonzero only
/// outside the neutron groups while the other is uniformly zero has no fission, so without particle
/// types it loads as nonfissionable with its fission data cleared. With particle types the data are
/// checked as read, before they are cleared, and refused, naming the file, the set, the quantity,
/// the group and its species. Fission in the neutron group alone with a uniformly zero production
/// loads as nonfissionable with particle types too.
TEST(ParticleTypesTest, OpenMCFissionDataAreCheckedBeforeTheyAreCleared)
{
  std::string path;
  OpenMCSet set = kOpenMCH2;
  set.fissionable = true;
  set.chi = {1.0, 0.0};
  for (const auto& [fission, nu_fission, quantity] :
       std::vector<std::tuple<std::vector<double>, std::vector<double>, std::string>>{
         {{0.0, 0.125}, {0.0, 0.0}, "fission"}, {{0.0, 0.0}, {0.0, 0.3}, "nu-fission"}})
  {
    SCOPED_TRACE(quantity);
    set.fission = fission;
    set.nu_fission = nu_fission;
    const auto message = MessageOf<std::invalid_argument>([&] { LoadOpenMC(set, kNP, &path); });
    EXPECT_TRUE(Contains(message, path));
    EXPECT_TRUE(Names(message, {"\"h2\"", quantity, "group 1", "photon"}));
    if (quantity == "fission")
    {
      EXPECT_FALSE(Contains(message, "nu-fission")) << message;
    }

    const auto untyped = LoadOpenMC(set, {}, nullptr);
    EXPECT_FALSE(untyped.IsFissionable());
    EXPECT_TRUE(untyped.GetSigmaFission().empty());
    EXPECT_TRUE(untyped.GetNuSigmaF().empty());
  }

  set.fission = {0.1, 0.0};
  set.nu_fission = {0.0, 0.0};
  const auto typed = LoadOpenMC(set, kNP, nullptr);
  EXPECT_EQ(typed.GetParticleTypes(), (std::vector<ParticleType>{N, P}));
  EXPECT_FALSE(typed.IsFissionable());
  EXPECT_TRUE(typed.GetSigmaFission().empty());
}

/// The fission spectrum of a native file is normalized before the particle types are checked, also
/// when its sum overflows: CHI (1, 1e308, 1e308) in a neutron and two photon groups, with fission
/// in the neutron group alone, is a spectrum nonzero in the photon groups and is refused, naming
/// CHI, the first photon group and its species.
TEST(ParticleTypesTest, OverflowingFissionSpectrumIsCheckedForParticleTypes)
{
  const auto text = [](const std::string& chi)
  {
    return NativeText({1.0, 0.5, 0.5},
                      {0.5, 0.25, 0.25},
                      {{0, 0, 0.5}},
                      {"neutron", "photon", "photon"},
                      "SIGMA_F_BEGIN\n0 0.1\n1 0.0\n2 0.0\nSIGMA_F_END\n"
                      "NU_BEGIN\n0 2.5\n1 0.0\n2 0.0\nNU_END\nCHI_BEGIN\n" +
                        chi + "CHI_END\n");
  };
  const auto message =
    MessageOf<std::logic_error>([&] { LoadText(text("0 1.0\n1 1.0e+308\n2 1.0e+308\n")); });
  EXPECT_TRUE(Names(message, {"CHI", "group 1", "photon"}));
  EXPECT_FALSE(Contains(message, "group 2")) << message;
  // In the neutron group alone the spectrum loads.
  EXPECT_EQ(LoadText(text("0 1.0e+308\n1 0.0\n2 0.0\n")).GetChi(),
            (std::vector<double>{1.0, 0.0, 0.0}));
}

TEST(ParticleTypesTest, CEPXSParticleOrderAppliesBeforeAbsorption)
{
  // The species of each group, from the group counts the library names give, block by block in
  // the particle order: e.g. 50 electron groups, 30 photon groups and 50 positron groups.
  const auto blocks = [](const std::vector<std::pair<ParticleType, unsigned int>>& counts)
  {
    std::vector<ParticleType> types;
    for (const auto& [type, count] : counts)
      types.insert(types.end(), count, type);
    return types;
  };
  // (library, CSDA format, particle order, species). The libraries' transfers cross species, e.g.
  // bremsstrahlung and Compton electrons.
  const std::vector<
    std::tuple<std::string, bool, std::vector<std::string>, std::vector<ParticleType>>>
    cases = {
      {"Cu_40ge_40gp_p15_CEPXS_CSDA.bxslib",
       true,
       {"electron", "photon"},
       blocks({{E, 40}, {P, 40}})},
      {"Al_50ge_30gp_p7_CEPXS_CSDA.bxslib",
       true,
       {"electron", "photon"},
       blocks({{E, 50}, {P, 30}})},
      {"W_50ge_30gp_50gpos_p15_CEPXS_standard.bxslib",
       false,
       {"electron", "photon", "positron"},
       blocks({{E, 50}, {P, 30}, {ParticleType::POSITRON, 50}})},
      {"Cu_40ge_40gp_p15_CEPXS_standard.bxslib",
       false,
       {"electron", "photon"},
       blocks({{E, 40}, {P, 40}})},
    };
  for (const auto& [name, csda, order, species] : cases)
  {
    SCOPED_TRACE(name);
    const auto labeled = MultiGroupXS::LoadFromCEPXS(CEPXSAsset(name), 0, csda, order);
    // The reference uses the species of the library's names, not the loader's map, so that a
    // group placed in another species by the loader is found here and in the absorption below.
    ASSERT_EQ(labeled.GetParticleTypes(), species);

    std::vector<double> scale;
    const auto expected = ReferenceAbsorption(labeled, species, scale);
    const auto all_species = ReferenceAbsorption(labeled, {}, scale);
    double largest_crossing = 0.0;
    for (unsigned int g = 0; g < labeled.GetNumGroups(); ++g)
    {
      EXPECT_LE(std::fabs(labeled.GetSigmaAbsorption()[g] - expected[g]), 1.0e-15 * scale[g])
        << "group " << g;
      largest_crossing =
        std::max(largest_crossing, std::fabs(expected[g] - all_species[g]) / scale[g]);
    }
    // The species matter for this library: some group transfers to another species far above
    // the bound.
    EXPECT_GT(largest_crossing, 1.0e-6);

    // Without a particle order a standard library has no known species; its absorption counts
    // every transfer.
    if (not csda)
    {
      const auto unlabeled = MultiGroupXS::LoadFromCEPXS(CEPXSAsset(name), 0, csda, {});
      const auto& unknown = unlabeled.GetParticleTypes();
      EXPECT_EQ(unknown.size(), unlabeled.GetNumGroups());
      EXPECT_TRUE(std::all_of(unknown.begin(), unknown.end(), [](auto t) { return t == U; }));
      const auto plain = ReferenceAbsorption(unlabeled, {}, scale);
      for (unsigned int g = 0; g < unlabeled.GetNumGroups(); ++g)
        EXPECT_LE(std::fabs(unlabeled.GetSigmaAbsorption()[g] - plain[g]), 1.0e-15 * scale[g])
          << "group " << g;
    }
  }

  // A single-block CSDA library is labeled electron; one species, so every transfer counts.
  const auto single =
    MultiGroupXS::LoadFromCEPXS(CEPXSAsset("cepxs_synthetic_csda_3g.bxslib"), 0, true, {});
  EXPECT_EQ(single.GetParticleTypes(), (std::vector<ParticleType>(single.GetNumGroups(), E)));
  std::vector<double> scale;
  const auto plain = ReferenceAbsorption(single, {}, scale);
  for (unsigned int g = 0; g < single.GetNumGroups(); ++g)
    EXPECT_LE(std::fabs(single.GetSigmaAbsorption()[g] - plain[g]), 1.0e-15 * scale[g]);
}

TEST(ParticleTypesTest, ExportWritesParticleTypes)
{
  std::string exported;

  // H2 with the section: the species and every value come back bitwise.
  for (const auto& sigma_a : std::vector<std::vector<double>>{kH2SigmaA, {}})
  {
    SCOPED_TRACE(sigma_a.empty() ? "H2-noSA" : "H2-SA");
    const auto xs = LoadText(NativeText(kH2SigmaT, sigma_a, kH2Transfers, kNP));
    const auto reloaded = ExportAndLoad(xs, exported);
    EXPECT_TRUE(
      Contains(exported, "PARTICLE_TYPES_BEGIN\n0 neutron\n1 photon\nPARTICLE_TYPES_END\n"))
      << exported;
    EXPECT_EQ(reloaded.GetParticleTypes(), xs.GetParticleTypes());
    EXPECT_EQ(reloaded.GetSigmaTotal(), xs.GetSigmaTotal());
    EXPECT_EQ(reloaded.GetSigmaAbsorption(), kH2SigmaA);
    EXPECT_EQ(reloaded.GetTransferMatrix(0, false).rowI_values,
              xs.GetTransferMatrix(0, false).rowI_values);
    EXPECT_EQ(reloaded.GetTransferMatrix(0, false).rowI_indices,
              xs.GetTransferMatrix(0, false).rowI_indices);
  }

  // K4 with the section, with and without SIGMA_A: the species come back and every value within
  // 9.3e-16 relative.
  const auto near = [](const std::vector<double>& a, const std::vector<double>& b)
  {
    if (a.size() != b.size())
      return false;
    for (size_t i = 0; i < a.size(); ++i)
      if (not(std::fabs(a[i] - b[i]) <= 9.3e-16 * std::fabs(b[i])))
        return false;
    return true;
  };
  for (const auto& [label, text] : std::vector<std::pair<std::string, std::string>>{
         {"fuel-SA", NativeText(kFuelSigmaT, kFuelSigmaA, kFuelTransfers, kNNPP, kFuelFission)},
         {"fuel-noSA", NativeText(kFuelSigmaT, {}, kFuelTransfers, kNNPP, kFuelFission)},
         {"reflector-SA",
          NativeText(kReflectorSigmaT, kReflectorSigmaA, kReflectorTransfers, kNNPP)},
         {"reflector-noSA", NativeText(kReflectorSigmaT, {}, kReflectorTransfers, kNNPP)}})
  {
    SCOPED_TRACE(label);
    const auto xs = LoadText(text);
    const auto reloaded = ExportAndLoad(xs, exported);
    EXPECT_EQ(reloaded.GetParticleTypes(), (std::vector<ParticleType>{N, N, P, P}));
    EXPECT_TRUE(near(reloaded.GetSigmaTotal(), xs.GetSigmaTotal()));
    EXPECT_TRUE(near(reloaded.GetSigmaAbsorption(), xs.GetSigmaAbsorption()));
    EXPECT_TRUE(near(reloaded.GetNuSigmaF(), xs.GetNuSigmaF()));
    const auto& a = reloaded.GetTransferMatrix(0, false);
    const auto& b = xs.GetTransferMatrix(0, false);
    ASSERT_EQ(a.rowI_indices, b.rowI_indices);
    for (size_t row = 0; row < b.rowI_values.size(); ++row)
      EXPECT_TRUE(near(a.rowI_values[row], b.rowI_values[row])) << "row " << row;
  }

  // Without particle types no section is written.
  {
    const auto xs = LoadText(NativeText(kH2SigmaT, kH2SigmaA, kH2Transfers, {}));
    const auto reloaded = ExportAndLoad(xs, exported);
    EXPECT_FALSE(Contains(exported, "PARTICLE_TYPES")) << exported;
    EXPECT_TRUE(reloaded.GetParticleTypes().empty());
  }

  // CEPXS libraries. The inferred absorption of these is negative in some groups, which the native
  // format does not accept as explicit absorption, so the exporter leaves the SIGMA_A section out
  // and the reader infers the absorption again.
  const auto without_sigma_a = [](const MultiGroupXS& xs, const std::string& text)
  {
    const auto& sigma_a = xs.GetSigmaAbsorption();
    EXPECT_TRUE(std::any_of(sigma_a.begin(), sigma_a.end(), [](double v) { return v < 0.0; }));
    EXPECT_FALSE(Contains(text, "SIGMA_A_BEGIN"));
    return text;
  };

  // A library whose species are unknown: no section, since the format has no name for them; the
  // reloaded data are untyped.
  {
    const auto xs = MultiGroupXS::LoadFromCEPXS(
      CEPXSAsset("Cu_40ge_40gp_p15_CEPXS_standard.bxslib"), 0, false, {});
    ASSERT_EQ(xs.GetParticleTypes(), (std::vector<ParticleType>(80, U)));
    exported = ExportText(xs);
    EXPECT_FALSE(Contains(exported, "PARTICLE_TYPES")) << exported.substr(0, 400);
    EXPECT_TRUE(LoadText(without_sigma_a(xs, exported)).GetParticleTypes().empty());
  }

  // A labeled CEPXS library: electron and photon names are written and reloaded.
  {
    const auto xs = MultiGroupXS::LoadFromCEPXS(
      CEPXSAsset("Cu_40ge_40gp_p15_CEPXS_standard.bxslib"), 0, false, {"electron", "photon"});
    std::vector<ParticleType> expected(40, E);
    expected.resize(80, P);
    ASSERT_EQ(xs.GetParticleTypes(), expected);
    exported = ExportText(xs);
    EXPECT_TRUE(Contains(exported, "PARTICLE_TYPES_BEGIN\n0 electron\n"))
      << exported.substr(0, 400);
    EXPECT_TRUE(Contains(exported, "\n39 electron\n40 photon\n"));
    EXPECT_TRUE(Contains(exported, "\n79 photon\nPARTICLE_TYPES_END\n"));
    EXPECT_EQ(LoadText(without_sigma_a(xs, exported)).GetParticleTypes(), expected);
  }

  // A single-block CSDA library, labeled electron, with a non-negative absorption: reloaded as is,
  // with its species and absorption.
  {
    const auto xs =
      MultiGroupXS::LoadFromCEPXS(CEPXSAsset("cepxs_synthetic_csda_3g.bxslib"), 0, true, {});
    ASSERT_EQ(xs.GetParticleTypes(), (std::vector<ParticleType>(3, E)));
    const auto reloaded = ExportAndLoad(xs, exported);
    EXPECT_TRUE(Contains(exported,
                         "PARTICLE_TYPES_BEGIN\n0 electron\n1 electron\n2 electron\n"
                         "PARTICLE_TYPES_END\n"))
      << exported;
    EXPECT_EQ(reloaded.GetParticleTypes(), xs.GetParticleTypes());
  }
}

/// The native format accepts only a nonnegative SIGMA_A, so the exporter leaves an absorption with
/// a negative entry out and the reader infers it again from the file, with the particle types the
/// file holds. An absorption inferred that way exports and reloads bitwise, with and without
/// particle types (the typed one leaves the transfer to the photon group out). A combination of
/// two inferred absorptions exports and reloads within 1e-12 relative: its sums are rounded in
/// another order than the reader's, by 4e-16 relative here. A combination of an inferred and a
/// given absorption, whose inference from the combined data differs, is refused with
/// std::logic_error before the file is written, naming the group and both values.
TEST(ParticleTypesTest, ExportRefusesAnAbsorptionTheReaderWouldInferDifferently)
{
  std::string exported;
  // (1.0 - 2.0, 0.5 - 0.25), and typed the transfer 0 -> 1 is a photon production.
  const auto inferred = std::make_shared<MultiGroupXS>(
    LoadText(NativeText({1.0, 0.5}, {}, {{0, 0, 2.0}, {1, 1, 0.25}}, {})));
  const auto typed =
    LoadText(NativeText({1.0, 0.5}, {}, {{0, 0, 2.0}, {0, 1, 0.5}, {1, 1, 0.25}}, kNP));
  for (const auto* xs : std::vector<const MultiGroupXS*>{inferred.get(), &typed})
  {
    SCOPED_TRACE(xs == &typed ? "typed" : "untyped");
    ASSERT_EQ(xs->GetSigmaAbsorption(), (std::vector<double>{-1.0, 0.25}));
    const auto reloaded = ExportAndLoad(*xs, exported);
    EXPECT_FALSE(Contains(exported, "SIGMA_A_BEGIN")) << exported;
    EXPECT_EQ(reloaded.GetSigmaAbsorption(), xs->GetSigmaAbsorption());
    EXPECT_EQ(reloaded.GetParticleTypes(), xs->GetParticleTypes());
  }

  // Two inferred absorptions, 0.7 (0.7 - 1.7) + 0.7 (0.7 - 1.3) = -1.12, while the reader takes
  // 0.7 x 0.7 + 0.7 x 0.7 minus 0.7 x 1.7 + 0.7 x 1.3.
  {
    const auto first =
      std::make_shared<MultiGroupXS>(LoadText(NativeText({0.7}, {}, {{0, 0, 1.7}}, {})));
    const auto second =
      std::make_shared<MultiGroupXS>(LoadText(NativeText({0.7}, {}, {{0, 0, 1.3}}, {})));
    const auto mixture = MultiGroupXS::Combine({{first, 0.7}, {second, 0.7}});
    ASSERT_LT(mixture.GetSigmaAbsorption()[0], 0.0);
    std::string error;
    try
    {
      const auto reloaded = ExportAndLoad(mixture, exported);
      const double stored = mixture.GetSigmaAbsorption()[0];
      EXPECT_LE(std::fabs(reloaded.GetSigmaAbsorption()[0] - stored), 1.0e-12 * std::fabs(stored));
    }
    catch (const std::exception& err)
    {
      error = err.what();
    }
    EXPECT_EQ(error, "");
  }

  // An inferred absorption (-1.0, 0.25) and a given one (0.5, 0.25) with the transfers 0.25 and
  // 0.125, half each: the combined absorption is (-0.25, 0.25), but the reader would infer
  // 1.0 - (1.0 + 0.125) = -0.125 in group 0.
  const auto given = std::make_shared<MultiGroupXS>(
    LoadText(NativeText({1.0, 0.5}, {0.5, 0.25}, {{0, 0, 0.25}, {1, 1, 0.125}}, {})));
  const auto combined = MultiGroupXS::Combine({{inferred, 0.5}, {given, 0.5}});
  ASSERT_EQ(combined.GetSigmaAbsorption(), (std::vector<double>{-0.25, 0.25}));
  const auto path = FreshPath("opensn_species_export_refused", ".xs");
  const auto message =
    MessageOf<std::logic_error>([&] { combined.ExportToOpenSnXSFile(path.string()); });
  EXPECT_FALSE(std::filesystem::exists(path));
  std::error_code ignored;
  std::filesystem::remove(path, ignored);
  EXPECT_TRUE(Names(message, {"SIGMA_A", "group 0", "-0.125", "-0.25"})) << message;
  EXPECT_FALSE(Contains(message, "group 1")) << message;
}

TEST(ParticleTypesTest, CombineRefusesUntypedCrossingTransfers)
{
  const auto typed =
    std::make_shared<MultiGroupXS>(LoadText(NativeText(kH2SigmaT, kH2SigmaA, kH2Transfers, kNP)));
  const auto untyped =
    std::make_shared<MultiGroupXS>(LoadText(NativeText(kH2SigmaT, kH2SigmaA, kH2Transfers, {})));

  // An untyped input whose transfer 0 -> 1 crosses the combined species is refused, in either
  // order.
  // The error names the input, the two groups and their species.
  EXPECT_TRUE(Names(
    MessageOf<std::logic_error>([&] { MultiGroupXS::Combine({{typed, 0.5}, {untyped, 0.5}}); }),
    {"Cross section 1", "group 0", "group 1", "neutron", "photon"}));
  EXPECT_TRUE(Names(
    MessageOf<std::logic_error>([&] { MultiGroupXS::Combine({{untyped, 0.5}, {typed, 0.5}}); }),
    {"Cross section 0", "group 0", "group 1", "neutron", "photon"}));

  // An untyped input with same-species transfers only, or with the crossing written as an
  // explicit 0.0, combines; the result has the species of the typed input and the absorption
  // weighted as given.
  for (const double crossing : {0.0, -0.0})
  {
    const auto same = std::make_shared<MultiGroupXS>(LoadText(
      NativeText(kH2SigmaT, {0.25, 0.0625}, {{0, 0, 0.5}, {0, 1, crossing}, {1, 1, 0.02}}, {})));
    for (const auto& combination :
         std::vector<std::vector<std::pair<std::shared_ptr<MultiGroupXS>, double>>>{
           {{typed, 0.5}, {same, 0.5}}, {{same, 0.5}, {typed, 0.5}}})
    {
      MultiGroupXS combined;
      ASSERT_NO_THROW(combined = MultiGroupXS::Combine(combination));
      EXPECT_EQ(combined.GetParticleTypes(), (std::vector<ParticleType>{N, P}));
      EXPECT_EQ(combined.GetSigmaAbsorption(),
                (std::vector<double>{0.5 * 0.5 + 0.5 * 0.25, 0.5 * 0.08 + 0.5 * 0.0625}));
    }
  }
  const auto pure_absorber =
    std::make_shared<MultiGroupXS>(LoadText("NUM_GROUPS 2\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n0 1.0\n"
                                            "1 0.1\nSIGMA_T_END\n"));
  EXPECT_NO_THROW(MultiGroupXS::Combine({{typed, 0.5}, {pure_absorber, 0.5}}));

  // Typed with typed, and untyped with untyped, combine.
  EXPECT_NO_THROW(MultiGroupXS::Combine({{typed, 0.5}, {typed, 0.5}}));
  MultiGroupXS plain;
  ASSERT_NO_THROW(plain = MultiGroupXS::Combine({{untyped, 0.5}, {untyped, 0.5}}));
  EXPECT_TRUE(std::all_of(plain.GetParticleTypes().begin(),
                          plain.GetParticleTypes().end(),
                          [](auto t) { return t == U; }));

  // A library with unknown species is untyped: combined with the labeled library it is refused.
  const auto labeled = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromCEPXS(
    CEPXSAsset("Cu_40ge_40gp_p15_CEPXS_standard.bxslib"), 0, false, {"electron", "photon"}));
  const auto unknown = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromCEPXS(
    CEPXSAsset("Cu_40ge_40gp_p15_CEPXS_standard.bxslib"), 0, false, {}));
  const auto message =
    MessageOf<std::logic_error>([&] { MultiGroupXS::Combine({{labeled, 0.5}, {unknown, 0.5}}); });
  EXPECT_TRUE(Names(message, {"Cross section 1", "electron", "photon"}));
  EXPECT_FALSE(HasField(message, "Cross section 0")) << message;
  EXPECT_NO_THROW(MultiGroupXS::Combine({{labeled, 0.5}, {labeled, 0.5}}));
  EXPECT_NO_THROW(MultiGroupXS::Combine({{unknown, 0.5}, {unknown, 0.5}}));
}

namespace
{

/// The text of a native file with the given total cross sections, SIGMA_A = sigma_t / 2, no
/// transfer section, the species when not empty, and the given fission sections.
std::string
FissionText(const std::vector<double>& sigma_t,
            const std::vector<std::string>& species,
            const std::string& fission)
{
  std::ostringstream text;
  text << "NUM_GROUPS " << sigma_t.size() << "\nNUM_MOMENTS 1\n";
  if (not species.empty())
  {
    text << "PARTICLE_TYPES_BEGIN\n";
    for (size_t g = 0; g < species.size(); ++g)
      text << g << " " << species[g] << "\n";
    text << "PARTICLE_TYPES_END\n";
  }
  text << "SIGMA_T_BEGIN\n";
  for (size_t g = 0; g < sigma_t.size(); ++g)
    text << g << " " << sigma_t[g] << "\n";
  text << "SIGMA_T_END\nSIGMA_A_BEGIN\n";
  for (size_t g = 0; g < sigma_t.size(); ++g)
    text << g << " " << 0.5 * sigma_t[g] << "\n";
  text << "SIGMA_A_END\n" << fission;
  return text.str();
}

std::shared_ptr<MultiGroupXS>
LoadFission(const std::vector<double>& sigma_t,
            const std::vector<std::string>& species,
            const std::string& fission = "")
{
  return std::make_shared<MultiGroupXS>(LoadText(FissionText(sigma_t, species, fission)));
}

/// Fission in both groups of a two-group file.
const std::string kFissionBothGroups = "SIGMA_F_BEGIN\n0 0.125\n1 0.0625\nSIGMA_F_END\n"
                                       "NU_BEGIN\n0 2.5\n1 2.5\nNU_END\n"
                                       "CHI_BEGIN\n0 1.0\n1 0.0\nCHI_END\n";

/// Fission in group 0 only, with explicit zeros in group 1.
const std::string kFissionGroupZero = "SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\n"
                                      "NU_BEGIN\n0 2.5\n1 0.0\nNU_END\n"
                                      "CHI_BEGIN\n0 1.0\n1 0.0\nCHI_END\n";

/// Two precursors with prompt and delayed data in group 0; `spectra` is the CHI_DELAYED body.
std::string
DelayedFission(const std::string& spectra)
{
  return "NUM_PRECURSORS 2\n"
         "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.125\n1 1.0\nPRECURSOR_DECAY_CONSTANTS_END\n"
         "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 0.5\n1 0.5\nPRECURSOR_FRACTIONAL_YIELDS_END\n"
         "SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\n"
         "NU_PROMPT_BEGIN\n0 2.5\n1 0.0\nNU_PROMPT_END\n"
         "NU_DELAYED_BEGIN\n0 0.015625\n1 0.0\nNU_DELAYED_END\n"
         "CHI_PROMPT_BEGIN\n0 1.0\n1 0.0\nCHI_PROMPT_END\n"
         "CHI_DELAYED_BEGIN\n" +
         spectra + "CHI_DELAYED_END\n";
}

/**
 * Untyped two-group fission data that are nonzero in group 1 in one quantity of the fission
 * check only, or first in it, as (fission sections, the quantity and group or entry the check
 * names). The production matrix is [to group][from group]; given, it sets nu_sigma_f to its
 * column sums and no chi.
 */
const std::vector<std::pair<std::string, std::vector<std::string>>> kFissionInGroupOne = {
  {kFissionBothGroups, {"sigma_f", "group 1"}},
  {"SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\n"
   "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 0.3125\nGPRIME_G_VAL 0 1 1.5\n"
   "PRODUCTION_MATRIX_END\n",
   {"nu_sigma_f", "group 1"}},
  {"SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\nNU_BEGIN\n0 2.5\n1 0.0\nNU_END\n"
   "CHI_BEGIN\n0 0.75\n1 0.25\nCHI_END\n",
   {"chi", "group 1"}},
  {DelayedFission("G_PRECURSOR_VAL 0 0 1.0\nG_PRECURSOR_VAL 0 1 0.75\nG_PRECURSOR_VAL 1 1 0.25\n"),
   {"chi_delayed", "precursor 1", "group 1"}},
  {"SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\n"
   "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 0.3125\nGPRIME_G_VAL 1 0 0.0625\n"
   "PRODUCTION_MATRIX_END\n",
   {"production matrix", "(1, 0)"}},
};

} // namespace

TEST(ParticleTypesTest, FissionCheckSkipsUnknownAndUnlistedGroups)
{
  const std::vector<double> group_one = {0.0, 1.5};
  const std::vector<std::pair<std::string, const std::vector<double>*>> data = {
    {"nu_sigma_f", &group_one}};
  const std::vector<std::vector<double>> none;

  // Refused in a group of known species other than neutron.
  EXPECT_TRUE(
    Names(MessageOf<std::invalid_argument>(
            [&] { MultiGroupXS::CheckFissionParticleTypes({N, P}, data, "matrix", none); }),
          {"nu_sigma_f", "group 1", "photon"}));
  EXPECT_TRUE(
    Names(MessageOf<std::invalid_argument>(
            [&] { MultiGroupXS::CheckFissionParticleTypes({N, E}, data, "matrix", none); }),
          {"nu_sigma_f", "group 1", "electron"}));

  // Not checked: no particle types, a group of unknown species, a group beyond particle_types.
  EXPECT_NO_THROW(MultiGroupXS::CheckFissionParticleTypes({}, data, "matrix", none));
  EXPECT_NO_THROW(MultiGroupXS::CheckFissionParticleTypes({N, U}, data, "matrix", none));
  EXPECT_NO_THROW(MultiGroupXS::CheckFissionParticleTypes({N}, data, "matrix", none));

  // The matrix is checked in either index: to a photon group, and from one into a neutron group.
  EXPECT_TRUE(Names(
    MessageOf<std::invalid_argument>(
      [&]
      { MultiGroupXS::CheckFissionParticleTypes({N, P}, {}, "matrix", {{1.0, 0.0}, {0.5, 0.0}}); }),
    {"matrix", "(1, 0)"}));
  EXPECT_TRUE(Names(
    MessageOf<std::invalid_argument>(
      [&]
      { MultiGroupXS::CheckFissionParticleTypes({N, P}, {}, "matrix", {{1.0, 0.5}, {0.0, 0.0}}); }),
    {"matrix", "(0, 1)"}));
  for (const auto& types : std::vector<std::vector<ParticleType>>{{N, U}, {U, N}, {N}, {}})
  {
    SCOPED_TRACE(types.size());
    EXPECT_NO_THROW(
      MultiGroupXS::CheckFissionParticleTypes(types, {}, "matrix", {{1.0, 0.5}, {0.5, 0.25}}));
  }

  // The same through the fission data of an untyped material, under any particle types.
  const auto fissile = LoadFission({1.0, 0.5}, {}, kFissionBothGroups);
  EXPECT_TRUE(Names(MessageOf<std::invalid_argument>([&] { fissile->CheckFissionData({N, P}); }),
                    {"sigma_f", "group 1", "photon"}));
  EXPECT_NO_THROW(fissile->CheckFissionData({N, U}));
  EXPECT_NO_THROW(fissile->CheckFissionData({N}));
  EXPECT_NO_THROW(fissile->CheckFissionData({U, U}));
  EXPECT_NO_THROW(fissile->CheckFissionData({}));
}

TEST(ParticleTypesTest, CombineRefusesUntypedFissionOutsideNeutronGroups)
{
  // The one-group example: untyped fission data and a typed photon absorber combine into photon
  // data with fission, in either order.
  {
    const auto fissile = LoadFission(
      {1.0},
      {},
      "SIGMA_F_BEGIN\n0 0.1\nSIGMA_F_END\nNU_BEGIN\n0 2.0\nNU_END\nCHI_BEGIN\n0 1.0\nCHI_END\n");
    const auto photon = LoadFission({0.5}, {"photon"});
    const std::vector<std::string> fields = {"sigma_f", "group 0", "photon"};
    EXPECT_TRUE(Names(MessageOf<std::invalid_argument>(
                        [&] { MultiGroupXS::Combine({{fissile, 0.5}, {photon, 0.5}}); }),
                      fields));
    EXPECT_TRUE(Names(MessageOf<std::invalid_argument>(
                        [&] { MultiGroupXS::Combine({{photon, 0.5}, {fissile, 0.5}}); }),
                      fields));
  }

  // Each fission quantity in the photon group of the combination, with a typed absorber that has
  // no transfer matrices, in either order; with an untyped absorber the same data combine.
  const auto typed = LoadFission({1.0, 0.5}, kNP);
  const auto plain = LoadFission({1.0, 0.5}, {});
  ASSERT_TRUE(typed->GetTransferMatrices(false).empty());
  for (const auto& [fission, fields] : kFissionInGroupOne)
  {
    SCOPED_TRACE(fission);
    const auto untyped = LoadFission({1.0, 0.5}, {}, fission);
    ASSERT_TRUE(untyped->IsFissionable());
    ASSERT_TRUE(untyped->GetTransferMatrices(false).empty());
    for (const auto& combination :
         std::vector<std::vector<std::pair<std::shared_ptr<MultiGroupXS>, double>>>{
           {{typed, 0.5}, {untyped, 0.5}}, {{untyped, 0.5}, {typed, 0.5}}})
    {
      EXPECT_TRUE(Names(
        MessageOf<std::invalid_argument>([&] { MultiGroupXS::Combine(combination); }), fields));
    }
    MultiGroupXS combined;
    ASSERT_NO_THROW(combined = MultiGroupXS::Combine({{plain, 0.5}, {untyped, 0.5}}));
    EXPECT_TRUE(combined.GetParticleTypes().empty());
    EXPECT_TRUE(combined.IsFissionable());
  }

  // Any species other than neutron, with its article.
  {
    const auto electron = LoadFission({1.0, 0.5}, {"neutron", "electron"});
    const auto untyped = LoadFission({1.0, 0.5}, {}, kFissionBothGroups);
    EXPECT_TRUE(Names(MessageOf<std::invalid_argument>(
                        [&] { MultiGroupXS::Combine({{electron, 0.5}, {untyped, 0.5}}); }),
                      {"sigma_f", "group 1", "electron"}));
  }

  // A production entry from a photon group into neutron groups, with a zero column sum, so
  // nu_sigma_f and every other per-group quantity vanish in the photon group.
  {
    const auto nnp = LoadFission({1.0, 0.5, 0.25}, {"neutron", "neutron", "photon"});
    const auto untyped =
      LoadFission({1.0, 0.5, 0.25},
                  {},
                  "SIGMA_F_BEGIN\n0 0.125\n1 0.0\n2 0.0\nSIGMA_F_END\nPRODUCTION_MATRIX_BEGIN\n"
                  "GPRIME_G_VAL 0 0 0.3125\nGPRIME_G_VAL 0 2 0.5\nGPRIME_G_VAL 1 2 -0.5\n"
                  "PRODUCTION_MATRIX_END\n");
    ASSERT_EQ(untyped->GetNuSigmaF(), (std::vector<double>{0.3125, 0.0, 0.0}));
    EXPECT_TRUE(Names(MessageOf<std::invalid_argument>(
                        [&] { MultiGroupXS::Combine({{nnp, 0.5}, {untyped, 0.5}}); }),
                      {"production matrix", "(0, 2)"}));
  }
}

TEST(ParticleTypesTest, CombineKeepsUntypedFissionInNeutronGroups)
{
  const auto typed = LoadFission({1.0, 0.5}, kNP);
  const auto fissile = LoadFission({1.0, 0.5}, {}, kFissionGroupZero);

  // Untyped fission data in the neutron group only combine with typed data, in either order, into
  // typed fission data weighted by density (nu = 2.5, all values exact in binary).
  for (const auto& combination :
       std::vector<std::vector<std::pair<std::shared_ptr<MultiGroupXS>, double>>>{
         {{typed, 0.5}, {fissile, 0.5}}, {{fissile, 0.5}, {typed, 0.5}}})
  {
    MultiGroupXS combined;
    ASSERT_NO_THROW(combined = MultiGroupXS::Combine(combination));
    EXPECT_EQ(combined.GetParticleTypes(), (std::vector<ParticleType>{N, P}));
    ASSERT_TRUE(combined.IsFissionable());
    EXPECT_EQ(combined.GetSigmaFission(), (std::vector<double>{0.0625, 0.0}));
    EXPECT_EQ(combined.GetNuSigmaF(), (std::vector<double>{0.15625, 0.0}));
    EXPECT_EQ(combined.GetChi(), (std::vector<double>{1.0, 0.0}));
    EXPECT_EQ(combined.GetProductionMatrix(),
              (std::vector<std::vector<double>>{{0.15625, 0.0}, {0.0, 0.0}}));
  }

  // So do delayed data whose spectra vanish in the photon group, and typed fission data.
  {
    const auto delayed = LoadFission(
      {1.0, 0.5}, {}, DelayedFission("G_PRECURSOR_VAL 0 0 1.0\nG_PRECURSOR_VAL 0 1 1.0\n"));
    MultiGroupXS combined;
    ASSERT_NO_THROW(combined = MultiGroupXS::Combine({{typed, 0.5}, {delayed, 0.5}}));
    EXPECT_EQ(combined.GetParticleTypes(), (std::vector<ParticleType>{N, P}));
    EXPECT_EQ(combined.GetNumPrecursors(), 2U);
    const auto typed_fissile = LoadFission({1.0, 0.5}, kNP, kFissionGroupZero);
    EXPECT_NO_THROW(MultiGroupXS::Combine({{typed_fissile, 0.5}, {fissile, 0.5}}));
    EXPECT_NO_THROW(MultiGroupXS::Combine({{typed_fissile, 0.5}, {typed, 0.5}}));
  }

  // Untyped data with fission in both groups combine with untyped data as before.
  {
    const auto both = LoadFission({1.0, 0.5}, {}, kFissionBothGroups);
    const auto plain = LoadFission({1.0, 0.5}, {});
    MultiGroupXS combined;
    ASSERT_NO_THROW(combined = MultiGroupXS::Combine({{plain, 0.5}, {both, 0.5}}));
    EXPECT_TRUE(combined.GetParticleTypes().empty());
    EXPECT_EQ(combined.GetSigmaFission(), (std::vector<double>{0.0625, 0.03125}));
    EXPECT_EQ(combined.GetNuSigmaF(), (std::vector<double>{0.15625, 0.078125}));
    EXPECT_NO_THROW(MultiGroupXS::Combine({{both, 0.5}, {both, 0.5}}));
  }
}
