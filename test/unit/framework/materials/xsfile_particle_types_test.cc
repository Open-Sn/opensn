// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/xsfile.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <cctype>
#include <chrono>
#include <exception>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

/// Writes the text to a fresh cross-section file of this rank and returns its path.
std::string
WriteXSFile(const std::string& stem, const std::string& text)
{
  static int counter = 0;
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    (stem + "_r" + std::to_string(mpi_comm.rank()) + "_" + std::to_string(now) +
                     "_" + std::to_string(counter++) + ".xs");
  std::ofstream out(path);
  out << text;
  out.close();
  return path.string();
}

/// Reads the file with XSFile and returns the message of the logic error it raises, or the empty
/// string when it reads without error. The path of the file read is stored in `path_read`.
std::string
ReadError(const std::string& text, std::string* path_read = nullptr)
{
  const auto path = WriteXSFile("opensn_xsfile_ptypes_read", text);
  if (path_read)
    *path_read = path;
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

/// Loads the file with LoadFromOpenSn. Throws what the loader throws.
MultiGroupXS
Load(const std::string& text)
{
  const auto path = WriteXSFile("opensn_xsfile_ptypes_load", text);
  try
  {
    auto xs = MultiGroupXS::LoadFromOpenSn(path);
    std::filesystem::remove(path);
    return xs;
  }
  catch (...)
  {
    std::filesystem::remove(path);
    throw;
  }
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

bool
Contains(const std::string& text, const std::string& part)
{
  return text.find(part) != std::string::npos;
}

/// True when `text` holds `field` with no letter, digit or underscore just before or after it, so
/// that "SIGMA_F" is not found in "NU_SIGMA_F" nor "group 1" in "group 10".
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

/// Succeeds when the message names every diagnostic field (a quantity, a group, a species). The
/// wording around them is not checked.
testing::AssertionResult
Names(const std::string& message, const std::vector<std::string>& fields)
{
  for (const auto& field : fields)
    if (not HasField(message, field))
      return testing::AssertionFailure()
             << "\"" << field << "\" is not named in \"" << message << "\"";
  return testing::AssertionSuccess();
}

/// True when the message names the file, quoted, exactly once.
bool
NamesTheFile(const std::string& message, const std::string& path)
{
  const auto quoted = Cat("\"", path, "\"");
  const auto first = message.find(quoted);
  return first != std::string::npos and message.find(quoted, first + 1) == std::string::npos;
}

/// Reads the file with XSFile and returns the message of the logic error it raises after checking
/// that the message names the file.
std::string
RefusalNamingTheFile(const std::string& text)
{
  std::string path;
  const auto message = ReadError(text, &path);
  EXPECT_TRUE(NamesTheFile(message, path)) << "path " << path << "\nmessage " << message;
  return message;
}

} // namespace

TEST(XSFileParticleTypesTest, ExistingParticleTypesKeepTheirValues)
{
  // NEUTRON is appended, so the values of the CEPXS species are unchanged.
  EXPECT_EQ(static_cast<int>(ParticleType::UNKNOWN), 0);
  EXPECT_EQ(static_cast<int>(ParticleType::PHOTON), 1);
  EXPECT_EQ(static_cast<int>(ParticleType::ELECTRON), 2);
  EXPECT_EQ(static_cast<int>(ParticleType::POSITRON), 3);
  EXPECT_EQ(static_cast<int>(ParticleType::NEUTRON), 4);
}

TEST(XSFileParticleTypesTest, ReadsTheSection)
{
  const std::string with = kFourGroupHeader + kFourGroupTypes + kFourGroupAbsorption;
  const std::string without = kFourGroupHeader + kFourGroupAbsorption;

  const auto path = WriteXSFile("opensn_xsfile_ptypes_section", with);
  XSFile xsf(path);
  xsf.Read();
  std::filesystem::remove(path);
  EXPECT_EQ(xsf.particle_types_, kFourGroupExpected);

  const auto xs = Load(with);
  EXPECT_EQ(xs.GetParticleTypes(), kFourGroupExpected);

  // The section adds the species and changes no other data.
  const auto plain = Load(without);
  EXPECT_TRUE(plain.GetParticleTypes().empty());
  EXPECT_EQ(xs.GetNumGroups(), plain.GetNumGroups());
  EXPECT_EQ(xs.GetSigmaTotal(), plain.GetSigmaTotal());
  EXPECT_EQ(xs.GetSigmaAbsorption(), plain.GetSigmaAbsorption());
  EXPECT_EQ(xs.IsFissionable(), plain.IsFissionable());
  EXPECT_EQ(xs.GetTransferMatrices().size(), plain.GetTransferMatrices().size());
}

TEST(XSFileParticleTypesTest, FileWithoutTheSectionHasNoParticleTypes)
{
  const auto path =
    WriteXSFile("opensn_xsfile_ptypes_none", kFourGroupHeader + kFourGroupAbsorption);
  XSFile xsf(path);
  xsf.Read();
  std::filesystem::remove(path);
  EXPECT_TRUE(xsf.particle_types_.empty());
}

TEST(XSFileParticleTypesTest, RefusesMalformedSections)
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
    EXPECT_THROW(Load(text), std::logic_error);
  }

  // A second section is refused even when both are valid and equal.
  const auto twice = kFourGroupHeader + kFourGroupTypes + kFourGroupAbsorption + kFourGroupTypes;
  const auto message = RefusalNamingTheFile(twice);
  EXPECT_TRUE(Contains(message, "Duplicate section \"PARTICLE_TYPES_BEGIN\"")) << message;
  EXPECT_THROW(Load(twice), std::logic_error);

  // The section needs NUM_GROUPS first and must be closed.
  EXPECT_FALSE(ReadError(kFourGroupTypes + kFourGroupHeader + kFourGroupAbsorption).empty());
  EXPECT_FALSE(ReadError(kFourGroupHeader + kFourGroupAbsorption +
                         "PARTICLE_TYPES_BEGIN\n0 neutron\n1 neutron\n2 photon\n3 photon\n")
                 .empty());
}

TEST(XSFileParticleTypesTest, CombineMergesNeutronsLikeOtherSpecies)
{
  const auto np = std::make_shared<MultiGroupXS>(Load(kTwoGroupBase + kNPTypes));
  const auto pp = std::make_shared<MultiGroupXS>(
    Load(kTwoGroupBase + Section("PARTICLE_TYPES", {"0 photon", "1 photon"})));
  const auto nn = std::make_shared<MultiGroupXS>(
    Load(kTwoGroupBase + Section("PARTICLE_TYPES", {"0 neutron", "1 neutron"})));
  const auto none = std::make_shared<MultiGroupXS>(Load(kTwoGroupBase));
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

TEST(XSFileParticleTypesTest, CrossingTransfersAreLeftOutOfTheAbsorption)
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
    const auto typed = Load(header2 + kNNPPTypes + kCrossingTransfers);
    EXPECT_EQ(typed.GetParticleTypes(), nnpp);
    // Group 0 keeps 0 -> 0 and 0 -> 1 (0.625) and leaves out 0 -> 2 and 0 -> 3; group 1 keeps
    // 1 -> 1 (1.5) and leaves out 1 -> 2 and 1 -> 3; the photon groups transfer only to photons.
    EXPECT_EQ(typed.GetSigmaAbsorption(), (std::vector<double>{0.375, 0.5, 0.3125, 0.125}));
    // Without the section every transfer counts.
    const auto plain = Load(header2 + kCrossingTransfers);
    EXPECT_EQ(plain.GetSigmaAbsorption(), (std::vector<double>{0.28125, 0.125, 0.3125, 0.125}));
    // The section order in the file does not matter.
    const auto later = Load(header2 + kCrossingTransfers + kNNPPTypes);
    EXPECT_EQ(later.GetSigmaAbsorption(), typed.GetSigmaAbsorption());
  }

  // Only moment 0 counts: when only moment 1 crosses species, the absorption is that of the file
  // without the section.
  {
    const auto typed = Load(header2 + kMomentOneCrossing + kNNPPTypes);
    const auto plain = Load(header2 + kMomentOneCrossing);
    EXPECT_EQ(typed.GetSigmaAbsorption(), (std::vector<double>{0.375, 0.5, 0.3125, 0.125}));
    EXPECT_EQ(typed.GetSigmaAbsorption(), plain.GetSigmaAbsorption());
  }

  // A photon-to-neutron transfer is left out of the photon group's absorption.
  {
    const std::string reverse = "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.5\n"
                                "M_GFROM_GTO_VAL 0 3 1 0.0625\nTRANSFER_MOMENTS_END\n";
    EXPECT_EQ(Load(header2 + kNNPPTypes + reverse).GetSigmaAbsorption(),
              (std::vector<double>{0.5, 2.0, 0.5, 0.25}));
    EXPECT_EQ(Load(header2 + reverse).GetSigmaAbsorption(),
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
    EXPECT_EQ(Load(header2 + kNNPPTypes + negative).GetSigmaAbsorption(),
              (std::vector<double>{0.5, 2.0, 0.4375, 0.25}));
    EXPECT_EQ(Load(header2 + negative).GetSigmaAbsorption(),
              (std::vector<double>{0.5625, 2.0, 0.4375, 0.25}));
  }

  // An explicit SIGMA_A is kept as given, whatever the transfers.
  {
    const auto xs = Load(header2 + kNNPPTypes + kCrossingTransfers + kFourGroupAbsorption);
    EXPECT_EQ(xs.GetSigmaAbsorption(), (std::vector<double>{0.5, 1.0, 0.25, 0.125}));
    EXPECT_EQ(xs.GetParticleTypes(), nnpp);
    const auto xs1 = Load(header2 + kMomentOneCrossing + kFourGroupAbsorption + kNNPPTypes);
    EXPECT_EQ(xs1.GetSigmaAbsorption(), (std::vector<double>{0.5, 1.0, 0.25, 0.125}));
  }
}

TEST(XSFileParticleTypesTest, CrossingTransferValuesDoNotChangeTheTypedAbsorption)
{
  // With the section the absorption does not depend on the transfers between species: written as
  // 0.0, tiny, or large, they give the same absorption. Without the section a moment-0 crossing
  // counts as absorption and a moment-1 one does not.
  const auto header2 = std::string("NUM_GROUPS 4\nNUM_MOMENTS 2\n") +
                       "SIGMA_T_BEGIN\n0 1.0\n1 2.0\n2 0.5\n3 0.25\nSIGMA_T_END\n";
  // The entries (0, 0, 2), (0, 1, 3) and (1, 3, 1) cross species, in (moment, from, to) order.
  const auto transfers =
    [](const std::string& v002, const std::string& v013, const std::string& v131)
  {
    return "TRANSFER_MOMENTS_BEGIN\n"
           "M_GFROM_GTO_VAL 0 0 0 0.5\n"
           "M_GFROM_GTO_VAL 0 0 2 " +
           v002 +
           "\n"
           "M_GFROM_GTO_VAL 0 0 1 0.125\n"
           "M_GFROM_GTO_VAL 0 1 1 1.5\n"
           "M_GFROM_GTO_VAL 0 1 3 " +
           v013 +
           "\n"
           "M_GFROM_GTO_VAL 0 2 3 0.0625\n"
           "M_GFROM_GTO_VAL 1 2 2 0.0625\n"
           "M_GFROM_GTO_VAL 1 3 1 " +
           v131 + "\nTRANSFER_MOMENTS_END\n";
  };
  const std::vector<ParticleType> nnpp = {
    ParticleType::NEUTRON, ParticleType::NEUTRON, ParticleType::PHOTON, ParticleType::PHOTON};
  const std::vector<double> same_species = {0.375, 0.5, 0.4375, 0.25};

  // (transfers, absorption without the section)
  const std::vector<std::pair<std::string, std::vector<double>>> cases = {
    {transfers("0.0", "0.0", "0.0"), same_species},
    {transfers("1.0e-300", "0.0", "0.0"), same_species},
    {transfers("0.0", "0.125", "0.0"), {0.375, 0.375, 0.4375, 0.25}},
    {transfers("0.0", "0.0", "0.0625"), same_species},
    {transfers("0.25", "0.25", "0.5"), {0.125, 0.25, 0.4375, 0.25}},
  };
  for (const auto& [data, plain_absorption] : cases)
  {
    SCOPED_TRACE(data);
    const auto typed_text = std::string(header2).append(kNNPPTypes).append(data);
    const auto message = ReadError(typed_text);
    ASSERT_TRUE(message.empty()) << message;
    const auto typed = Load(typed_text);
    EXPECT_EQ(typed.GetParticleTypes(), nnpp);
    EXPECT_EQ(typed.GetSigmaAbsorption(), same_species);
    EXPECT_EQ(Load(header2 + data).GetSigmaAbsorption(), plain_absorption);
  }
}

TEST(XSFileParticleTypesTest, WithoutTheSectionAbsorptionIsInferredAsBefore)
{
  // The same data without the section load as before: the absorption is sigma_t minus the
  // outgoing moment-0 transfers (exact in binary here), with the same warning.
  const auto header2 = std::string("NUM_GROUPS 4\nNUM_MOMENTS 2\n") +
                       "SIGMA_T_BEGIN\n0 1.0\n1 2.0\n2 0.5\n3 0.25\nSIGMA_T_END\n";
  const std::vector<double> inferred = {0.28125, 0.125, 0.3125, 0.125};

  testing::internal::CaptureStdout();
  MultiGroupXS xs;
  std::string error;
  try
  {
    xs = Load(header2 + kCrossingTransfers);
  }
  catch (const std::exception& err)
  {
    error = err.what();
  }
  const auto output = testing::internal::GetCapturedStdout();
  ASSERT_TRUE(error.empty()) << error;
  EXPECT_EQ(xs.GetSigmaAbsorption(), inferred);
  EXPECT_TRUE(xs.GetParticleTypes().empty());
  if (mpi_comm.rank() == 0)
  {
    EXPECT_TRUE(Contains(output, "Estimating absorption from the transfer matrices")) << output;
  }

  const auto xs1 = Load(header2 + kMomentOneCrossing);
  const std::vector<double> inferred1 = {0.375, 0.5, 0.3125, 0.125};
  EXPECT_EQ(xs1.GetSigmaAbsorption(), inferred1);

  // With the section and no crossing transfer the absorption is inferred the same way.
  const std::string no_cross = "TRANSFER_MOMENTS_BEGIN\n"
                               "M_GFROM_GTO_VAL 0 0 0 0.5\n"
                               "M_GFROM_GTO_VAL 0 0 1 0.125\n"
                               "M_GFROM_GTO_VAL 0 1 1 1.5\n"
                               "M_GFROM_GTO_VAL 0 2 3 0.0625\n"
                               "M_GFROM_GTO_VAL 1 2 2 0.0625\n"
                               "TRANSFER_MOMENTS_END\n";
  const auto typed = Load(header2 + kNNPPTypes + no_cross);
  const auto plain = Load(header2 + no_cross);
  const std::vector<double> inferred2 = {0.375, 0.5, 0.4375, 0.25};
  EXPECT_EQ(plain.GetSigmaAbsorption(), inferred2);
  EXPECT_EQ(typed.GetSigmaAbsorption(), inferred2);
}

TEST(XSFileParticleTypesTest, FissionDataMustVanishOutsideNeutronGroups)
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
    EXPECT_THROW(Load(Cat(kTwoGroupBase, data, kNPTypes)), std::logic_error);

    // The same data without the section load as before.
    EXPECT_TRUE(ReadError(Cat(kTwoGroupBase, data)).empty());
    EXPECT_NO_THROW(Load(Cat(kTwoGroupBase, data)));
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
  const auto fissile = Load(kTwoGroupBase + kNPTypes + sigma_f + Section("NU", {"0 2.5", "1 0.0"}) +
                            Section("CHI", {"0 1.0", "1 0.0"}));
  EXPECT_TRUE(fissile.IsFissionable());
  const std::vector<ParticleType> expected_np = {ParticleType::NEUTRON, ParticleType::PHOTON};
  EXPECT_EQ(fissile.GetParticleTypes(), expected_np);
  const auto plain = Load(kTwoGroupBase + sigma_f + Section("NU", {"0 2.5", "1 0.0"}) +
                          Section("CHI", {"0 1.0", "1 0.0"}));
  EXPECT_EQ(fissile.GetNuSigmaF(), plain.GetNuSigmaF());
  EXPECT_EQ(fissile.GetProductionMatrix(), plain.GetProductionMatrix());
}

TEST(XSFileParticleTypesTest, ElectronGroupsWithoutStoppingPowerLeaveCSDAOff)
{
  // Declaring electron groups in a native file imports no stopping power.
  const auto xs = Load(kTwoGroupBase + Section("PARTICLE_TYPES", {"0 photon", "1 electron"}) +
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

TEST(XSFileParticleTypesTest, ReadsWithEnergyDepositionInEitherOrder)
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
  const auto plain = Load(kFourGroupHeader + kFourGroupAbsorption);
  for (const auto& [label, text] : files)
  {
    SCOPED_TRACE(label);
    const auto path = WriteXSFile("opensn_xsfile_ptypes_ed", text);
    XSFile xsf(path);
    xsf.Read();
    std::filesystem::remove(path);
    EXPECT_EQ(xsf.particle_types_, kFourGroupExpected);
    EXPECT_EQ(xsf.energy_deposition_, expected_ed);

    const auto xs = Load(text);
    EXPECT_EQ(xs.GetParticleTypes(), kFourGroupExpected);
    EXPECT_EQ(xs.GetEnergyDeposition(), expected_ed);
    const auto* by_name = xs.GetByName("energy_deposition");
    ASSERT_NE(by_name, nullptr);
    EXPECT_EQ(*by_name, expected_ed);
    EXPECT_EQ(xs.GetSigmaTotal(), plain.GetSigmaTotal());
    EXPECT_EQ(xs.GetSigmaAbsorption(), plain.GetSigmaAbsorption());
  }

  // Each section alone gives the same data and leaves the other empty.
  const auto types_only = Load(kFourGroupHeader + kFourGroupTypes + kFourGroupAbsorption);
  EXPECT_EQ(types_only.GetParticleTypes(), kFourGroupExpected);
  EXPECT_TRUE(types_only.GetEnergyDeposition().empty());
  const auto ed_only = Load(kFourGroupHeader + deposition + kFourGroupAbsorption);
  EXPECT_EQ(ed_only.GetEnergyDeposition(), expected_ed);
  EXPECT_TRUE(ed_only.GetParticleTypes().empty());

  // Combine keeps the species and weights the energy deposition by density; Scale multiplies the
  // energy deposition and leaves the species.
  const auto a = std::make_shared<MultiGroupXS>(Load(files[0].second));
  const auto b = std::make_shared<MultiGroupXS>(
    Load(Cat(kFourGroupHeader,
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

TEST(XSFileParticleTypesTest, DelayedNeutronDataInNeutronGroupsLoad)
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
  const auto typed = Load(header2 + kNNPPTypes + body);
  const auto plain = Load(header2 + body);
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

TEST(XSFileParticleTypesTest, NeutronOnlyProductionMatrixLoads)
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
  const auto typed = Load(header2 + kNNPPTypes + body);
  const auto plain = Load(header2 + body);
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
