// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

/*
 * Radiant.jl writes multigroup cross-section libraries in the FMAC-M text format. The layout read
 * here is the one produced by Radiant's write_fmac_m:
 *
 *   https://github.com/CBienvenue/Radiant.jl
 *
 * Lines 1-6 hold the file identification and labels. Record II+1 holds 40 integers and Record II+2
 * holds the lengths of the Record III data blocks. Record III data blocks follow in increasing
 * index order, then pairs of integer and real records hold the Legendre moments of each
 * group-to-group transfer. Integers and reals are written six per line in 12-character fields.
 *
 * Record III+39 holds group-averaged restricted stopping powers. It is not part of standard
 * FMAC-M. Radiant writes it when a library is produced for the OpenSn continuous slowing-down
 * approximation, which also removes momentum transfer and the continuous slowing-down
 * contributions to energy and charge deposition. In that mode Radiant also writes reals with 17
 * significant digits in 25-character fields and stores that width as parameter 40 of Record II+1.
 * A zero parameter means the standard 12-character fields with six significant digits.
 */

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "framework/utils/utils.h"
#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{
namespace
{

constexpr std::size_t INTEGER_WIDTH = 12;
constexpr std::size_t STANDARD_REAL_WIDTH = 12;
constexpr std::size_t WIDE_REAL_WIDTH = 25;
constexpr std::size_t FIELDS_PER_LINE = 6;
constexpr int NUM_RECORD_II1_PARAMETERS = 40;

// Record III indices (1-based, as in the FMAC-M description).
constexpr int REC_TITLE = 1;
constexpr int REC_NUM_GROUPS = 2;
constexpr int REC_PARTICLE_NAMES = 3;
constexpr int REC_ENERGY_BOUNDS = 5;
constexpr int REC_TOTAL = 15;
constexpr int REC_BOUNDARY_STOPPING_POWER = 35;
constexpr int REC_MOMENTUM_TRANSFER = 36;
constexpr int REC_ENERGY_DEPOSITION = 37;
constexpr int REC_CHARGE_DEPOSITION = 38;
constexpr int REC_GROUP_STOPPING_POWER = 39;

class FMACMReader
{
public:
  explicit FMACMReader(const std::string& filename) : filename_(filename), in_(filename) {}

  bool IsOpen() const { return in_.is_open(); }

  /// Sets the width of the real fields that follow the header.
  void SetRealWidth(const std::size_t width) { real_width_ = width; }

  [[noreturn]] void Fail(const std::string& message) const
  {
    OpenSnRuntimeError("Radiant FMAC-M file \"" + filename_ + "\", line " +
                       std::to_string(line_number_) + ": " + message);
  }

  [[noreturn]] void
  FailField(const std::string& kind, const std::string& field, const std::string& what) const
  {
    Fail("Invalid " + kind + " \"" + field + "\" in " + what + ".");
  }

  /// Reports a defect of the library as a whole, which has no single line.
  [[noreturn]] void FailLibrary(const std::string& message) const
  {
    OpenSnRuntimeError("Radiant FMAC-M file \"" + filename_ + "\": " + message);
  }

  /// Reports a defect in the data of the requested material.
  [[noreturn]] void FailMaterial(const int material_id, const std::string& message) const
  {
    OpenSnRuntimeError("Radiant FMAC-M file \"" + filename_ + "\", material " +
                       std::to_string(material_id) + ": " + message);
  }

  /// Reads the next line. Returns false at the end of the file.
  bool NextLine(std::string& line)
  {
    if (not std::getline(in_, line))
      return false;
    ++line_number_;
    if (not line.empty() and line.back() == '\r')
      line.pop_back();
    return true;
  }

  std::string RequireLine(const std::string& what)
  {
    std::string line;
    if (not NextLine(line))
      Fail("Unexpected end of file while reading " + what + ".");
    return line;
  }

  /// Returns true when only blank lines remain.
  bool AtEnd()
  {
    while (in_.peek() != std::char_traits<char>::eof())
    {
      const auto pos = in_.tellg();
      std::string line;
      NextLine(line);
      if (not IsBlank(line))
      {
        in_.seekg(pos);
        --line_number_;
        return false;
      }
    }
    return true;
  }

  std::vector<long long> ReadIntegers(const std::size_t count, const std::string& what)
  {
    std::vector<long long> values;
    while (values.size() < count)
    {
      const auto line = RequireLine(what);
      for (const auto& field :
           SplitFields(line, std::min(FIELDS_PER_LINE, count - values.size()), INTEGER_WIDTH))
      {
        const auto token = Trim(field);
        errno = 0;
        char* end = nullptr;
        const long long value = std::strtoll(token.c_str(), &end, 10);
        if (token.empty() or *end != '\0' or errno == ERANGE)
          FailField("integer", field, what);
        values.push_back(value);
      }
    }
    return values;
  }

  std::vector<double> ReadReals(const std::size_t count, const std::string& what)
  {
    std::vector<double> values;
    while (values.size() < count)
    {
      const auto line = RequireLine(what);
      for (const auto& field :
           SplitFields(line, std::min(FIELDS_PER_LINE, count - values.size()), real_width_))
      {
        const auto token = Trim(field);
        char* end = nullptr;
        const double value = std::strtod(token.c_str(), &end);
        if (token.empty() or *end != '\0' or not std::isfinite(value))
          FailField("real", field, what);
        values.push_back(value);
      }
    }
    return values;
  }

private:
  static bool IsBlank(const std::string& line)
  {
    return std::all_of(
      line.begin(), line.end(), [](const unsigned char c) { return std::isspace(c) != 0; });
  }

  static std::string Trim(const std::string& field)
  {
    const auto first = field.find_first_not_of(' ');
    if (first == std::string::npos)
      return "";
    const auto last = field.find_last_not_of(' ');
    return field.substr(first, last - first + 1);
  }

  /// Splits a line into fixed-width fields. Negative reals fill their field, so adjacent fields
  /// need not be separated by spaces.
  std::vector<std::string>
  SplitFields(const std::string& line, const std::size_t num_fields, const std::size_t width) const
  {
    if (line.size() < num_fields * width or not IsBlank(line.substr(num_fields * width)))
      Fail("Expected " + std::to_string(num_fields) + " fields of " + std::to_string(width) +
           " characters.");
    std::vector<std::string> fields;
    fields.reserve(num_fields);
    for (std::size_t i = 0; i < num_fields; ++i)
      fields.push_back(line.substr(i * width, width));
    return fields;
  }

  std::string filename_;
  std::ifstream in_;
  std::size_t line_number_ = 0;
  std::size_t real_width_ = STANDARD_REAL_WIDTH;
};

ParticleType
ParseFMACMParticle(const std::string& name, const FMACMReader& reader)
{
  if (name == "GAMA")
    return ParticleType::PHOTON;
  if (name == "BETA")
    return ParticleType::ELECTRON;
  if (name == "POSITR")
    return ParticleType::POSITRON;
  reader.Fail("Unsupported particle \"" + name + "\". Expected GAMA, BETA, or POSITR.");
}

/// Converts a nonnegative header value to a size, rejecting values above the given limit.
std::size_t
ToSize(const long long value,
       const long long max_value,
       const std::string& what,
       const FMACMReader& reader)
{
  if (value < 0 or value > max_value)
    reader.Fail(what + " " + std::to_string(value) + " is outside [0, " +
                std::to_string(max_value) + "].");
  return static_cast<std::size_t>(value);
}

} // namespace

MultiGroupXS
MultiGroupXS::LoadFromRadiant(const std::string& filename, const int material_id)
{
  FMACMReader reader(filename);
  if (not reader.IsOpen())
    OpenSnRuntimeError("Unable to open Radiant FMAC-M file \"" + filename + "\".");
  log.Log() << "Reading Radiant FMAC-M cross-section file \"" << filename << "\"\n";

  // Lines 1-6: file identification, label, integer parameters, and character parameters.
  if (not reader.RequireLine("the file identification").starts_with("FMAC-M"))
    reader.Fail("The file does not start with \"FMAC-M\".");
  for (int i = 0; i < 5; ++i)
    reader.RequireLine("the file header");

  // Record II+1: integer parameters.
  const auto params = reader.ReadIntegers(NUM_RECORD_II1_PARAMETERS, "Record II+1");
  constexpr long long max_groups = 1000000;
  const auto num_groups = ToSize(params[0], max_groups, "The number of groups", reader);
  const auto num_particles = ToSize(params[1], 3, "The number of particles", reader);
  const auto num_materials = ToSize(params[14], 100000, "The number of materials", reader);
  const auto num_record_lengths = ToSize(params[16], 1000, "The Record II+2 length", reader);
  const auto num_moments = ToSize(params[19], 128, "The number of Legendre moments", reader);
  const auto real_width = ToSize(params[39], 1000, "The real field width", reader);
  if (real_width != 0 and real_width != WIDE_REAL_WIDTH)
    reader.Fail("Unsupported real field width " + std::to_string(real_width) + ".");
  reader.SetRealWidth(real_width == 0 ? STANDARD_REAL_WIDTH : WIDE_REAL_WIDTH);
  if (num_groups == 0 or num_particles == 0 or num_materials == 0 or num_moments == 0)
    reader.Fail("The numbers of groups, particles, materials, and Legendre moments must be "
                "positive.");
  if (num_record_lengths < REC_CHARGE_DEPOSITION)
    reader.Fail("Record II+2 must contain at least " + std::to_string(REC_CHARGE_DEPOSITION) +
                " lengths.");
  OpenSnInvalidArgumentIf(material_id < 0,
                          "Radiant FMAC-M file \"" + filename + "\": material_id (" +
                            std::to_string(material_id) + ") must not be negative.");
  const auto mat = static_cast<std::size_t>(material_id);
  OpenSnInvalidArgumentIf(mat >= num_materials,
                          "Radiant FMAC-M file \"" + filename + "\": material_id (" +
                            std::to_string(material_id) + ") is out of range for a library with " +
                            std::to_string(num_materials) + " materials.");

  // Record II+2: lengths of the Record III data blocks.
  constexpr long long max_record_length = 1LL << 40;
  std::vector<std::size_t> lengths;
  for (const auto length : reader.ReadIntegers(num_record_lengths, "Record II+2"))
    lengths.push_back(ToSize(length, max_record_length, "A Record III length", reader));
  const auto length_of = [&lengths](const int record)
  {
    const auto index = static_cast<std::size_t>(record);
    return index <= lengths.size() ? lengths[index - 1] : std::size_t{0};
  };

  const auto per_group = num_groups * num_materials;
  const auto per_bound = (num_groups + num_particles) * num_materials;
  const std::map<int, std::size_t> expected_lengths = {
    {REC_NUM_GROUPS, num_particles},
    {REC_PARTICLE_NAMES, num_particles},
    {REC_ENERGY_BOUNDS, num_groups + num_particles},
    {REC_TOTAL, per_group},
    {REC_BOUNDARY_STOPPING_POWER, per_bound},
    {REC_MOMENTUM_TRANSFER, per_group},
    {REC_ENERGY_DEPOSITION, per_group},
    {REC_CHARGE_DEPOSITION, per_group},
    {REC_GROUP_STOPPING_POWER, per_group}};
  for (std::size_t r = 0; r < lengths.size(); ++r)
  {
    const int record = static_cast<int>(r) + 1;
    const auto length = lengths[r];
    if (length == 0 or record == REC_TITLE)
      continue;
    const auto expected = expected_lengths.find(record);
    if (expected == expected_lengths.end())
      reader.Fail("Record III+" + std::to_string(record) + " is not supported.");
    if (length != expected->second)
      reader.Fail("Record III+" + std::to_string(record) + " has length " + std::to_string(length) +
                  " instead of " + std::to_string(expected->second) + ".");
  }
  for (const int record : {REC_NUM_GROUPS, REC_PARTICLE_NAMES, REC_ENERGY_BOUNDS, REC_TOTAL})
    if (length_of(record) == 0)
      reader.Fail("Required Record III+" + std::to_string(record) + " is missing.");

  // Record III data blocks.
  std::vector<std::size_t> particle_num_groups;
  std::vector<ParticleType> particles;
  std::map<int, std::vector<double>> real_records;
  for (std::size_t r = 0; r < lengths.size(); ++r)
  {
    const int record = static_cast<int>(r) + 1;
    const auto length = lengths[r];
    if (length == 0)
      continue;
    const auto what = "Record III+" + std::to_string(record);
    if (record == REC_TITLE)
      reader.RequireLine(what);
    else if (record == REC_NUM_GROUPS)
    {
      for (const auto n : reader.ReadIntegers(length, what))
        particle_num_groups.push_back(ToSize(n, max_groups, "A particle group count", reader));
    }
    else if (record == REC_PARTICLE_NAMES)
    {
      std::istringstream names(reader.RequireLine(what));
      std::string name;
      while (names >> name)
        particles.push_back(ParseFMACMParticle(name, reader));
      if (particles.size() != num_particles)
        reader.Fail("Expected " + std::to_string(num_particles) + " particle names.");
    }
    else
      real_records[record] = reader.ReadReals(length, what);
  }

  std::size_t group_sum = 0;
  for (const auto n : particle_num_groups)
  {
    if (n == 0)
      reader.FailLibrary("Each particle must have at least one group.");
    group_sum += n;
  }
  if (group_sum != num_groups)
    reader.FailLibrary("The particle group counts do not sum to the number of groups.");
  for (std::size_t i = 0; i < particles.size(); ++i)
    for (std::size_t j = i + 1; j < particles.size(); ++j)
      if (particles[i] == particles[j])
        reader.FailLibrary("Each particle may appear only once.");

  MultiGroupXS mgxs;
  mgxs.num_groups_ = static_cast<unsigned int>(num_groups);
  mgxs.scattering_order_ = static_cast<unsigned int>(num_moments - 1);
  mgxs.is_fissionable_ = false;
  mgxs.num_precursors_ = 0;

  // Record III+5 lists the upper bound of every group by particle, then the cutoff energy of each
  // particle in reverse particle order.
  const auto& bounds = real_records.at(REC_ENERGY_BOUNDS);
  mgxs.e_bounds_.assign(num_groups + 1, 0.0);
  mgxs.e_upper_bounds_.assign(num_groups, 0.0);
  mgxs.particle_types_.assign(num_groups, ParticleType::UNKNOWN);
  std::size_t offset = 0;
  for (std::size_t p = 0; p < num_particles; ++p)
  {
    const auto ng = particle_num_groups[p];
    const double cutoff = bounds[num_groups + num_particles - 1 - p];
    for (std::size_t g = 0; g < ng; ++g)
    {
      const double upper = bounds[offset + g];
      const double lower = g + 1 < ng ? bounds[offset + g + 1] : cutoff;
      if (lower < 0.0 or upper <= lower)
        reader.FailLibrary("The energy bounds of particle group " + std::to_string(offset + g) +
                           " are not strictly decreasing and nonnegative.");
      mgxs.e_upper_bounds_[offset + g] = upper;
      mgxs.e_bounds_[offset + g + 1] = lower;
      mgxs.particle_types_[offset + g] = particles[p];
    }
    offset += ng;
  }
  mgxs.e_bounds_[0] = mgxs.e_upper_bounds_[0];

  // Group-wise records list every group, with materials varying fastest.
  const auto material_values = [&](const int record)
  {
    const auto& values = real_records.at(record);
    std::vector<double> result(num_groups);
    for (std::size_t g = 0; g < num_groups; ++g)
      result[g] = values[g * num_materials + mat];
    return result;
  };
  const auto has_nonzero = [&](const int record)
  {
    const auto it = real_records.find(record);
    return it != real_records.end() and
           std::any_of(it->second.begin(), it->second.end(), [](double v) { return v != 0.0; });
  };

  mgxs.sigma_t_ = material_values(REC_TOTAL);
  if (not IsNonNegative(mgxs.sigma_t_))
    reader.FailMaterial(material_id, "The total cross section contains negative values.");

  if (has_nonzero(REC_MOMENTUM_TRANSFER))
    reader.FailLibrary("The library contains restricted momentum transfer, which OpenSn does not "
                       "support. Generate it with Radiant's Cross_Sections.set_opensn_csda(true).");

  if (real_records.count(REC_GROUP_STOPPING_POWER) != 0)
  {
    mgxs.stopping_power_ = material_values(REC_GROUP_STOPPING_POWER);
    for (std::size_t g = 0; g < num_groups; ++g)
    {
      const double s = mgxs.stopping_power_[g];
      if (s < 0.0)
        reader.FailMaterial(material_id,
                            "The stopping power of group " + std::to_string(g) + " is negative.");
      if (mgxs.particle_types_[g] == ParticleType::PHOTON and s > STOPPING_POWER_TOLERANCE)
        reader.FailMaterial(material_id,
                            "Photon group " + std::to_string(g) + " has a nonzero stopping power.");
    }
  }
  else if (has_nonzero(REC_BOUNDARY_STOPPING_POWER))
    reader.FailLibrary(
      "The library has stopping powers but no group-averaged stopping powers "
      "(Record III+39), and its deposition data include continuous slowing-down "
      "contributions. Generate it with Radiant's Cross_Sections.set_opensn_csda(true).");

  if (real_records.count(REC_ENERGY_DEPOSITION) != 0)
    mgxs.energy_deposition_ = material_values(REC_ENERGY_DEPOSITION);
  if (real_records.count(REC_CHARGE_DEPOSITION) != 0)
    mgxs.custom_xs_["charge_deposition"] = material_values(REC_CHARGE_DEPOSITION);

  // Transfer records: an integer record (source group, destination group, one entry per
  // material, total count) followed by the Legendre moments of every material. A material entry
  // is 0 for no transfer, with one placeholder real, or -(number of moments).
  mgxs.transfer_matrices_.assign(num_moments, SparseMatrix(num_groups, num_groups));
  std::set<std::pair<std::size_t, std::size_t>> seen_transfers;
  while (not reader.AtEnd())
  {
    const auto header = reader.ReadIntegers(3 + num_materials, "a transfer record");
    // Groups are 1-based in the file.
    const auto from = ToSize(header[0], max_groups, "A transfer source group", reader);
    const auto to = ToSize(header[1], max_groups, "A transfer destination group", reader);
    if (from == 0 or to == 0 or from > num_groups or to > num_groups)
      reader.Fail("Transfer group indices are out of range.");
    const auto g_from = from - 1;
    const auto g_to = to - 1;
    if (not seen_transfers.emplace(g_from, g_to).second)
      reader.Fail("Duplicate transfer record from group " + std::to_string(g_from) + " to group " +
                  std::to_string(g_to) + ".");

    std::size_t total = 0;
    std::size_t mat_offset = 0;
    std::size_t mat_count = 0;
    for (std::size_t n = 0; n < num_materials; ++n)
    {
      const auto code = header[2 + n];
      std::size_t count = 1;
      if (code != 0)
      {
        // Check the range before negating so that the most negative value cannot overflow.
        if (code > 0 or code < -static_cast<long long>(num_moments))
          reader.Fail("Transfer moment count " + std::to_string(code) + " is outside [-" +
                      std::to_string(num_moments) + ", 0].");
        count = static_cast<std::size_t>(-code);
      }
      if (n == mat)
      {
        mat_offset = total;
        mat_count = code == 0 ? 0 : count;
      }
      total += count;
    }
    if (total != ToSize(header[2 + num_materials], max_record_length, "A transfer length", reader))
      reader.Fail("The transfer record length does not match its material entries.");

    const auto moments = reader.ReadReals(total, "transfer moments");
    for (std::size_t ell = 0; ell < mat_count; ++ell)
      if (moments[mat_offset + ell] != 0.0)
        mgxs.transfer_matrices_[ell].Insert(g_to, g_from, moments[mat_offset + ell]);
  }

  mgxs.ComputeAbsorption();
  mgxs.ComputeDiffusionParameters();
  return mgxs;
}

} // namespace opensn
