// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/utils/utils.h"
#include "framework/utils/error.h"
#include <fstream>
#include <cctype>
#include <clocale>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <set>
#include <sstream>
#ifdef __APPLE__
#include <xlocale.h>
#endif
#ifdef __linux__
#include <sched.h>
#endif

namespace opensn
{

std::string
StringLTrim(const std::string& s)
{
  size_t start = s.find_first_not_of(WHITESPACE);
  return (start == std::string::npos) ? "" : s.substr(start);
}

std::string
StringRTrim(const std::string& s)
{
  size_t end = s.find_last_not_of(WHITESPACE);
  return (end == std::string::npos) ? "" : s.substr(0, end + 1);
}

std::string
StringTrim(const std::string& s)
{
  return StringRTrim(StringLTrim(s));
}

bool
StartsWith(std::string_view s, std::string_view k)
{
  return s.size() >= k.size() && std::equal(k.begin(), k.end(), s.begin());
}

std::vector<std::string>
StringSplit(const std::string& input, const std::string& delim)
{
  constexpr size_t NPOS = std::string::npos;
  std::vector<std::string> output;

  std::string remainder = input;
  size_t first_scope = remainder.find_first_of(delim);

  while (first_scope != NPOS)
  {
    if (first_scope != 0)
      output.push_back(remainder.substr(0, first_scope));

    remainder = remainder.substr(first_scope + delim.size(), NPOS);
    first_scope = remainder.find_first_of(delim);
  }
  output.push_back(remainder);

  return output;
}

std::string
StringUpToFirstReverse(const std::string& input, const std::string& search_string)
{
  constexpr size_t NPOS = std::string::npos;
  std::string output = input;
  const size_t last_scope = input.find_last_of(search_string);
  if (last_scope != NPOS)
    output = input.substr(last_scope + search_string.size(), NPOS);

  return output;
}

std::string
LowerCase(const std::string& name)
{
  std::string lower(name);
  std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
  return lower;
}

std::string
UpperCase(const std::string& name)
{
  std::string upper(name);
  std::transform(upper.begin(), upper.end(), upper.begin(), ::toupper);
  return upper;
}

void
AssertReadableFile(const std::string& file_name)
{
  std::ifstream file(file_name.c_str(), std::ifstream::in);
  OpenSnLogicalErrorIf(file.fail(),
                       "Failed to open file \"" + file_name +
                         "\"."
                         "Either the file does not exist or you do not have read permissions.");

  file.close();
}

std::optional<std::size_t>
GetNumAvailableCores()
{
#ifdef __linux__
  cpu_set_t cpus;
  CPU_ZERO(&cpus);
  if (sched_getaffinity(0, sizeof(cpus), &cpus) != 0)
    return std::nullopt;
  // The hardware threads of one core have the same list of siblings.
  std::set<std::string> cores;
  for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu)
  {
    if (not CPU_ISSET(cpu, &cpus))
      continue;
    const auto id = std::to_string(cpu);
    std::ifstream file("/sys/devices/system/cpu/cpu" + id + "/topology/thread_siblings_list");
    std::string siblings;
    if (not std::getline(file, siblings))
      siblings = id;
    cores.insert(siblings);
  }
  return cores.size();
#else
  return std::nullopt;
#endif
}

bool
ReadDecimalNumber(std::istream& stream, double& value)
{
  stream >> std::ws;
  if (not stream.good())
  {
    stream.setstate(std::ios::failbit);
    return false;
  }

  // Take the longest prefix that has the form of a decimal number. The peek at the end of the
  // stream sets eofbit, as operator>> does.
  std::string text;
  const auto is_digit = [](const int c) { return std::isdigit(c) != 0; };
  const auto take = [&stream, &text]() { text.push_back(static_cast<char>(stream.get())); };
  int c = stream.peek();
  if (c == '+' or c == '-')
  {
    take();
    c = stream.peek();
  }
  bool mantissa_digit = false;
  for (; is_digit(c); c = stream.peek())
  {
    take();
    mantissa_digit = true;
  }
  if (c == '.')
  {
    take();
    for (c = stream.peek(); is_digit(c); c = stream.peek())
    {
      take();
      mantissa_digit = true;
    }
  }
  if (mantissa_digit and (c == 'e' or c == 'E'))
  {
    take();
    c = stream.peek();
    if (c == '+' or c == '-')
    {
      take();
      c = stream.peek();
    }
    for (; is_digit(c); c = stream.peek())
      take();
  }

  // Convert in the C locale, whatever locale the program has set, as operator>> does with the
  // classic locale of a stream. strtod_l rounds correctly, gives subnormal values or zero on
  // underflow, and gives an infinite value on overflow.
  static locale_t c_locale = newlocale(LC_ALL_MASK, "C", static_cast<locale_t>(nullptr));
  OpenSnLogicalErrorIf(c_locale == static_cast<locale_t>(nullptr),
                       "Failed to create the C locale for reading decimal numbers.");
  char* end = nullptr;
  const double converted = strtod_l(text.c_str(), &end, c_locale);
  if (text.empty() or end != text.c_str() + text.size() or std::isinf(converted))
  {
    stream.setstate(std::ios::failbit);
    return false;
  }
  value = converted;
  return true;
}

std::string
PrintIterationProgress(const size_t current_iteration,
                       const size_t total_num_iterations,
                       const unsigned int num_intvls)
{
  // Creating shorthand symbols for arguments
  const auto& i = current_iteration;
  const auto& I = num_intvls;
  const auto& N = total_num_iterations;

  // If on the first iteration then do nothing
  if (i == 0)
    return {};

  // Prepare an output stream
  std::stringstream output;
  output << std::fixed << std::setprecision(2) << std::setw(7);

  // If at the end, just print 100 and quit
  if ((i + 1) == N)
  {
    output << 100.0;
    return output.str();
  }

  const double dI = std::ceil(static_cast<double>(N) / I); // Interval size

  // std::modf is used to get the integral part
  // of a real value
  double x1 = 0.0;
  std::modf(static_cast<double>(i - 1) / dI, &x1);
  double x2 = 0.0;
  std::modf(static_cast<double>(i) / dI, &x2);

  if (static_cast<unsigned int>(x2) != static_cast<unsigned int>(x1))
  {
    output << x2 * (100.0 / I);
    return output.str();
  }

  return {};
}

std::vector<SubSetInfo>
MakeSubSets(size_t num_items, size_t desired_num_subsets)
{
  std::vector<SubSetInfo> ss_infos;
  const std::size_t div =
    std::floor(static_cast<double>(num_items) / static_cast<double>(desired_num_subsets));
  const std::size_t rem = num_items % desired_num_subsets;

  ss_infos.reserve(desired_num_subsets);
  for (size_t i = 0; i < desired_num_subsets; ++i)
    ss_infos.push_back({0, 0, div});
  for (size_t j = 0; j < rem; ++j)
    ss_infos[j].ss_size += 1;

  size_t check_sum = 0;
  for (size_t i = 0; i < desired_num_subsets; ++i)
  {
    ss_infos[i].ss_begin = check_sum;
    check_sum += ss_infos[i].ss_size;
    ss_infos[i].ss_end = check_sum - 1;
  }

  return ss_infos;
}

} // namespace opensn
