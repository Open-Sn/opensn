// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/byte_array.h"
#include "framework/data_types/ndarray.h"
#include <cstddef>
#include <optional>
#include <string>
#include <vector>
#include <algorithm>
#include <fstream>
#include <cstdint>

#define OpenSnJoinWordsA(x, y) x##y
/**
 * Small utility macro for joining two words.
 *
 * This will expand `x` and `y` into `xy` respecting the value of `y`.
 * For example: `OpenSnJoinWords(var, __COUNTER__)` will be expanded into `var1` (assuming the value
 * of `__COUNTER__` is `1`.
 */
#define OpenSnJoinWords(x, y) OpenSnJoinWordsA(x, y)

/// Miscellaneous utilities. These utilities should have no dependencies.
namespace opensn
{
/**
 * Print the percentage completed based on the given interval.
 *
 * The function divides 100% into `num_intvls` intervals. If an
 * iteration passes an interval boundary then that interval percentage
 * will be printed.
 *
 * Specifying 10 intervals will print after each 10% is completed.
 * Specifying 4 intervals will print after each 25% is completed.
 */
std::string PrintIterationProgress(size_t current_iteration,
                                   size_t total_num_iterations,
                                   unsigned int num_intvls = 10);

const std::string WHITESPACE = " \n\r\t\f\v";

/// Trims whitespace from the front of a string.
std::string StringLTrim(const std::string& s);

/// Trims whitespace from the back of a string.
std::string StringRTrim(const std::string& s);

/// Trims whitespace from the front and back of a string.
std::string StringTrim(const std::string& s);

/// Verifies a string starts with a specified string k
bool StartsWith(std::string_view s, std::string_view k);

/// Splits a string using the given delimiter. Consecutive delimitersare treated as one.
std::vector<std::string> StringSplit(const std::string& input, const std::string& delim = " ");

/// The string portion, from the rear of the input string, up to encountering the search_string.
std::string StringUpToFirstReverse(const std::string& input, const std::string& search_string);

std::string LowerCase(const std::string& name);

std::string UpperCase(const std::string& name);

void AssertReadableFile(const std::string& file_name);

/**
 * Return the number of cores that the calling thread may run on.
 *
 * Hardware threads of the same core count once. A batch system or MPI launcher that binds a rank
 * to some cores limits the count to those cores.
 *
 * \return Number of cores, or no value if the operating system does not report it. Only Linux
 * reports it.
 */
std::optional<std::size_t> GetNumAvailableCores();

/**
 * Reads a decimal floating-point number from a stream, with the same result on every platform.
 *
 * Reading a double with operator>> gives different results with different C++ standard
 * libraries. libc++ (macOS) also takes hexadecimal digits, so "0.01abc" fails and "0x1p3" reads
 * as 8, and it refuses subnormal values such as 1e-310. libstdc++ (Linux) reads "0.01abc" as 0.01
 * and "0x1p3" as 0, leaving the rest in the stream, and reads subnormal values. This function
 * reads as libstdc++ does, on every platform.
 *
 * It skips leading whitespace and takes the longest prefix of the form
 * [+-] digits [. digits] [(e|E) [+-] digits], with an exponent only after a mantissa digit. The
 * value is the correctly rounded conversion of that prefix in the C locale. A value that
 * underflows reads as a subnormal value or zero. The function returns false and sets failbit
 * when the prefix is not a number or the value overflows, and then leaves value unchanged. The
 * prefix is consumed either way.
 */
bool ReadDecimalNumber(std::istream& stream, double& value);

template <typename T, typename B>
bool
VectorListHas(const std::vector<T>& list, const B& val)
{
  return std::find(list.begin(), list.end(), val) != list.end();
}

struct SubSetInfo
{
  size_t ss_begin;
  size_t ss_end;
  size_t ss_size;
};

/**
 * Subdivides a number of items (X) into a desired number of sub sets (Y). The
 * remainder of X/Y, i.e. r=X/Y obeys the indentity r < Y. These items will be
 * distributed to the first Y sub-sets. Example:
 * MakeSubSets(6659, 8) generates subsets of sizes
 * {833,833,833,832,832,832,832,832}.
 */
std::vector<SubSetInfo> MakeSubSets(size_t num_items, size_t desired_num_subsets);

/// Popular and fast djb2a hashing algorithm.
constexpr uint32_t
hash_djb2a(const std::string_view sv)
{
  uint32_t hash{5381};
  for (unsigned char c : sv)
    hash = ((hash << 5) + hash) ^ c;

  return hash;
}

constexpr uint32_t
operator""_hash(const char* str, size_t len)
{
  return hash_djb2a(std::string_view{str, len});
}

template <typename T>
void
WriteBinaryValue(std::ofstream& output_file, const T& value)
{
  const void* address = &value;
  output_file.write(static_cast<const char*>(address), sizeof(T));
}

template <>
inline void
WriteBinaryValue(std::ofstream& output_file, const ByteArray& value)
{
  for (std::byte b : value.Data())
    output_file.put(std::to_integer<char>(b));
}

template <typename T>
T
ReadBinaryValue(std::ifstream& input_file)
{
  T value;
  void* address = &value;
  input_file.read(static_cast<char*>(address), sizeof(T));

  return value;
}

/// Check vector for all non-negative values
inline bool
IsNonNegative(const std::vector<double>& vec)
{
  return not std::any_of(vec.begin(), vec.end(), [](double x) { return x < 0.0; });
}

/// Check vector for all strictly positive values
inline bool
IsPositive(const std::vector<double>& vec)
{
  return not std::any_of(vec.begin(), vec.end(), [](double x) { return x <= 0.0; });
}

/// Check vector for any non-zero values
inline bool
HasNonZero(const std::vector<double>& vec)
{
  return std::any_of(vec.begin(), vec.end(), [](double x) { return x > 0.0; });
}

/**
 * Copy `std::vector` into the row of a 2-D NDArray
 *
 * \tparam Element type
 * \param dest 2-D NDArray to copy into
 * \param row Row index into the `dest`
 * \param src Vector that will be copied
 */
template <typename T>
void
MemCopyRow(NDArray<T, 2>& dest, unsigned int row, const std::vector<T>& src)
{
  assert(dest.dimension()[1] == src.size());
  auto ofst = dest.MapNDtoLin(row, 0);
  std::memcpy(dest.data() + ofst, src.data(), sizeof(T) * src.size());
}

} // namespace opensn
