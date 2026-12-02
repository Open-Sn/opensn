// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/utils/utils.h"
#include <gtest/gtest.h>
#include <clocale>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

struct Case
{
  std::string input;
  bool ok;
  double value;
  std::string rest;
};

void
ExpectRead(const Case& c)
{
  SCOPED_TRACE("input \"" + c.input + "\"");
  std::istringstream stream(c.input);
  double value = -1.0;
  const bool ok = ReadDecimalNumber(stream, value);
  EXPECT_EQ(ok, c.ok);
  EXPECT_EQ(stream.fail(), not c.ok);
  if (c.ok)
    EXPECT_EQ(value, c.value);
  else
    EXPECT_EQ(value, -1.0);
  stream.clear();
  std::string rest;
  std::getline(stream, rest);
  EXPECT_EQ(rest, c.rest);
}

} // namespace

// The expected results are those of operator>> with libstdc++, which every platform must
// reproduce. The values come from the compiler's correctly rounded conversion of the literals.
TEST(ReadDecimalNumberTest, ReadsDecimalNumbers)
{
  const std::vector<Case> cases = {
    {"1.5", true, 1.5, ""},
    {"  \t-0.25e+1 x", true, -2.5, " x"},
    {"+.5", true, 0.5, ""},
    {"5.", true, 5.0, ""},
    {"1.e2", true, 100.0, ""},
    {"-.5e-3", true, -0.5e-3, ""},
    {"1E+2", true, 100.0, ""},
    {"007", true, 7.0, ""},
    {"-0", true, -0.0, ""},
    {"0.1 0.2", true, 0.1, " 0.2"},
    {"0.25#comment", true, 0.25, "#comment"},
    {"1.0e-3,", true, 1.0e-3, ","},
    {"3.14159265358979323846264338327950288", true, 3.14159265358979323846264338327950288, ""},
    {"123456789012345678901234567890", true, 123456789012345678901234567890.0, ""},
    {"1.7976931348623157e308", true, std::numeric_limits<double>::max(), ""},
  };
  for (const auto& c : cases)
    ExpectRead(c);
}

// libc++ refuses subnormal values with operator>>. They must read as on libstdc++, and a value
// below the smallest subnormal value reads as zero.
TEST(ReadDecimalNumberTest, ReadsSubnormalValues)
{
  const std::vector<Case> cases = {
    {"2.2250738585072014e-308", true, std::numeric_limits<double>::min(), ""},
    {"2.2e-308", true, 2.2e-308, ""},
    {"1e-310", true, 1e-310, ""},
    {"4.9406564584124654e-324", true, std::numeric_limits<double>::denorm_min(), ""},
    {"2.4703282292062328e-324", true, std::numeric_limits<double>::denorm_min(), ""},
    {"2.4703282292062327e-324", true, 0.0, ""},
    {"1e-400", true, 0.0, ""},
    {"-1e-400", true, -0.0, ""},
  };
  for (const auto& c : cases)
    ExpectRead(c);
}

// The number ends at the first character that cannot continue it. libc++ also takes hexadecimal
// digits, so "0x1p3" read as 8 and "0.01abc" failed with operator>>.
TEST(ReadDecimalNumberTest, StopsAtTheFirstCharacterAfterTheNumber)
{
  const std::vector<Case> cases = {
    {"0.01abc", true, 0.01, "abc"},
    {"0x1p3", true, 0.0, "x1p3"},
    {"0x10", true, 0.0, "x10"},
    {"12abc", true, 12.0, "abc"},
    {"2b", true, 2.0, "b"},
    {"1f", true, 1.0, "f"},
    {"1p3", true, 1.0, "p3"},
    {"1.0E-02a", true, 0.01, "a"},
    {"1.5D+00", true, 1.5, "D+00"},
    {"1e5e5", true, 1e5, "e5"},
    {"1.2.3", true, 1.2, ".3"},
    {"1,5", true, 1.0, ",5"},
    {"1e-2.5", true, 1e-2, ".5"},
    {"1e+2x", true, 100.0, "x"},
  };
  for (const auto& c : cases)
    ExpectRead(c);
}

// A prefix that is not a number fails and is consumed. Text that cannot start a number, such as
// "inf" and "nan", is left in the stream.
TEST(ReadDecimalNumberTest, RejectsNonNumbers)
{
  const std::vector<Case> cases = {
    {"", false, 0.0, ""},
    {"   ", false, 0.0, ""},
    {"abc", false, 0.0, "abc"},
    {"inf", false, 0.0, "inf"},
    {"nan", false, 0.0, "nan"},
    {"e5", false, 0.0, "e5"},
    {".", false, 0.0, ""},
    {".e5", false, 0.0, "e5"},
    {"-", false, 0.0, ""},
    {"+", false, 0.0, ""},
    {"+e", false, 0.0, "e"},
    {"--1", false, 0.0, "-1"},
    {"+-1", false, 0.0, "-1"},
    {"1e", false, 0.0, ""},
    {"1e+", false, 0.0, ""},
    {"1ex", false, 0.0, "x"},
    {"1e999", false, 0.0, ""},
    {"-1e999", false, 0.0, ""},
    {"1.7976931348623159e308", false, 0.0, ""},
  };
  for (const auto& c : cases)
    ExpectRead(c);
}

// A number that ends the stream sets eofbit, so that a following read fails, as with operator>>.
TEST(ReadDecimalNumberTest, SetsEndOfFileAfterTheLastNumber)
{
  std::istringstream stream("1 2.5");
  double first = 0.0;
  double second = 0.0;
  double third = 0.0;
  ASSERT_TRUE(ReadDecimalNumber(stream, first));
  EXPECT_FALSE(stream.eof());
  ASSERT_TRUE(ReadDecimalNumber(stream, second));
  EXPECT_TRUE(stream.eof());
  EXPECT_FALSE(ReadDecimalNumber(stream, third));
  EXPECT_EQ(first, 1.0);
  EXPECT_EQ(second, 2.5);
}

// The point is a decimal point in every C locale. operator>> uses the stream's locale, which is
// the classic one, so a program that sets a locale with a decimal comma must still read "1.5".
TEST(ReadDecimalNumberTest, IgnoresTheCLocale)
{
  // The test sets the C locale on purpose. Unit tests run on one thread, so no other thread reads
  // the locale meanwhile.
  // NOLINTBEGIN(concurrency-mt-unsafe)
  const std::string previous = std::setlocale(LC_NUMERIC, nullptr);
  const char* comma_locale = nullptr;
  for (const char* name : {"de_DE.UTF-8", "de_DE.utf8", "fr_FR.UTF-8", "fr_FR.utf8", "de_DE"})
    if (std::setlocale(LC_NUMERIC, name) != nullptr)
    {
      comma_locale = name;
      break;
    }
  if (comma_locale == nullptr or std::string(std::localeconv()->decimal_point) != ",")
  {
    std::setlocale(LC_NUMERIC, previous.c_str());
    GTEST_SKIP() << "No locale with a decimal comma is installed.";
  }

  std::istringstream stream("1.5 2,5");
  double first = 0.0;
  double second = 0.0;
  const bool first_ok = ReadDecimalNumber(stream, first);
  const bool second_ok = ReadDecimalNumber(stream, second);
  std::setlocale(LC_NUMERIC, previous.c_str());
  // NOLINTEND(concurrency-mt-unsafe)

  EXPECT_TRUE(first_ok) << comma_locale;
  EXPECT_EQ(first, 1.5) << comma_locale;
  EXPECT_TRUE(second_ok) << comma_locale;
  EXPECT_EQ(second, 2.0) << comma_locale;
}
