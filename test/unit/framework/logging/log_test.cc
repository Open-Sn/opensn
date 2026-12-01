// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/logging/log.h"
#include "framework/logging/log_stream.h"
#include "framework/logging/stringstream_color.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <iostream>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

/// Writes `text` through a LogStream with the given header into a string.
std::string
Render(const std::string& text,
       const LogStream::Header& header,
       bool use_color = false,
       std::ostream& (*manipulator)(std::ostream&) = nullptr)
{
  std::ostringstream out;
  {
    LogStream stream(&out, header, false, use_color);
    if (manipulator != nullptr)
      stream << manipulator;
    stream << text;
  }
  return out.str();
}

std::vector<std::string>
SplitLines(const std::string& text)
{
  std::vector<std::string> lines;
  std::istringstream in(text);
  std::string line;
  while (std::getline(in, line))
    lines.push_back(line);
  return lines;
}

/// Redirects std::cout into a string while in scope.
class CoutCapture
{
public:
  CoutCapture() : previous_(std::cout.rdbuf(buffer_.rdbuf())) {}
  CoutCapture(const CoutCapture&) = delete;
  CoutCapture& operator=(const CoutCapture&) = delete;
  CoutCapture(CoutCapture&&) = delete;
  CoutCapture& operator=(CoutCapture&&) = delete;
  ~CoutCapture() { std::cout.rdbuf(previous_); }

  std::string Text() const { return buffer_.str(); }

private:
  std::ostringstream buffer_;
  std::streambuf* previous_;
};

/// Restores the logger verbosity and color setting when it goes out of scope.
class LoggerSettingsGuard
{
public:
  LoggerSettingsGuard()
    : verbosity_(opensn::log.GetVerbosity()), color_(opensn::log.IsColorEnabled())
  {
  }
  LoggerSettingsGuard(const LoggerSettingsGuard&) = delete;
  LoggerSettingsGuard& operator=(const LoggerSettingsGuard&) = delete;
  LoggerSettingsGuard(LoggerSettingsGuard&&) = delete;
  LoggerSettingsGuard& operator=(LoggerSettingsGuard&&) = delete;
  ~LoggerSettingsGuard()
  {
    opensn::log.SetVerbosity(verbosity_);
    opensn::log.SetColorEnabled(color_);
  }

private:
  unsigned int verbosity_;
  bool color_;
};

const LogStream::Header PREFIX_ONLY{"P ", "", ""};

std::string
RankPrefixPattern(int rank)
{
  return R"(\[)" + std::to_string(rank) + R"(\]  \d{2,}:\d{2}:\d{2}\.\d  )";
}

} // namespace

TEST(LogStreamTest, PrefixesEveryLine)
{
  EXPECT_EQ(Render("a\nb", PREFIX_ONLY), "P a\nP b\n");
}

TEST(LogStreamTest, RepeatsLabelOnEveryLine)
{
  EXPECT_EQ(Render("a\nb", {"P ", "L ", ""}), "P L a\nP L b\n");
}

TEST(LogStreamTest, EmptyLineHasNoPrefix)
{
  EXPECT_EQ(Render("a\n\nb", PREFIX_ONLY), "P a\n\nP b\n");
  EXPECT_EQ(Render("\na", PREFIX_ONLY), "\nP a\n");
  EXPECT_EQ(Render("\n", PREFIX_ONLY), "\n");
}

TEST(LogStreamTest, EmptyMessagePrintsNothing)
{
  EXPECT_EQ(Render("", PREFIX_ONLY), "");
}

TEST(LogStreamTest, TrailingNewlineAddsNoLine)
{
  EXPECT_EQ(Render("a\n", PREFIX_ONLY), "P a\n");
}

TEST(LogStreamTest, DummyStreamPrintsNothing)
{
  std::ostringstream out;
  {
    LogStream stream(&out, "P ", true);
    stream << "a";
  }
  EXPECT_EQ(out.str(), "");
}

TEST(LogStreamTest, NoPrefixKeepsLabel)
{
  EXPECT_EQ(Render("a\nb", {"P ", "L ", ""}, false, no_prefix), "L a\nL b\n");
}

TEST(LogStreamTest, ColorWrapsEachNonEmptyLine)
{
  const auto reset = StringStreamColor(StringStreamColorCode::RESET);
  EXPECT_EQ(Render("a\n\nb", {"P ", "L ", "<c>"}, true),
            "P <c>L a" + reset + "\n\nP <c>L b" + reset + "\n");
}

TEST(LogStreamTest, WrapsLongLineWithIndentedContinuation)
{
  std::string text;
  for (int i = 0; i < 40; ++i)
    text += (i == 0 ? "" : " ") + std::string("word") + std::to_string(10 + i);

  const auto lines = SplitLines(Render(text, PREFIX_ONLY));
  ASSERT_GE(lines.size(), 2U);
  std::string rejoined;
  for (std::size_t i = 0; i < lines.size(); ++i)
  {
    EXPECT_LE(lines[i].size(), 150U);
    const std::string expected_start = i == 0 ? "P " : "P     ";
    ASSERT_EQ(lines[i].compare(0, expected_start.size(), expected_start), 0) << lines[i];
    EXPECT_NE(lines[i][expected_start.size()], ' ') << lines[i];
    rejoined += (i == 0 ? "" : " ") + lines[i].substr(expected_start.size());
  }
  EXPECT_EQ(rejoined, text);
}

TEST(LogStreamTest, NoWrapKeepsLongLine)
{
  const std::string text(300, 'x');
  EXPECT_EQ(Render(text, PREFIX_ONLY, false, no_wrap), "P " + text + "\n");
}

TEST(LoggerTest, RootMessageHasRankAndElapsedTime)
{
  std::string text;
  {
    const CoutCapture capture;
    opensn::log.Log0() << "message";
    text = capture.Text();
  }
  if (mpi_comm.rank() == 0)
    EXPECT_TRUE(std::regex_match(text, std::regex(RankPrefixPattern(0) + "message\n"))) << text;
  else
    EXPECT_EQ(text, "");
}

TEST(LoggerTest, AllRanksMessageHasOwnRank)
{
  std::string text;
  {
    const CoutCapture capture;
    opensn::log.LogAll() << "message";
    text = capture.Text();
  }
  EXPECT_TRUE(std::regex_match(text, std::regex(RankPrefixPattern(mpi_comm.rank()) + "message\n")))
    << text;
}

TEST(LoggerTest, WarningLabelFollowsPrefix)
{
  const LoggerSettingsGuard guard;
  opensn::log.SetColorEnabled(false);
  std::string text;
  {
    const CoutCapture capture;
    opensn::log.LogAllWarning() << "message";
    text = capture.Text();
  }
  EXPECT_TRUE(std::regex_match(
    text, std::regex(RankPrefixPattern(mpi_comm.rank()) + R"(\*\*\* WARNING \*\*\*  message\n)")))
    << text;
}

TEST(LoggerTest, VerboseMessageNeedsVerbosity)
{
  const LoggerSettingsGuard guard;
  opensn::log.SetColorEnabled(false);
  std::string quiet;
  std::string verbose;
  {
    const CoutCapture capture;
    opensn::log.SetVerbosity(0);
    opensn::log.LogAllVerbose1() << "message";
    quiet = capture.Text();
  }
  {
    const CoutCapture capture;
    opensn::log.SetVerbosity(1);
    opensn::log.LogAllVerbose1() << "message";
    opensn::log.LogAllVerbose2() << "hidden";
    verbose = capture.Text();
  }
  EXPECT_EQ(quiet, "");
  EXPECT_TRUE(
    std::regex_match(verbose, std::regex(RankPrefixPattern(mpi_comm.rank()) + "message\n")))
    << verbose;
}

TEST(LoggerTest, NoPrefixOmitsRankAndTime)
{
  std::string text;
  {
    const CoutCapture capture;
    opensn::log.Log0() << no_prefix << "banner\n\nnext";
    text = capture.Text();
  }
  EXPECT_EQ(text, mpi_comm.rank() == 0 ? "banner\n\nnext\n" : "");
}
