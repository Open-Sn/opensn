// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/runtime.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/error.h"
#include "gtest/gtest.h"
#include <cstddef>
#include <stdexcept>
#include <string>

namespace
{

bool
ElseRunsForLogicalError(bool select, bool fail)
{
  bool else_ran = false;
  if (select)
    OpenSnLogicalErrorIf(fail, "failed");
  else
    else_ran = true;
  return else_ran;
}

bool
ElseRunsForInvalidArgument(bool select, bool fail)
{
  bool else_ran = false;
  if (select)
    OpenSnInvalidArgumentIf(fail, "failed");
  else
    else_ran = true;
  return else_ran;
}

} // namespace

TEST(ErrorMacrosTest, ConditionalErrorBehavesAsOneLazyStatement)
{
  EXPECT_TRUE(ElseRunsForLogicalError(false, false));
  EXPECT_TRUE(ElseRunsForLogicalError(false, true));
  EXPECT_FALSE(ElseRunsForLogicalError(true, false));
  EXPECT_THROW(ElseRunsForLogicalError(true, true), std::logic_error);

  EXPECT_TRUE(ElseRunsForInvalidArgument(false, false));
  EXPECT_TRUE(ElseRunsForInvalidArgument(false, true));
  EXPECT_FALSE(ElseRunsForInvalidArgument(true, false));
  EXPECT_THROW(ElseRunsForInvalidArgument(true, true), std::invalid_argument);

  int messages = 0;
  const auto Message = [&messages]
  {
    ++messages;
    return std::string("failed");
  };
  OpenSnLogicalErrorIf(false, Message());
  OpenSnInvalidArgumentIf(false, Message());
  EXPECT_EQ(messages, 0);
  EXPECT_THROW(OpenSnLogicalErrorIf(true, Message()), std::logic_error);
  EXPECT_THROW(OpenSnInvalidArgumentIf(true, Message()), std::invalid_argument);
  EXPECT_EQ(messages, 2);
}

/// The error of the last rank, which fails alone, reaches every rank. Up to 4096 bytes its text is
/// whole. Beyond that one rank still keeps it, and several ranks get its first bytes and a notice
/// of the cut, 4096 bytes in all. Every rank builds the expected text itself, so equal texts here
/// are equal on all ranks.
TEST(CollectiveErrorTest, FindFirstRankErrorMarksACutMessage)
{
  constexpr std::size_t limit = 4096;
  const std::string notice = "... (message cut)";
  const int last = opensn::mpi_comm.size() - 1;
  for (const std::size_t length : {limit, limit + 1, 3 * limit})
  {
    SCOPED_TRACE(length);
    std::string text;
    for (std::size_t i = 0; i < length; ++i)
      text += static_cast<char>('a' + i % 23);
    const bool cut = last > 0 and length > limit;
    const auto expected = cut ? text.substr(0, limit - notice.size()) + notice : text;

    const auto error = opensn::FindFirstRankError(
      opensn::mpi_comm, opensn::mpi_comm.rank() == last ? text : std::string());
    ASSERT_TRUE(error.has_value());
    EXPECT_EQ(error->first, last);
    EXPECT_EQ(error->second, expected);
  }
}
