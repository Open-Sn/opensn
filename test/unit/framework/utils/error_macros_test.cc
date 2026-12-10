// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/utils/error.h"
#include "gtest/gtest.h"
#include <stdexcept>
#include <string>

namespace
{

// A conditional error macro in the then-branch of an if that has an else. The else must belong to
// "if (select)", not to the macro.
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

TEST(ErrorMacrosTest, ElseAfterConditionalErrorBelongsToEnclosingIf)
{
  EXPECT_TRUE(ElseRunsForLogicalError(false, false));
  EXPECT_TRUE(ElseRunsForLogicalError(false, true));
  EXPECT_FALSE(ElseRunsForLogicalError(true, false));
  EXPECT_THROW(ElseRunsForLogicalError(true, true), std::logic_error);

  EXPECT_TRUE(ElseRunsForInvalidArgument(false, false));
  EXPECT_TRUE(ElseRunsForInvalidArgument(false, true));
  EXPECT_FALSE(ElseRunsForInvalidArgument(true, false));
  EXPECT_THROW(ElseRunsForInvalidArgument(true, true), std::invalid_argument);
}

TEST(ErrorMacrosTest, MessageIsBuiltOnlyWhenConditionHolds)
{
  int messages = 0;
  const auto message = [&messages]
  {
    ++messages;
    return std::string("failed");
  };
  OpenSnLogicalErrorIf(false, message());
  OpenSnInvalidArgumentIf(false, message());
  EXPECT_EQ(messages, 0);
  EXPECT_THROW(OpenSnLogicalErrorIf(true, message()), std::logic_error);
  EXPECT_THROW(OpenSnInvalidArgumentIf(true, message()), std::invalid_argument);
  EXPECT_EQ(messages, 2);
}
