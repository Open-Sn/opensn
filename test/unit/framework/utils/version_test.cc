// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/runtime.h"
#include "config.h"
#include <gtest/gtest.h>
#include <regex>
#include <string>

using namespace opensn;

// The reported version is VERSION.txt, alone for a clean checkout of its release tag or a source
// tree without git metadata, and otherwise followed by the commit.
TEST(GetVersionStr, IsProjectVersionWithOptionalCommit)
{
  const std::string version = GetVersionStr();
  const std::string base = PROJECT_VERSION;
  ASSERT_EQ(version.substr(0, base.size()), base) << version;
  const std::regex suffix(R"((\+(g[0-9a-f]{4,40}(\.dirty)?|unknown))?)");
  EXPECT_TRUE(std::regex_match(version.substr(base.size()), suffix)) << version;
}
