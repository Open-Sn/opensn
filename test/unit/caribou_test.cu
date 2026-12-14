// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/gpu/device_binding.h"
#include "caribou/main.hpp"
#include <gtest/gtest.h>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>
#include <span>
#include <stdexcept>
#include <utility>

namespace opensn::test
{

TEST(CaribouCopy, EmptySpans)
{
  EXPECT_NO_THROW(caribou::copy<int>(nullptr, std::span<const int>{}));
  EXPECT_NO_THROW(caribou::copy<int>(std::span<int>{}, nullptr));
}

} // namespace opensn::test
