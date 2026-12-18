// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/fixed_source_transfer.h"
#include "gtest/gtest.h"
#include <array>
#include <span>
#include <stdexcept>

namespace opensn::test
{

TEST(FixedSourceTransferTest, RetriesThePreviousSourceAfterAPartialUpload)
{
  const std::array previous{1.0, 2.0};
  const std::array next{3.0, 4.0};
  std::array<double, 2> copied{};
  unsigned int uploads = 0;
  const auto Copy = [&](std::span<const double> values)
  {
    std::ranges::copy(values, copied.begin());
    ++uploads;
  };
  const auto PartialCopy = [&](std::span<const double> values)
  {
    copied.front() = values.front();
    throw std::runtime_error("Injected transfer failure.");
  };

  FixedSourceTransfer transfer;
  const auto CopyPrevious = [&] { Copy(previous); };
  transfer.UploadIfNeeded({previous}, nullptr, CopyPrevious);
  EXPECT_EQ(copied, previous);
  EXPECT_THROW(transfer.UploadIfNeeded({next}, nullptr, [&] { PartialCopy(next); }),
               std::runtime_error);
  EXPECT_EQ(copied.front(), next.front());

  transfer.UploadIfNeeded({previous}, nullptr, CopyPrevious);
  EXPECT_EQ(copied, previous);
  EXPECT_EQ(uploads, 2U);
  transfer.UploadIfNeeded({previous}, nullptr, CopyPrevious);
  EXPECT_EQ(uploads, 2U);
}

} // namespace opensn::test
