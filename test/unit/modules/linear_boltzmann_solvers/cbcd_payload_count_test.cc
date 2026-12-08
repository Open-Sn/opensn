// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_message_size.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <span>
#include <stdexcept>
#include <vector>

using namespace opensn;

TEST(CBCDPayloadCount, MergeWorkerRangesAcrossPacketLimits)
{
  struct Face
  {
    std::uint32_t angle_set_id;
    std::uint32_t destination_face_index;
    std::size_t offset;
    std::size_t num_values;
  };

  // The first packet crosses workers. The second starts after an unpublished gap.
  // The last face exceeds the payload limit and must have a control of its own.
  const std::array<Face, 3> first{{{1, 4, 10, 1}, {1, 8, 13, 1}, {1, 9, 22, 6}}};
  const std::array<Face, 2> second{{{2, 3, 11, 2}, {2, 5, 20, 2}}};
  std::vector<std::span<const Face>> ready{second, first};
  std::make_heap(ready.begin(), ready.end(), cbcd_message::LaterPayload);
  const cbcd_message::Limits limits(4 * sizeof(double));
  std::array<std::uint64_t, 4> control{};

  const auto check = [&](std::size_t offset, std::span<const std::uint64_t> expected)
  {
    ASSERT_FALSE(ready.empty());
    EXPECT_EQ(ready.front().front().offset, offset);
    const auto packet = cbcd_message::Pack(ready, limits, control.data());
    EXPECT_EQ(packet.faces + 1, expected.size());
    EXPECT_EQ(packet.values, expected.front());
    EXPECT_TRUE(std::ranges::equal(expected, std::span{control}.first(expected.size())));
  };
  constexpr std::uint64_t set1 = std::uint64_t{1} << cbcd_message::FACE_INDEX_BITS;
  constexpr std::uint64_t set2 = std::uint64_t{2} << cbcd_message::FACE_INDEX_BITS;
  check(10, std::array<std::uint64_t, 4>{4, set1 | 4, set2 | 3, set1 | 8});
  check(20, std::array<std::uint64_t, 2>{2, set2 | 5});
  check(22, std::array<std::uint64_t, 2>{6, set1 | 9});
  EXPECT_TRUE(ready.empty());
}

TEST(CBCDPayloadCount, CompletedChunks)
{
  const int source = (mpi_comm.rank() + mpi_comm.size() - 1) % mpi_comm.size();
  const int destination = (mpi_comm.rank() + 1) % mpi_comm.size();
  constexpr mpi::Tag tag{0};
  const std::array<double, 3> sent{1.0, 2.0, 3.0};
  std::array<double, 3> received{};

  // The last chunk can be smaller than the message limit. Check its declared length independently.
  for (const int expected : {3, 2})
    for (const int actual : {expected, expected - 1, 0})
    {
      auto request = mpi_comm.irecv(source, tag, received.data(), expected);
      auto send = mpi_comm.isend(destination, tag, sent.data(), actual);
      mpi::Status status;
      mpi::wait(request, status);
      mpi::wait(send);
      const int count = status.count<double>();
      EXPECT_EQ(count, actual);
      if (actual == expected)
        EXPECT_NO_THROW(cbcd_message::CheckPayloadCount(count, expected));
      else
        EXPECT_THROW(cbcd_message::CheckPayloadCount(count, expected), std::runtime_error);
    }
}

TEST(CBCDPayloadCount, ReleaseAfterLastChunkInAnyOrder)
{
  EXPECT_TRUE(cbcd_message::CompletePayloadChunk(nullptr));

  const cbcd_message::Limits limits(3 * sizeof(double));
  constexpr std::size_t payload_values = 8;
  constexpr std::array<std::size_t, 3> chunk_sizes{3, 3, 2};
  constexpr std::array<std::array<std::size_t, 3>, 6> orders{
    {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}}};
  for (const auto& order : orders)
  {
    auto remaining = limits.ChunkCount(payload_values);
    std::size_t ready_values = 0;
    ASSERT_EQ(remaining, order.size());
    for (const auto chunk : order)
    {
      ready_values += chunk_sizes[chunk];
      EXPECT_EQ(cbcd_message::CompletePayloadChunk(&remaining), ready_values == payload_values);
    }
    EXPECT_EQ(remaining, 0U);
  }
}
