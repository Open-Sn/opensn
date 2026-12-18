// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_batch_slot.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>

using opensn::gpu_kernel::GetCBCDStrideBlocks;

TEST(CBCDStrideBlocks, PartialBlocksAndLaunchLimits)
{
  constexpr unsigned int threads = 128;
  constexpr auto slot_limit = std::numeric_limits<std::uint16_t>::max();
  constexpr auto max_stride = std::size_t{threads} * slot_limit;
  EXPECT_EQ(GetCBCDStrideBlocks(0, threads, slot_limit), 0);
  EXPECT_EQ(GetCBCDStrideBlocks(1, threads, 0), 0);
  EXPECT_EQ(GetCBCDStrideBlocks(1, threads, 1), 1);
  EXPECT_EQ(GetCBCDStrideBlocks(threads, threads, 1), 1);
  EXPECT_EQ(GetCBCDStrideBlocks(threads + 1, threads, 1), 0);
  EXPECT_EQ(GetCBCDStrideBlocks(threads + 1, threads, 2), 2);
  EXPECT_EQ(GetCBCDStrideBlocks(max_stride, threads, slot_limit), slot_limit);
  EXPECT_EQ(GetCBCDStrideBlocks(max_stride + 1, threads, slot_limit + 1U), 0);
}

TEST(CBCDStrideBlocks, RejectsStridesThatWouldWrap)
{
  constexpr unsigned int threads = 128;
  constexpr auto limit = std::numeric_limits<std::uint32_t>::max();
  EXPECT_EQ(GetCBCDStrideBlocks(limit, threads, limit), 0);
  EXPECT_EQ(GetCBCDStrideBlocks(std::numeric_limits<std::size_t>::max(), threads, limit), 0);
  if constexpr (std::numeric_limits<std::size_t>::digits >
                std::numeric_limits<std::uint32_t>::digits)
  {
    EXPECT_EQ(GetCBCDStrideBlocks(std::size_t{limit} + 1, threads, limit), 0);
    EXPECT_EQ(GetCBCDStrideBlocks(std::size_t{limit} + 2, threads, limit), 0);
  }
}

TEST(CBCDStrideBlocks, MixedShortAndWideSlots)
{
  using namespace opensn::gpu_kernel;
  constexpr std::array<std::array<unsigned int, 2>, 2> launch_shapes{{{32, 128}, {64, 64}}};
  for (const auto& [wave, threads] : launch_shapes)
  {
    for (const auto stride : {1U, 7U, 13U, 14U, 31U, 63U})
    {
      if (stride >= wave)
        continue;
      SCOPED_TRACE(::testing::Message() << "wave=" << wave << " stride=" << stride);
      const auto cells = threads + 1;
      const auto padded = wave + 1;
      const auto packed = stride + 1;
      const auto wide_stride = threads + 1;
      constexpr unsigned int wide_blocks = 4;
      CBCD_LaunchOf<CBCD_SMALL_LAUNCH_BYTES> launch{};
      launch.num_slots = 2;
      launch.SetSlot(0, {padded, 0, cells, 0, 0, static_cast<std::uint16_t>(wave), 1});
      launch.SetSlot(1, {padded + wide_blocks, 0, 2, 0, 1, static_cast<std::uint16_t>(threads), 2});
      const auto SlotStride = [=](const CBCD_BatchSlot& slot)
      { return slot.angle_set_id == 0 ? stride : wide_stride; };
      EXPECT_FALSE(
        SelectCBCDShortStrideGrid(launch, packed + wide_blocks + 1, threads, wave, SlotStride));
      EXPECT_EQ(launch.GetSlot(0).block_end, padded);
      EXPECT_EQ(launch.GetSlot(1).block_end, padded + wide_blocks);
      EXPECT_EQ(launch.GetSlot(0).block_size_x, wave);
      ASSERT_TRUE(
        SelectCBCDShortStrideGrid(launch, packed + wide_blocks, threads, wave, SlotStride));
      EXPECT_EQ(launch.GetSlot(0).block_end, packed);
      EXPECT_EQ(launch.GetSlot(1).block_end, packed + wide_blocks);
      EXPECT_EQ(launch.GetSlot(0).block_size_x, 0U);
      EXPECT_EQ(launch.GetSlot(1).block_size_x, threads);

      const auto num_groups = stride == 14 ? 7U : stride;
      for (unsigned int c = 0; c < cells; ++c)
        for (unsigned int component = 0; component < stride; ++component)
        {
          const auto linear = stride * c + component;
          const auto [slot_idx, block] = GetCBCDSlotBlock(launch, linear / threads);
          EXPECT_EQ(slot_idx, 0U);
          EXPECT_EQ(block, linear / threads);
          const auto work = GetCBCDShortStrideThread(block, linear % threads, threads, stride);
          EXPECT_EQ(work.cell, c);
          EXPECT_EQ(work.angle_group / num_groups, component / num_groups);
          EXPECT_EQ(work.angle_group % num_groups, component % num_groups);
        }
      const auto [tail_slot, tail_block] = GetCBCDSlotBlock(launch, packed - 1);
      EXPECT_EQ(tail_slot, 0U);
      EXPECT_EQ(tail_block, packed - 1);
      for (auto thread = stride; thread < threads; ++thread)
        EXPECT_GE(GetCBCDShortStrideThread(tail_block, thread, threads, stride).cell, cells);

      for (unsigned int b = 0; b < wide_blocks; ++b)
      {
        const auto [slot_idx, block] = GetCBCDSlotBlock(launch, packed + b);
        ASSERT_EQ(slot_idx, 1U);
        EXPECT_EQ(block, b);
        const auto slot = launch.GetSlot(slot_idx);
        for (unsigned int thread = 0; thread < threads; ++thread)
        {
          const auto work =
            GetCBCDPaddedThread(block, thread, threads, slot.block_size_x, slot.num_stride_blocks);
          EXPECT_EQ(work.cell, b / 2);
          EXPECT_EQ(work.angle_group, (b % 2) * threads + thread);
          EXPECT_EQ(work.angle_group < wide_stride, b % 2 == 0 or thread == 0);
        }
      }
    }
  }
}

TEST(CBCDLaunchMetadata, LargestBatchFitsSharedStorage)
{
  using namespace opensn::gpu_kernel;
  using Launch = CBCD_LaunchOf<CBCD_SMALL_LAUNCH_BYTES>;
  // Each nonempty slot needs at least one entry for its cells.
  constexpr auto payload = CBCD_SMALL_LAUNCH_BYTES - 2 * sizeof(std::uint32_t);
  constexpr std::uint32_t slots = payload / (sizeof(CBCD_BatchSlot) + sizeof(std::uint64_t));
  EXPECT_TRUE(Launch::Fits(slots, slots));
  EXPECT_FALSE(Launch::Fits(slots + 1, slots + 1));
}

TEST(CBCDLaunchMetadata, SmallestClassAtWordBoundary)
{
  using namespace opensn::gpu_kernel;
  constexpr auto words =
    (CBCD_SMALL_LAUNCH_BYTES - 2 * sizeof(std::uint32_t)) / sizeof(std::uint64_t);
  constexpr std::uint32_t entries = words - sizeof(CBCD_BatchSlot) / sizeof(std::uint64_t);
  for (const auto full :
       {CBCD_LARGE_LAUNCH_BYTES, CBCD_HIP_PARAMETER_BYTES - CBCD_OTHER_PARAMETER_ALLOWANCE})
  {
    EXPECT_EQ(GetCBCDLaunchClass(full, 1, entries), 0U);
    EXPECT_EQ(GetCBCDLaunchClass(full, 1, entries + 1), 1U);
    EXPECT_EQ(GetCBCDLaunchClass(full, 2, entries), 1U);
  }
  EXPECT_EQ(GetCBCDLaunchClass(CBCD_SMALL_LAUNCH_BYTES, 1, entries), 1U);
}

TEST(CBCDLaunchMetadata, LocalCellWidthAndCapacity)
{
  using namespace opensn::gpu_kernel;
  using Launch = CBCD_LaunchOf<CBCD_SMALL_LAUNCH_BYTES>;
  constexpr std::uint32_t first = 0xfedcba98U;
  constexpr std::uint32_t second = 0x81234567U;

  const auto local = EncodeCBCDLocalCells(first, second);
  EXPECT_EQ(DecodeCBCDCellID(local, 0, false), first);
  EXPECT_EQ(DecodeCBCDCellID(local, 1, false), second);
  EXPECT_EQ(CBCDLocalCellEntries(3), 2U);
  constexpr auto one_slot_entries = Launch::num_words - Launch::slot_words;
  EXPECT_EQ(CBCDLocalCellEntries(2 * one_slot_entries), one_slot_entries);
  EXPECT_TRUE(Launch::Fits(1, CBCDLocalCellEntries(2 * one_slot_entries)));
  EXPECT_FALSE(Launch::Fits(1, CBCDLocalCellEntries(2 * one_slot_entries + 1)));
}

TEST(CBCDLaunchMetadata, SlotsAndEntriesShareTheWords)
{
  using namespace opensn::gpu_kernel;
  using Launch = CBCD_LaunchOf<CBCD_SMALL_LAUNCH_BYTES>;
  for (const std::uint32_t num_slots : {0U, 1U, 7U, Launch::max_slots})
  {
    const auto num_entries = Launch::num_words - num_slots * Launch::slot_words;
    EXPECT_TRUE(Launch::Fits(num_slots, num_entries));
    EXPECT_FALSE(Launch::Fits(num_slots, num_entries + 1));
    EXPECT_EQ(Launch::FreeWords(num_slots, num_entries), 0U);
  }
  EXPECT_FALSE(Launch::Fits(Launch::max_slots + 1, 0));

  auto launch = std::make_unique<Launch>();
  constexpr auto u32 = std::numeric_limits<std::uint32_t>::max();
  constexpr auto u16 = std::numeric_limits<std::uint16_t>::max();
  const CBCD_BatchSlot full{u32, u32 - 1, u32 - 2, u32 - 3, u32 - 4, u16, u16 - 1};
  const CBCD_BatchSlot small{1, 2, 3, CBCD_LOCAL_ONLY, 5, 6, 7};
  const auto last = Launch::max_slots - 1;
  launch->SetSlot(0, full);
  launch->SetSlot(1, small);
  launch->SetSlot(last, full);
  const auto num_entries = Launch::num_words - Launch::max_slots * Launch::slot_words;
  for (std::uint32_t e = 0; e < num_entries; ++e)
    launch->words[Launch::num_words - num_entries + e] = ~std::uint64_t{e};
  for (const auto j : {0U, last})
  {
    const auto slot = launch->GetSlot(j);
    EXPECT_EQ(slot.block_end, full.block_end);
    EXPECT_EQ(slot.first_entry, full.first_entry);
    EXPECT_EQ(slot.num_cells, full.num_cells);
    EXPECT_EQ(slot.num_incoming_faces, full.num_incoming_faces);
    EXPECT_EQ(slot.angle_set_id, full.angle_set_id);
    EXPECT_EQ(slot.block_size_x, full.block_size_x);
    EXPECT_EQ(slot.num_stride_blocks, full.num_stride_blocks);
    EXPECT_EQ(launch->GetSlotBlockEnd(j), full.block_end);
  }
  const auto slot = launch->GetSlot(1);
  EXPECT_EQ(slot.block_end, 1U);
  EXPECT_EQ(slot.first_entry, 2U);
  EXPECT_EQ(slot.num_cells, 3U);
  EXPECT_FALSE(slot.HasRemoteFaces());
  EXPECT_EQ(slot.angle_set_id, 5U);
  EXPECT_EQ(slot.block_size_x, 6U);
  EXPECT_EQ(slot.num_stride_blocks, 7U);
  for (std::uint32_t e = 0; e < num_entries; ++e)
    EXPECT_EQ(launch->words[Launch::num_words - num_entries + e], ~std::uint64_t{e});
}

TEST(CBCDLaunchMetadata, CUDABudgetRequiresVoltaAndNewerCompiler)
{
  using namespace opensn::gpu_kernel;
  EXPECT_EQ(CBCDCUDALaunchBudget(12, 1, std::min({610, 800})), CBCD_SMALL_LAUNCH_BYTES);
  EXPECT_EQ(CBCDCUDALaunchBudget(12, 0, 700), CBCD_SMALL_LAUNCH_BYTES);
  EXPECT_EQ(CBCDCUDALaunchBudget(12, 1, 700), CBCD_LARGE_LAUNCH_BYTES);
  EXPECT_EQ(CBCDCUDALaunchBudget(13, 0, 1200), CBCD_LARGE_LAUNCH_BYTES);
}

TEST(CBCDLaunchMetadata, SelectsOrdinaryAndLaggedPayloadOffsets)
{
  using namespace opensn::gpu_kernel;
  using Launch = CBCD_LaunchOf<CBCD_SMALL_LAUNCH_BYTES>;
  constexpr std::uint32_t first = 0xfedcba98U;
  constexpr std::uint32_t second = 0x81234567U;
  constexpr std::array<std::uint64_t, 3> incoming{
    0x10002345678ULL, 0x20003456789ULL, 0x3000456789aULL};
  constexpr std::array<std::uint64_t, 3> outgoing{
    0x400056789abULL, 0x50006789abcULL, 0x6000789abcdULL};

  using LargeLaunch = CBCD_LaunchOf<CBCD_LARGE_LAUNCH_BYTES>;
  auto large = std::make_unique<LargeLaunch>();
  large->num_slots = 2;
  large->num_entries = 9;
  const auto begin = LargeLaunch::num_words - large->num_entries;
  large->SetSlot(0, {2, begin, 2, CBCD_LOCAL_ONLY, 0, 32, 1});
  large->SetSlot(1, {4, begin + 1, 2, 3, 1, 32, 1});
  auto* large_entries = large->words.data() + begin;
  large_entries[0] = EncodeCBCDLocalCells(first, second);
  large_entries[1] = Launch::EncodeCellData(first, 0, 0);
  large_entries[2] = Launch::EncodeCellData(second, 1, 1);
  std::copy(incoming.begin(), incoming.end(), large_entries + 3);
  std::copy(outgoing.begin(), outgoing.end(), large_entries + 6);

  Launch sized;
  sized.CopyUsed(*large);
  const auto local_slot = sized.GetSlot(0);
  const auto* local_entries = sized.words.data() + local_slot.first_entry;
  const auto local = GetCBCDCellOffsets(local_entries, local_slot, local_entries[0]);
  EXPECT_EQ(local.incoming, local_entries);
  EXPECT_EQ(local.outgoing, local_entries);

  const auto remote_slot = sized.GetSlot(1);
  const auto* entries = sized.words.data() + remote_slot.first_entry;
  EXPECT_EQ(DecodeCBCDCellID(entries[0], 0, true), first);
  EXPECT_EQ(DecodeCBCDCellID(entries[1], 1, true), second);
  const auto first_offsets = GetCBCDCellOffsets(entries, remote_slot, entries[0]);
  ASSERT_EQ(first_offsets.incoming, entries + 2);
  ASSERT_EQ(first_offsets.outgoing, entries + 5);
  EXPECT_EQ(first_offsets.incoming[0], incoming[0]);
  EXPECT_EQ(first_offsets.outgoing[0], outgoing[0]);

  // The second cell has an ordinary face before a lagged face in each range.
  const auto second_offsets = GetCBCDCellOffsets(entries, remote_slot, entries[1]);
  ASSERT_EQ(second_offsets.incoming, entries + 3);
  ASSERT_EQ(second_offsets.outgoing, entries + 6);
  EXPECT_EQ(second_offsets.incoming[0], incoming[1]);
  EXPECT_EQ(second_offsets.incoming[1], incoming[2]);
  EXPECT_EQ(second_offsets.outgoing[0], outgoing[1]);
  EXPECT_EQ(second_offsets.outgoing[1], outgoing[2]);
}
