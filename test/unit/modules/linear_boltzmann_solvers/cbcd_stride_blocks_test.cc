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
  const CBCD_BatchSlot full{u32, u32 - 1, u32 - 2, u32 - 3, u32 - 4, u32 - 5};
  const CBCD_BatchSlot small{1, 2, 3, CBCD_LOCAL_ONLY, 5, 6};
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
    EXPECT_EQ(slot.tile_width, full.tile_width);
    EXPECT_EQ(launch->GetSlotBlockEnd(j), full.block_end);
  }
  const auto slot = launch->GetSlot(1);
  EXPECT_EQ(slot.block_end, 1U);
  EXPECT_EQ(slot.first_entry, 2U);
  EXPECT_EQ(slot.num_cells, 3U);
  EXPECT_FALSE(slot.HasRemoteFaces());
  EXPECT_EQ(slot.angle_set_id, 5U);
  EXPECT_EQ(slot.tile_width, 6U);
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
  large->SetSlot(0, {2, begin, 2, CBCD_LOCAL_ONLY, 0, 32});
  large->SetSlot(1, {4, begin + 1, 2, 3, 1, 32});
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
