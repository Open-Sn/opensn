// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/flux_moment_layout.h"
#include "framework/simd/simd_allocator.h"
#include <gtest/gtest.h>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace opensn;

TEST(FluxMomentLayoutTest, RejectsOverflowInBlockOffsets)
{
  constexpr auto max = std::numeric_limits<std::size_t>::max();
  const auto alignment = FluxMomentLayout::GetBlockAlignment();
  const std::vector<std::size_t> offset_overflow{max, 0};
  if (alignment > 1)
    EXPECT_THROW(FluxMomentLayout::ComputeBlockOffsets(offset_overflow), std::length_error);

  const std::vector<std::size_t> end_overflow{max - max % alignment, alignment};
  EXPECT_THROW(FluxMomentLayout::ComputeBlockOffsets(end_overflow), std::length_error);

  const std::vector<std::size_t> last_block{max};
  EXPECT_EQ(FluxMomentLayout::ComputeBlockOffsets(last_block), (std::vector<std::size_t>{0, max}));
}

namespace
{

constexpr std::uint64_t kNodes = 4;
constexpr unsigned int kMoments = 3;
constexpr unsigned int kGroups = 7;

/// Three groupsets of unequal sizes: groups [0, 2), [2, 5), and [5, 7).
const std::vector<FluxMomentLayout::GroupRange> kGroupsets = {{0, 2}, {2, 3}, {5, 2}};

FluxMomentLayout
MakeLayout()
{
  return {kNodes, kMoments, kGroups, kGroupsets};
}

/// The SIMD width in doubles, computed here independently of FluxMomentLayout.
std::size_t
SimdDoubles()
{
  return SimdAllocator<double>::alignment / sizeof(double);
}

/// `index` rounded up to a multiple of the SIMD width in doubles.
std::size_t
Aligned(std::size_t index)
{
  return (index + SimdDoubles() - 1) / SimdDoubles() * SimdDoubles();
}

} // namespace

TEST(FluxMomentLayoutTest, MapsEveryEntryExactlyOnce)
{
  const auto layout = MakeLayout();
  ASSERT_EQ(layout.GetNumLocalDOFs(), kNodes * kMoments * kGroups);
  ASSERT_GE(layout.GetStorageSize(), layout.GetNumLocalDOFs());

  std::vector<int> hits(layout.GetStorageSize(), 0);
  for (std::uint64_t n = 0; n < kNodes; ++n)
    for (unsigned int m = 0; m < kMoments; ++m)
      for (unsigned int g = 0; g < kGroups; ++g)
      {
        const auto index = layout.MapDOF(n, m, g);
        ASSERT_LT(index, hits.size());
        ++hits[index];
      }
  // Every entry in a block is mapped once; pad entries are not mapped.
  for (std::size_t i = 0; i < hits.size(); ++i)
  {
    bool in_block = false;
    for (std::size_t b = 0; b < layout.GetNumBlocks(); ++b)
      in_block = in_block or (i >= layout.GetBlockOffset(b) and
                              i < layout.GetBlockOffset(b) + layout.GetBlockSize(b));
    EXPECT_EQ(hits[i], in_block ? 1 : 0) << "entry " << i;
  }
}

TEST(FluxMomentLayoutTest, GroupsOfAGroupsetAreContiguous)
{
  const auto layout = MakeLayout();
  for (const auto& range : kGroupsets)
    for (std::uint64_t n = 0; n < kNodes; ++n)
      for (unsigned int m = 0; m < kMoments; ++m)
      {
        const auto first = layout.MapDOF(n, m, range.first_group);
        for (unsigned int k = 0; k < range.num_groups; ++k)
          EXPECT_EQ(layout.MapDOF(n, m, range.first_group + k), first + k);
      }
}

TEST(FluxMomentLayoutTest, MomentAndNodeStrides)
{
  const auto layout = MakeLayout();
  for (unsigned int g = 0; g < kGroups; ++g)
  {
    const auto stride = layout.GetMomentStride(g);
    for (std::uint64_t n = 0; n < kNodes; ++n)
      for (unsigned int m = 0; m + 1 < kMoments; ++m)
        EXPECT_EQ(layout.MapDOF(n, m + 1, g) - layout.MapDOF(n, m, g), stride);
    for (std::uint64_t n = 0; n + 1 < kNodes; ++n)
      EXPECT_EQ(layout.MapDOF(n + 1, 0, g) - layout.MapDOF(n, 0, g), kMoments * stride);
  }
}

TEST(FluxMomentLayoutTest, OrderIsGroupsetNodeMomentGroup)
{
  const auto layout = MakeLayout();
  EXPECT_FALSE(layout.IsNodeMomentGroupOrder());
  std::size_t block_end = 0;
  for (const auto& range : kGroupsets)
  {
    const std::size_t block_offset = Aligned(block_end);
    for (std::uint64_t n = 0; n < kNodes; ++n)
      for (unsigned int m = 0; m < kMoments; ++m)
        for (unsigned int k = 0; k < range.num_groups; ++k)
          EXPECT_EQ(layout.MapDOF(n, m, range.first_group + k),
                    block_offset + (n * kMoments + m) * range.num_groups + k);
    block_end = block_offset + kNodes * kMoments * range.num_groups;
  }
}

TEST(FluxMomentLayoutTest, BlocksFollowTheGroupsets)
{
  const auto layout = MakeLayout();
  ASSERT_EQ(layout.GetNumBlocks(), kGroupsets.size());
  std::size_t block_end = 0;
  for (std::size_t b = 0; b < kGroupsets.size(); ++b)
  {
    const auto& range = kGroupsets[b];
    EXPECT_EQ(layout.GetBlockOffset(b), Aligned(block_end));
    EXPECT_EQ(layout.GetBlockSize(b), kNodes * kMoments * range.num_groups);
    EXPECT_EQ(layout.GetBlockSizes()[b], layout.GetBlockSize(b));
    for (unsigned int k = 0; k < range.num_groups; ++k)
      EXPECT_EQ(layout.GetGroupBlock(range.first_group + k), b);
    block_end = layout.GetBlockOffset(b) + layout.GetBlockSize(b);
  }
  // No pad entries after the last block.
  EXPECT_EQ(block_end, layout.GetStorageSize());
}

TEST(FluxMomentLayoutTest, BlockIndexIsRelativeToTheGroupsetBlock)
{
  const auto layout = MakeLayout();
  for (const auto& range : kGroupsets)
    for (std::uint64_t n = 0; n < kNodes; ++n)
      for (unsigned int m = 0; m < kMoments; ++m)
        for (unsigned int k = 0; k < range.num_groups; ++k)
        {
          const auto g = range.first_group + k;
          const auto block_index = layout.MapBlockDOF(n, m, g);
          EXPECT_EQ(block_index, (n * kMoments + m) * range.num_groups + k);
          EXPECT_EQ(layout.GetBlockOffset(layout.GetGroupBlock(g)) + block_index,
                    layout.MapDOF(n, m, g));
        }
}

TEST(FluxMomentLayoutTest, SingleGroupsetIsNodeMomentGroup)
{
  const FluxMomentLayout layout(kNodes, kMoments, kGroups, {{0, kGroups}});
  EXPECT_TRUE(layout.IsNodeMomentGroupOrder());
  for (std::uint64_t n = 0; n < kNodes; ++n)
    for (unsigned int m = 0; m < kMoments; ++m)
      for (unsigned int g = 0; g < kGroups; ++g)
        EXPECT_EQ(layout.MapDOF(n, m, g), (n * kMoments + m) * kGroups + g);
}

TEST(FluxMomentLayoutTest, NodeMomentGroupOrderRoundTrip)
{
  const auto layout = MakeLayout();
  std::vector<double> ordered(layout.GetNumLocalDOFs());
  for (std::size_t k = 0; k < ordered.size(); ++k)
    ordered[k] = 0.5 + static_cast<double>(k);

  const auto mapped = layout.FromNodeMomentGroupOrder(ordered);
  ASSERT_EQ(mapped.size(), layout.GetStorageSize());
  for (std::uint64_t n = 0; n < kNodes; ++n)
    for (unsigned int m = 0; m < kMoments; ++m)
      for (unsigned int g = 0; g < kGroups; ++g)
        EXPECT_EQ(mapped[layout.MapDOF(n, m, g)], ordered[(n * kMoments + m) * kGroups + g]);

  EXPECT_EQ(layout.ToNodeMomentGroupOrder(mapped), ordered);
}

TEST(FluxMomentLayoutTest, OrderConversionRejectsWrongSize)
{
  const auto layout = MakeLayout();
  const std::vector<double> short_values(layout.GetStorageSize() - 1, 0.0);
  EXPECT_THROW(layout.ToNodeMomentGroupOrder(short_values), std::invalid_argument);
  const std::vector<double> short_ordered(layout.GetNumLocalDOFs() - 1, 0.0);
  EXPECT_THROW(layout.FromNodeMomentGroupOrder(short_ordered), std::invalid_argument);
}

TEST(FluxMomentLayoutTest, ZeroLocalNodes)
{
  const FluxMomentLayout layout(0, kMoments, kGroups, kGroupsets);
  EXPECT_EQ(layout.GetStorageSize(), 0U);
  EXPECT_EQ(layout.GetNumLocalDOFs(), 0U);
  ASSERT_EQ(layout.GetNumBlocks(), kGroupsets.size());
  for (std::size_t b = 0; b < kGroupsets.size(); ++b)
  {
    EXPECT_EQ(layout.GetBlockOffset(b), 0U);
    EXPECT_EQ(layout.GetBlockSize(b), 0U);
  }
  EXPECT_TRUE(layout.ToNodeMomentGroupOrder({}).empty());
  EXPECT_TRUE(layout.FromNodeMomentGroupOrder({}).empty());
}

TEST(FluxMomentLayoutTest, DefaultHasNoBlocks)
{
  const FluxMomentLayout layout;
  EXPECT_EQ(layout.GetNumBlocks(), 0U);
  EXPECT_TRUE(layout.GetBlockSizes().empty());
}

TEST(FluxMomentLayoutTest, RejectsGroupsetsThatDoNotPartitionTheGroups)
{
  using Ranges = std::vector<FluxMomentLayout::GroupRange>;
  // No groupset, a first groupset after group 0, a gap, an overlap, an empty groupset, a groupset
  // past the last group, and groupsets that stop short of the last group.
  const std::vector<Ranges> invalid = {
    {}, {{1, 6}}, {{0, 2}, {3, 4}}, {{0, 3}, {2, 5}}, {{0, 0}, {0, 7}}, {{0, 8}}, {{0, 2}, {2, 3}}};
  for (const auto& ranges : invalid)
    EXPECT_THROW(FluxMomentLayout(kNodes, kMoments, kGroups, ranges), std::logic_error);
}

TEST(FluxMomentLayoutTest, BlockAlignmentIsTheSimdWidth)
{
  EXPECT_EQ(FluxMomentLayout::GetBlockAlignment(), SimdDoubles());
  EXPECT_GE(FluxMomentLayout::GetBlockAlignment(), 1U);
}

TEST(FluxMomentLayoutTest, EveryBlockOffsetIsAligned)
{
  // The block sizes include both multiples and nonmultiples of the SIMD width.
  const std::vector<FluxMomentLayout::GroupRange> groupsets = {{0, 1}, {1, 3}, {4, 5}, {9, 8}};
  for (const std::uint64_t num_nodes : {1, 3, 4, 7, 8})
    for (const unsigned int num_moments : {1U, 3U, 4U})
    {
      const FluxMomentLayout layout(num_nodes, num_moments, 17, groupsets);
      std::size_t block_end = 0;
      for (std::size_t b = 0; b < layout.GetNumBlocks(); ++b)
      {
        const auto offset = layout.GetBlockOffset(b);
        EXPECT_EQ(offset % SimdDoubles(), 0U) << num_nodes << " nodes, block " << b;
        EXPECT_EQ(offset, Aligned(block_end));
        EXPECT_EQ(layout.GetBlockSize(b), num_nodes * num_moments * groupsets[b].num_groups);
        block_end = offset + layout.GetBlockSize(b);
      }
      EXPECT_EQ(layout.GetStorageSize(), block_end);
      EXPECT_EQ(layout.GetNumLocalDOFs(), num_nodes * num_moments * 17);
      EXPECT_LE(layout.GetStorageSize() - layout.GetNumLocalDOFs(),
                (layout.GetNumBlocks() - 1) * (SimdDoubles() - 1));

      // MapDOF is a bijection from (node, moment, group) onto the entries that are not pads.
      std::vector<int> hits(layout.GetStorageSize(), 0);
      for (std::uint64_t n = 0; n < num_nodes; ++n)
        for (unsigned int m = 0; m < num_moments; ++m)
          for (unsigned int g = 0; g < 17; ++g)
          {
            const auto index = layout.MapDOF(n, m, g);
            ASSERT_LT(index, hits.size());
            ++hits[index];
            EXPECT_EQ(layout.GetBlockOffset(layout.GetGroupBlock(g)) + layout.MapBlockDOF(n, m, g),
                      index);
          }
      std::size_t num_mapped = 0;
      for (const int count : hits)
      {
        EXPECT_LE(count, 1);
        num_mapped += static_cast<std::size_t>(count);
      }
      EXPECT_EQ(num_mapped, layout.GetNumLocalDOFs());
    }
}

TEST(FluxMomentLayoutTest, OneNodeOneMomentNeedsPadsWhenSimdIsWide)
{
  // Blocks of 1, 3, 5 and 8 entries: with a SIMD width of 2 or more, each block after the first
  // starts after pad entries.
  const FluxMomentLayout layout(1, 1, 17, {{0, 1}, {1, 3}, {4, 5}, {9, 8}});
  const std::vector<std::size_t> expected_offsets = {
    0, Aligned(1), Aligned(Aligned(1) + 3), Aligned(Aligned(Aligned(1) + 3) + 5)};
  for (std::size_t b = 0; b < expected_offsets.size(); ++b)
    EXPECT_EQ(layout.GetBlockOffset(b), expected_offsets[b]);
  if (SimdDoubles() > 1)
    EXPECT_GT(layout.GetStorageSize(), layout.GetNumLocalDOFs());
  EXPECT_EQ(FluxMomentLayout::ComputeBlockOffsets(layout.GetBlockSizes()),
            (std::vector<std::size_t>{expected_offsets[0],
                                      expected_offsets[1],
                                      expected_offsets[2],
                                      expected_offsets[3],
                                      expected_offsets[3] + 8}));
}

TEST(FluxMomentLayoutTest, OrderConversionsSkipAndZeroThePads)
{
  const FluxMomentLayout layout(3, 1, 9, {{0, 1}, {1, 3}, {4, 5}});
  std::vector<double> ordered(layout.GetNumLocalDOFs());
  for (std::size_t k = 0; k < ordered.size(); ++k)
    ordered[k] = 1.0 + static_cast<double>(k);
  const auto mapped = layout.FromNodeMomentGroupOrder(ordered);
  ASSERT_EQ(mapped.size(), layout.GetStorageSize());
  std::vector<bool> is_mapped(mapped.size(), false);
  for (std::uint64_t n = 0; n < 3; ++n)
    for (unsigned int g = 0; g < 9; ++g)
      is_mapped[layout.MapDOF(n, 0, g)] = true;
  for (std::size_t i = 0; i < mapped.size(); ++i)
    if (not is_mapped[i])
      EXPECT_EQ(mapped[i], 0.0) << "pad entry " << i;

  auto with_pads = mapped;
  for (std::size_t i = 0; i < with_pads.size(); ++i)
    if (not is_mapped[i])
      with_pads[i] = -1.0;
  EXPECT_EQ(layout.ToNodeMomentGroupOrder(with_pads), ordered);
}
