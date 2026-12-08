// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/flux_moment_layout.h"
#include "framework/simd/simd_allocator.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

using ScopedBlockOverride = GroupsetBlockedVector::ScopedBlockOverride;

/// Three blocks, the middle one empty, as on a groupset whose block a rank does not hold.
const std::vector<std::size_t> kBlockSizes = {3, 0, 5};

/// Fills the blocks of `vector` with 1, 2, 3, ... in storage order. The pad entries stay zero.
void
FillWithIndices(GroupsetBlockedVector& vector)
{
  double value = 1.0;
  for (std::size_t b = 0; b < vector.GetNumBlocks(); ++b)
    for (auto& entry : vector.Block(b))
      entry = value++;
}

/// `index` rounded up to a multiple of the block alignment, computed here independently.
std::size_t
Aligned(std::size_t index)
{
  const std::size_t alignment = SimdAllocator<double>::alignment / sizeof(double);
  return (index + alignment - 1) / alignment * alignment;
}

/// True when whole-vector index `index` of `vector` is in no block.
bool
IsPad(const GroupsetBlockedVector& vector, std::size_t index)
{
  for (std::size_t b = 0; b < vector.GetNumBlocks(); ++b)
    if (index >= vector.GetBlockOffset(b) and
        index < vector.GetBlockOffset(b) + vector.GetBlockSize(b))
      return false;
  return true;
}

} // namespace

TEST(GroupsetBlockedVectorTest, ResizeSetsBlocksAndZeroes)
{
  GroupsetBlockedVector vector(kBlockSizes);
  ASSERT_EQ(vector.GetNumBlocks(), 3U);
  EXPECT_EQ(vector.Size(), Aligned(3) + 5);
  EXPECT_FALSE(vector.Empty());
  EXPECT_EQ(vector.GetBlockOffset(0), 0U);
  EXPECT_EQ(vector.GetBlockOffset(1), Aligned(3));
  EXPECT_EQ(vector.GetBlockOffset(2), Aligned(3));
  for (std::size_t b = 0; b < kBlockSizes.size(); ++b)
  {
    EXPECT_EQ(vector.GetBlockSize(b), kBlockSizes[b]);
    EXPECT_EQ(vector.Block(b).size(), kBlockSizes[b]);
    EXPECT_EQ(vector.OwnedBlock(b).data(), vector.Data().data() + vector.GetBlockOffset(b));
  }
  for (const double value : std::as_const(vector).Data())
    EXPECT_EQ(value, 0.0);
  EXPECT_FALSE(vector.IsRedirected());
}

TEST(GroupsetBlockedVectorTest, GenerationChangesOnlyWithTheBlocks)
{
  GroupsetBlockedVector vector;
  EXPECT_EQ(vector.GetNumBlocks(), 0U);
  EXPECT_TRUE(vector.Empty());

  vector.Resize(kBlockSizes);
  const auto generation = vector.GetGeneration();
  const double* address = vector.Data().data();

  // The same block sizes keep the buffer and the generation, and zero the entries.
  FillWithIndices(vector);
  vector.Resize(kBlockSizes);
  EXPECT_EQ(vector.GetGeneration(), generation);
  EXPECT_EQ(vector.Data().data(), address);
  for (const double value : std::as_const(vector).Data())
    EXPECT_EQ(value, 0.0);

  // Moving entries between blocks changes the generation even at the same total size.
  vector.Resize({5, 0, 3});
  EXPECT_NE(vector.GetGeneration(), generation);
}

TEST(GroupsetBlockedVectorTest, WholeVectorOperationsKeepTheBuffer)
{
  GroupsetBlockedVector vector(kBlockSizes);
  const auto generation = vector.GetGeneration();
  const double* address = vector.Data().data();

  vector.Fill(2.0);
  vector.Scale(-1.5);
  const auto data = std::as_const(vector).Data();
  for (std::size_t i = 0; i < data.size(); ++i)
    EXPECT_EQ(data[i], IsPad(vector, i) ? 0.0 : -3.0) << "entry " << i;

  // Assign copies the block entries only; the pad entries stay zero.
  std::vector<double> values(vector.Size());
  for (std::size_t i = 0; i < values.size(); ++i)
    values[i] = 0.25 * static_cast<double>(i + 1);
  vector.Assign(values);
  std::vector<double> expected = values;
  for (std::size_t i = 0; i < expected.size(); ++i)
    if (IsPad(vector, i))
      expected[i] = 0.0;
  EXPECT_EQ(std::vector<double>(vector.Data().begin(), vector.Data().end()), expected);

  // Assigning the vector its own buffer leaves it unchanged.
  vector.Assign(std::as_const(vector).Data());
  EXPECT_EQ(std::vector<double>(vector.Data().begin(), vector.Data().end()), expected);

  EXPECT_EQ(vector.Data().data(), address);
  EXPECT_EQ(vector.GetGeneration(), generation);

  const std::vector<double> short_values(vector.Size() - 1, 0.0);
  EXPECT_THROW(vector.Assign(short_values), std::invalid_argument);
}

TEST(GroupsetBlockedVectorTest, WritableOverrideRedirectsTheBlock)
{
  GroupsetBlockedVector vector(kBlockSizes);
  FillWithIndices(vector);
  const std::vector<double> owned(vector.Data().begin(), vector.Data().end());
  std::vector<double> target(kBlockSizes[2], -1.0);
  {
    const ScopedBlockOverride guard(vector, 2, std::span<double>(target));
    EXPECT_TRUE(vector.IsRedirected());
    EXPECT_EQ(vector.Block(2).data(), target.data());
    EXPECT_EQ(std::as_const(vector).Block(2).data(), target.data());
    EXPECT_EQ(vector.OwnedBlock(2).data(), vector.OwnedBlock(0).data() + vector.GetBlockOffset(2));
    // Other blocks are not redirected.
    EXPECT_EQ(vector.Block(0).data(), vector.OwnedBlock(0).data());

    // Writes through the block reach the target, not the owned storage.
    for (auto& value : vector.Block(2))
      value = 7.0;
    for (const double value : target)
      EXPECT_EQ(value, 7.0);

    // Whole-vector access would see stale owned storage, so it is rejected.
    EXPECT_THROW(vector.Data(), std::logic_error);
    EXPECT_THROW(std::as_const(vector).Data(), std::logic_error);
    EXPECT_THROW(vector.Fill(0.0), std::logic_error);
    EXPECT_THROW(vector.Scale(2.0), std::logic_error);
    EXPECT_THROW(vector.Assign(owned), std::logic_error);
    EXPECT_THROW(vector.Resize(kBlockSizes), std::logic_error);
  }
  EXPECT_FALSE(vector.IsRedirected());
  EXPECT_EQ(vector.Block(2).data(), vector.OwnedBlock(2).data());
  EXPECT_EQ(std::vector<double>(vector.Data().begin(), vector.Data().end()), owned);
}

TEST(GroupsetBlockedVectorTest, ReadOnlyOverrideRejectsMutableAccess)
{
  GroupsetBlockedVector vector(kBlockSizes);
  const std::vector<double> target(kBlockSizes[0], 4.0);
  {
    const ScopedBlockOverride guard(vector, 0, std::span<const double>(target));
    EXPECT_EQ(std::as_const(vector).Block(0).data(), target.data());
    EXPECT_THROW(vector.Block(0), std::logic_error);
    EXPECT_THROW(GroupsetBlockedSpan<double>{vector}, std::logic_error);
    const GroupsetBlockedSpan<const double> blocks(std::as_const(vector));
    EXPECT_EQ(blocks.Block(0).data(), target.data());
    // A read-only redirect of one block does not affect the others.
    EXPECT_EQ(vector.Block(2).data(), vector.OwnedBlock(2).data());
  }
  EXPECT_EQ(vector.Block(0).data(), vector.OwnedBlock(0).data());
}

TEST(GroupsetBlockedVectorTest, OverrideIsReleasedWhenAnExceptionUnwinds)
{
  GroupsetBlockedVector vector(kBlockSizes);
  std::vector<double> target(kBlockSizes[2], 0.0);
  EXPECT_THROW(
    {
      const ScopedBlockOverride guard(vector, 2, std::span<double>(target));
      throw std::runtime_error("failure inside an operator application");
    },
    std::runtime_error);
  EXPECT_FALSE(vector.IsRedirected());
  EXPECT_EQ(vector.Block(2).data(), vector.OwnedBlock(2).data());
  EXPECT_NO_THROW(vector.Data());
}

TEST(GroupsetBlockedVectorTest, NestedOverridesRestoreInReverseOrder)
{
  GroupsetBlockedVector vector(kBlockSizes);
  std::vector<double> outer(kBlockSizes[0], 1.0);
  const std::vector<double> inner(kBlockSizes[0], 2.0);
  {
    const ScopedBlockOverride outer_guard(vector, 0, std::span<double>(outer));
    {
      const ScopedBlockOverride inner_guard(vector, 0, std::span<const double>(inner));
      EXPECT_EQ(std::as_const(vector).Block(0).data(), inner.data());
      EXPECT_THROW(vector.Block(0), std::logic_error);
    }
    // The outer, writable redirect is back.
    EXPECT_TRUE(vector.IsRedirected());
    EXPECT_EQ(vector.Block(0).data(), outer.data());
  }
  EXPECT_FALSE(vector.IsRedirected());
  EXPECT_EQ(vector.Block(0).data(), vector.OwnedBlock(0).data());
}

TEST(GroupsetBlockedVectorTest, OverrideRejectsAMismatchedTarget)
{
  GroupsetBlockedVector vector(kBlockSizes);
  std::vector<double> wrong_size(kBlockSizes[2] + 1, 0.0);
  EXPECT_THROW(ScopedBlockOverride(vector, 2, std::span<double>(wrong_size)),
               std::invalid_argument);
  EXPECT_THROW(ScopedBlockOverride(vector, 3, std::span<double>(wrong_size)),
               std::invalid_argument);
  EXPECT_FALSE(vector.IsRedirected());
  EXPECT_EQ(vector.Block(2).data(), vector.OwnedBlock(2).data());
}

TEST(GroupsetBlockedVectorTest, EmptyBlocksCanBeRedirected)
{
  // A rank without cells has empty blocks; solvers still install their overrides there.
  GroupsetBlockedVector vector(std::vector<std::size_t>{0, 0});
  EXPECT_TRUE(vector.Empty());
  {
    const ScopedBlockOverride guard(vector, 1, std::span<double>());
    EXPECT_TRUE(vector.IsRedirected());
    EXPECT_TRUE(vector.Block(1).empty());
  }
  EXPECT_FALSE(vector.IsRedirected());
  EXPECT_TRUE(vector.Data().empty());
}

TEST(GroupsetBlockedVectorTest, ReserveTailKeepsTheBlocks)
{
  GroupsetBlockedVector vector(kBlockSizes);
  FillWithIndices(vector);
  const std::vector<double> values(vector.Data().begin(), vector.Data().end());
  const auto generation = vector.GetGeneration();
  EXPECT_EQ(vector.GetTailCapacity(), 0U);

  vector.ReserveTail(4);
  EXPECT_EQ(vector.GetTailCapacity(), 4U);
  EXPECT_NE(vector.GetGeneration(), generation);
  EXPECT_EQ(std::vector<double>(vector.Data().begin(), vector.Data().end()), values);
  for (std::size_t b = 0; b < kBlockSizes.size(); ++b)
    EXPECT_EQ(vector.OwnedBlock(b).data(), vector.Data().data() + vector.GetBlockOffset(b));
  const auto with_tail = vector.OwnedBlockWithTail(2, 4);
  ASSERT_EQ(with_tail.size(), kBlockSizes[2] + 4);
  EXPECT_EQ(with_tail.data(), vector.OwnedBlock(2).data());
  for (std::size_t i = kBlockSizes[2]; i < with_tail.size(); ++i)
    EXPECT_EQ(with_tail[i], 0.0);

  // A capacity that suffices keeps the buffer, the generation, and the tail contents.
  with_tail.back() = 7.0;
  const auto reserved_generation = vector.GetGeneration();
  const double* address = vector.Data().data();
  vector.ReserveTail(4);
  vector.ReserveTail(2);
  vector.ReserveTail(0);
  EXPECT_EQ(vector.GetTailCapacity(), 4U);
  EXPECT_EQ(vector.GetGeneration(), reserved_generation);
  EXPECT_EQ(vector.Data().data(), address);
  EXPECT_EQ(vector.OwnedBlockWithTail(2, 4).back(), 7.0);
}

TEST(GroupsetBlockedVectorTest, WholeVectorOperationsExcludeTheTail)
{
  GroupsetBlockedVector vector(kBlockSizes);
  vector.ReserveTail(3);
  const auto with_tail = vector.OwnedBlockWithTail(2, 3);
  const auto tail = with_tail.subspan(kBlockSizes[2]);
  std::fill(tail.begin(), tail.end(), -1.0);

  EXPECT_EQ(vector.Size(), Aligned(3) + 5);
  EXPECT_FALSE(vector.Empty());
  EXPECT_EQ(vector.Data().size(), Aligned(3) + 5);
  EXPECT_EQ(std::as_const(vector).Data().size(), Aligned(3) + 5);

  vector.Fill(2.0);
  vector.Scale(3.0);
  vector.Assign(std::vector<double>(vector.Size(), 5.0));
  EXPECT_THROW(vector.Assign(std::vector<double>(vector.Size() + 3, 5.0)), std::invalid_argument);
  for (const double value : tail)
    EXPECT_EQ(value, -1.0);

  // Only a tail, no blocks: the vector is empty.
  GroupsetBlockedVector empty(std::vector<std::size_t>{0, 0});
  empty.ReserveTail(2);
  EXPECT_TRUE(empty.Empty());
  EXPECT_TRUE(empty.Data().empty());
  EXPECT_EQ(empty.OwnedBlockWithTail(1, 2).size(), 2U);
}

TEST(GroupsetBlockedVectorTest, ResizeKeepsTheTailCapacity)
{
  GroupsetBlockedVector vector(kBlockSizes);
  vector.ReserveTail(3);
  vector.OwnedBlockWithTail(2, 3).back() = 1.0;

  vector.Resize({2, 6});
  EXPECT_EQ(vector.Size(), Aligned(2) + 6);
  EXPECT_EQ(vector.GetTailCapacity(), 3U);
  for (const double value : vector.OwnedBlockWithTail(1, 3))
    EXPECT_EQ(value, 0.0);
}

TEST(GroupsetBlockedVectorTest, OnlyTheLastBlockExtendsIntoTheTail)
{
  GroupsetBlockedVector vector(kBlockSizes);
  vector.ReserveTail(2);
  EXPECT_THROW(vector.OwnedBlockWithTail(0, 1), std::invalid_argument);
  EXPECT_THROW(vector.OwnedBlockWithTail(1, 1), std::invalid_argument);
  EXPECT_THROW(vector.OwnedBlockWithTail(2, 3), std::invalid_argument);
  EXPECT_THROW(vector.OwnedBlockWithTail(3, 0), std::invalid_argument);
  // Without a tail, every block is its owned storage.
  for (std::size_t b = 0; b < kBlockSizes.size(); ++b)
  {
    EXPECT_EQ(vector.OwnedBlockWithTail(b, 0).data(), vector.OwnedBlock(b).data());
    EXPECT_EQ(vector.OwnedBlockWithTail(b, 0).size(), kBlockSizes[b]);
  }
}

TEST(GroupsetBlockedVectorTest, ReserveTailRejectsARedirectedVector)
{
  GroupsetBlockedVector vector(kBlockSizes);
  std::vector<double> target(kBlockSizes[0], 0.0);
  {
    const ScopedBlockOverride guard(vector, 0, std::span<double>(target));
    EXPECT_THROW(vector.ReserveTail(2), std::logic_error);
    EXPECT_EQ(vector.GetTailCapacity(), 0U);
    // The owned storage and tail stay reachable while a block is redirected.
    EXPECT_EQ(vector.OwnedBlockWithTail(2, 0).data(), vector.OwnedBlock(2).data());
  }
  vector.ReserveTail(2);
  EXPECT_EQ(vector.GetTailCapacity(), 2U);
}

TEST(GroupsetBlockedSpanTest, BlocksOfABufferFollowTheLayout)
{
  // Three groupsets of unequal sizes: groups [0, 2), [2, 5), and [5, 7).
  constexpr std::uint64_t num_nodes = 4;
  constexpr unsigned int num_moments = 3;
  const FluxMomentLayout layout(num_nodes, num_moments, 7, {{0, 2}, {2, 3}, {5, 2}});
  std::vector<double> buffer(layout.GetNumLocalDOFs());
  for (std::size_t i = 0; i < buffer.size(); ++i)
    buffer[i] = static_cast<double>(i);

  const GroupsetBlockedSpan<double> blocks(buffer, layout);
  ASSERT_EQ(blocks.GetNumBlocks(), layout.GetNumBlocks());
  for (std::size_t b = 0; b < layout.GetNumBlocks(); ++b)
  {
    EXPECT_EQ(blocks.Block(b).data(), buffer.data() + layout.GetBlockOffset(b));
    EXPECT_EQ(blocks.Block(b).size(), layout.GetBlockSize(b));
  }

  // A block-relative index into a group's block reads the entry of the whole-vector index.
  const auto group_blocks = blocks.GetGroupBlocks(layout);
  ASSERT_EQ(group_blocks.size(), 7U);
  for (std::uint64_t n = 0; n < num_nodes; ++n)
    for (unsigned int m = 0; m < num_moments; ++m)
      for (unsigned int g = 0; g < 7; ++g)
        EXPECT_EQ(group_blocks[g][layout.MapBlockDOF(n, m, g)], buffer[layout.MapDOF(n, m, g)]);

  const GroupsetBlockedSpan<const double> read_only(blocks);
  EXPECT_EQ(read_only.Block(1).data(), blocks.Block(1).data());

  // Both views are copyable values: copies hold the same blocks.
  GroupsetBlockedSpan<double> copy;
  copy = blocks;
  GroupsetBlockedSpan<const double> read_only_copy;
  read_only_copy = read_only;
  EXPECT_EQ(copy.Block(2).data(), blocks.Block(2).data());
  EXPECT_EQ(read_only_copy.Block(2).data(), blocks.Block(2).data());

  std::vector<double> short_buffer(buffer.size() - 1);
  EXPECT_THROW(GroupsetBlockedSpan<double>(short_buffer, layout), std::invalid_argument);
  const FluxMomentLayout other_layout(num_nodes, num_moments, 7, {{0, 7}});
  EXPECT_THROW(blocks.GetGroupBlocks(other_layout), std::invalid_argument);
}

TEST(GroupsetBlockedSpanTest, CapturesTheCurrentBlocksOfAVector)
{
  GroupsetBlockedVector vector(kBlockSizes);
  std::vector<double> target(kBlockSizes[2], 0.0);
  const ScopedBlockOverride guard(vector, 2, std::span<double>(target));
  const GroupsetBlockedSpan<double> blocks(vector);
  ASSERT_EQ(blocks.GetNumBlocks(), kBlockSizes.size());
  EXPECT_EQ(blocks.Block(0).data(), vector.OwnedBlock(0).data());
  EXPECT_EQ(blocks.Block(2).data(), target.data());
}

TEST(GroupsetBlockedVectorTest, BlocksStartOnSimdBoundariesAndPadsStayZero)
{
  // Groupsets of 1, 3, 5 and 8 groups with one node and one moment: every block after the first
  // needs pad entries before it at any SIMD width of 2 or more.
  const std::vector<std::size_t> block_sizes = {1, 3, 5, 8, 0, 2};
  GroupsetBlockedVector vector(block_sizes);
  ASSERT_EQ(vector.GetNumBlocks(), block_sizes.size());
  std::size_t end = 0;
  for (std::size_t b = 0; b < block_sizes.size(); ++b)
  {
    EXPECT_EQ(vector.GetBlockOffset(b), Aligned(end)) << "block " << b;
    EXPECT_EQ(vector.GetBlockSize(b), block_sizes[b]);
    // The buffer starts on a SIMD-width boundary, so every block does too.
    const auto block = vector.OwnedBlock(b);
    void* storage = block.data();
    const auto bytes = block.size_bytes();
    auto space = bytes;
    EXPECT_EQ(std::align(SimdAllocator<double>::alignment, bytes, storage, space), block.data())
      << "block " << b;
    end = vector.GetBlockOffset(b) + block_sizes[b];
  }
  // No pad entries after the last block.
  EXPECT_EQ(vector.Size(), end);
  EXPECT_EQ(vector.Size(), FluxMomentLayout::ComputeBlockOffsets(block_sizes).back());

  // Every whole-vector operation keeps the pad entries zero.
  vector.Fill(3.0);
  vector.Scale(-2.0);
  std::vector<double> values(vector.Size(), 4.0);
  const auto check = [&vector](double block_value)
  {
    const auto data = std::as_const(vector).Data();
    for (std::size_t i = 0; i < data.size(); ++i)
      EXPECT_EQ(data[i], IsPad(vector, i) ? 0.0 : block_value) << "entry " << i;
  };
  check(-6.0);
  vector.Assign(values);
  check(4.0);
  vector.ReserveTail(5);
  check(4.0);
  vector.Resize(block_sizes);
  check(0.0);
}

TEST(GroupsetBlockedVectorTest, BlockViewsHaveTheExactBlockSize)
{
  // A solver aliases one block as a vector of its groupset's unknowns, so a block view must not
  // include pad entries.
  const std::vector<std::size_t> block_sizes = {3, 5, 1};
  GroupsetBlockedVector vector(block_sizes);
  vector.ReserveTail(2);
  for (std::size_t b = 0; b < block_sizes.size(); ++b)
  {
    EXPECT_EQ(vector.Block(b).size(), block_sizes[b]);
    EXPECT_EQ(vector.OwnedBlock(b).size(), block_sizes[b]);
    EXPECT_EQ(vector.ConstBlocks().Block(b).size(), block_sizes[b]);
    std::vector<double> exact(block_sizes[b], 1.0);
    std::vector<double> with_pad(Aligned(block_sizes[b]) + 1, 1.0);
    EXPECT_NO_THROW(ScopedBlockOverride(vector, b, std::span<double>(exact)));
    EXPECT_THROW(ScopedBlockOverride(vector, b, std::span<double>(with_pad)),
                 std::invalid_argument);
  }
  // The tail follows the last block directly.
  const auto with_tail = vector.OwnedBlockWithTail(2, 2);
  EXPECT_EQ(with_tail.data(), vector.OwnedBlock(2).data());
  EXPECT_EQ(with_tail.size(), block_sizes[2] + 2);
}

// Every call that gives write access to a block gives it a new content token, and a const access
// keeps it. A device copy that stores the token would otherwise keep stale values.
TEST(GroupsetBlockedVectorTest, EveryWriteAccessGivesANewToken)
{
  GroupsetBlockedVector vector(kBlockSizes);
  const auto& as_const = vector;
  std::vector<std::uint64_t> seen;
  const auto expect_new = [&](std::size_t block, const char* operation)
  {
    const auto token = vector.GetBlockRevision(block);
    EXPECT_NE(token, 0U) << operation;
    EXPECT_EQ(std::ranges::count(seen, token), 0) << operation;
    seen.push_back(token);
  };
  for (std::size_t b = 0; b < vector.GetNumBlocks(); ++b)
    expect_new(b, "Resize");

  const auto token = vector.GetBlockRevision(2);
  (void)as_const.Block(2);
  (void)as_const.Data();
  (void)as_const.ConstBlocks();
  (void)as_const.OwnedBlock(2);
  EXPECT_EQ(vector.GetBlockRevision(2), token);

  (void)vector.Block(2);
  expect_new(2, "Block");
  (void)vector.OwnedBlock(2);
  expect_new(2, "OwnedBlock");
  (void)vector.OwnedBlockWithTail(2, 0);
  expect_new(2, "OwnedBlockWithTail");
  // A whole-vector access touches every block.
  const auto other = vector.GetBlockRevision(0);
  (void)vector.Data();
  expect_new(2, "Data");
  EXPECT_NE(vector.GetBlockRevision(0), other);
  (void)vector.Blocks();
  expect_new(2, "Blocks");
  vector.Fill(1.0);
  expect_new(2, "Fill");
  vector.Scale(2.0);
  expect_new(2, "Scale");
  vector.Assign(std::vector<double>(vector.Size(), 3.0));
  expect_new(2, "Assign");
  vector.ReserveTail(4);
  expect_new(2, "ReserveTail");
  vector.Resize(kBlockSizes);
  expect_new(2, "Resize again");

  // A redirected block has no token; the end of the override gives a new one.
  std::vector<double> target(5, 0.0);
  {
    ScopedBlockOverride override(vector, 2, std::span<const double>(target));
    EXPECT_EQ(vector.GetBlockRevision(2), 0U);
  }
  expect_new(2, "override removal");
}

// CopyBlockFrom copies the values and the token, so a device copy of the source block is valid for
// the destination. A redirected destination keeps no token.
TEST(GroupsetBlockedVectorTest, CopyBlockFromKeepsTheToken)
{
  GroupsetBlockedVector source(kBlockSizes), destination(kBlockSizes);
  FillWithIndices(source);
  destination.CopyBlockFrom(source, 2);
  EXPECT_EQ(destination.GetBlockRevision(2), source.GetBlockRevision(2));
  EXPECT_NE(destination.GetBlockRevision(0), source.GetBlockRevision(0));
  const auto from = std::as_const(source).Block(2);
  const auto to = std::as_const(destination).Block(2);
  EXPECT_TRUE(std::ranges::equal(from, to));
  EXPECT_EQ(std::as_const(destination).Block(0)[0], 0.0);

  std::vector<double> target(5, 0.0);
  {
    ScopedBlockOverride override(destination, 2, std::span<double>(target));
    destination.CopyBlockFrom(source, 2);
    EXPECT_EQ(destination.GetBlockRevision(2), 0U);
    EXPECT_TRUE(std::ranges::equal(target, from));
  }
  GroupsetBlockedVector other({3, 0, 4});
  EXPECT_THROW(other.CopyBlockFrom(source, 2), std::invalid_argument);
}
