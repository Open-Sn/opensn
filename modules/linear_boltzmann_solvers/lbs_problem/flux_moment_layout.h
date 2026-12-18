// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace opensn
{

/**
 * Index map of the local flux-moment vectors: the scalar flux moments, the source moments, the
 * external source moments, the uncollided flux moments, and any temporary with the same size.
 *
 * The map takes a local node index, a moment index, and a group index. It is the only description
 * of the storage order, so code that indexes these vectors must go through it rather than assume
 * an order.
 *
 * The map guarantees one property: at a fixed node and moment, consecutive groups of one groupset
 * are stored at consecutive indices. A pointer to the first group of a groupset therefore addresses
 * every group of that groupset. Groups of different groupsets have no defined relative position.
 *
 * The storage order is [groupset][node][moment][group in groupset]: each groupset owns one
 * contiguous block of nodes x moments x (groups of the groupset) entries, and the blocks follow the
 * groupset order. Local nodes are numbered cell by cell, so a block is also in [cell][node] order.
 * With one groupset this is [node][moment][group].
 *
 * Each block starts at a multiple of the SIMD width in doubles (GetBlockAlignment()).
 * With SIMD-aligned storage, such as GroupsetBlockedVector, each block is aligned.
 * Up to GetBlockAlignment() - 1 zero pad entries sit between blocks. Index maps skip
 * these entries, and the zeros contribute nothing to whole-vector norms and dot products.
 * Each block contains only its groupset's unknowns, so a solver can alias it directly.
 *
 * MapDOF gives the index in the whole vector. MapBlockDOF gives the index within the block of the
 * group's groupset, for code that holds one block, such as a GroupsetBlockedVector block. The
 * index in the whole vector is the block-relative index plus GetBlockOffset of that block.
 */
class FluxMomentLayout
{
public:
  /// The groups of one groupset.
  struct GroupRange
  {
    unsigned int first_group = 0;
    unsigned int num_groups = 0;
  };

  FluxMomentLayout() = default;

  /**
   * Builds the map for `num_local_nodes` nodes, `num_moments` moments, and `num_groups` groups.
   * `groupsets` must partition the groups consecutively starting at group 0, in order; otherwise
   * throws std::logic_error.
   */
  FluxMomentLayout(std::uint64_t num_local_nodes,
                   unsigned int num_moments,
                   unsigned int num_groups,
                   const std::vector<GroupRange>& groupsets);

  /**
   * Return the entry count for allocating a whole local vector.
   *
   * \return Number of block entries and intervening padding.
   */
  std::size_t GetStorageSize() const { return block_offset_.back(); }

  /**
   * Count the local flux-moment unknowns.
   *
   * \return Product of the node, moment, and group counts, excluding padding.
   */
  std::size_t GetNumLocalDOFs() const { return num_local_unknowns_; }

  std::uint64_t GetNumLocalNodes() const { return num_local_nodes_; }

  unsigned int GetNumMoments() const { return num_moments_; }

  unsigned int GetNumGroups() const { return num_groups_; }

  /// Number of blocks: one per groupset, in groupset order.
  std::size_t GetNumBlocks() const { return block_offset_.size() - 1; }

  /**
   * Locate a groupset block in the whole vector.
   *
   * \param block Valid zero-based groupset block index.
   * \return Starting offset, a multiple of GetBlockAlignment().
   */
  std::size_t GetBlockOffset(std::size_t block) const
  {
    assert(block < GetNumBlocks() && "FluxMomentLayout::GetBlockOffset block out of range.");
    return block_offset_[block];
  }

  /**
   * Count the entries in a groupset block.
   *
   * \param block Valid zero-based groupset block index.
   * \return Product of the node, moment, and groupset group counts, excluding padding.
   */
  std::size_t GetBlockSize(std::size_t block) const
  {
    assert(block < GetNumBlocks() && "FluxMomentLayout::GetBlockSize block out of range.");
    return block_size_[block];
  }

  /**
   * Return the alignment of each block offset.
   *
   * \return SIMD width in doubles, as used by SimdAllocator, or 1 in a build without SIMD
   * instructions.
   */
  static std::size_t GetBlockAlignment();

  /**
   * Compute the aligned offsets of groupset blocks.
   *
   * Each block starts at the end of the previous block, rounded up to a multiple of
   * GetBlockAlignment().
   * FluxMomentLayout and GroupsetBlockedVector both use these offsets.
   *
   * \param block_sizes Entry count of each block, in order.
   * \return Block offsets followed by the end of the last block, which is the whole-vector size.
   * \throw std::length_error If aligned offsets exceed the index range.
   */
  static std::vector<std::size_t> ComputeBlockOffsets(std::span<const std::size_t> block_sizes);

  /// Entry count of every block, in block order.
  std::vector<std::size_t> GetBlockSizes() const;

  /// Block that holds group `group`: the index of its groupset.
  std::size_t GetGroupBlock(std::uint64_t group) const
  {
    assert(group < num_groups_ && "FluxMomentLayout::GetGroupBlock group index out of range.");
    return group_block_[group];
  }

  /// Index of local node `node`, moment `moment`, and group `group`.
  std::size_t MapDOF(std::uint64_t node, std::uint64_t moment, std::uint64_t group) const
  {
    assert(node < num_local_nodes_ && "FluxMomentLayout::MapDOF node index out of range.");
    assert(moment < num_moments_ && "FluxMomentLayout::MapDOF moment index out of range.");
    assert(group < num_groups_ && "FluxMomentLayout::MapDOF group index out of range.");
    return group_base_[group] + (node * num_moments_ + moment) * group_stride_[group];
  }

  /**
   * Index of local node `node`, moment `moment`, and group `group` within the block of the group's
   * groupset, GetGroupBlock(group). Equals MapDOF minus GetBlockOffset of that block.
   */
  std::size_t MapBlockDOF(std::uint64_t node, std::uint64_t moment, std::uint64_t group) const
  {
    assert(node < num_local_nodes_ && "FluxMomentLayout::MapBlockDOF node index out of range.");
    assert(moment < num_moments_ && "FluxMomentLayout::MapBlockDOF moment index out of range.");
    assert(group < num_groups_ && "FluxMomentLayout::MapBlockDOF group index out of range.");
    return group_block_base_[group] + (node * num_moments_ + moment) * group_stride_[group];
  }

  /**
   * Distance between the indices of consecutive moments of `group` at one node. The distance
   * between consecutive nodes is this value times the number of moments.
   */
  std::size_t GetMomentStride(std::uint64_t group) const
  {
    assert(group < num_groups_ && "FluxMomentLayout::GetMomentStride group index out of range.");
    return group_stride_[group];
  }

  /**
   * True when the layout is [node][moment][group] order, the order of the flux-moment unknown
   * manager. This holds for a single groupset. Code that indexes these vectors through that unknown
   * manager, such as PWLD ghost communication, requires it.
   */
  bool IsNodeMomentGroupOrder() const { return node_moment_group_order_; }

  /**
   * Copy flux moments into node, moment, and group order.
   *
   * Flux-moment files and Python flux accessors use this order.
   *
   * \param values Input in this layout, with GetStorageSize() entries.
   * \return Copy in node, moment, and group order with GetNumLocalDOFs() entries and no
   * padding.
   * \throw std::invalid_argument If values has a different size.
   */
  std::vector<double> ToNodeMomentGroupOrder(std::span<const double> values) const;

  /**
   * Copy flux moments into this layout.
   *
   * \param values Input in node, moment, and group order, with GetNumLocalDOFs() entries.
   * \return Copy in this layout with GetStorageSize() entries and zero padding.
   * \throw std::invalid_argument If values has a different size.
   */
  std::vector<double> FromNodeMomentGroupOrder(std::span<const double> values) const;

private:
  std::uint64_t num_local_nodes_ = 0;
  unsigned int num_moments_ = 0;
  unsigned int num_groups_ = 0;
  std::size_t num_local_unknowns_ = 0;
  bool node_moment_group_order_ = true;
  /// Index of node 0, moment 0 for each group.
  std::vector<std::size_t> group_base_;
  /// Moment stride for each group.
  std::vector<std::size_t> group_stride_;
  /// Block of each group.
  std::vector<std::size_t> group_block_;
  /// Index of node 0, moment 0 for each group, within its block.
  std::vector<std::size_t> group_block_base_;
  /// Offset of each block, followed by the whole-vector size. See ComputeBlockOffsets.
  std::vector<std::size_t> block_offset_{0};
  /// Entry count of each block, without pad entries.
  std::vector<std::size_t> block_size_;
};

} // namespace opensn
