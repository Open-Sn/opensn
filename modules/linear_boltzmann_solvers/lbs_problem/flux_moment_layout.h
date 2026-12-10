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
 * Every block starts at an index that is a multiple of GetBlockAlignment(), the SIMD width in
 * doubles of SimdAllocator. A vector that starts on a SIMD-width boundary, such as a
 * GroupsetBlockedVector, therefore has every block on a SIMD-width boundary. To align a block, up
 * to GetBlockAlignment() - 1 pad entries come before it. There are pad entries only between blocks:
 * none in a block, none before the first block, and none after the last block. A block holds
 * exactly nodes x moments x (groups of its groupset) entries, so a solver can alias one block as a
 * vector of the groupset's unknowns. Pad entries are not unknowns. No index map gives a pad entry,
 * and pad entries must stay zero, so that a sum, a norm, or a dot product over a whole vector
 * gets no contribution from them. With one groupset there are no pad entries.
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
   * Number of entries of a whole local vector in this layout: the blocks and the pad entries
   * between them. Allocate a whole vector with this size.
   */
  std::size_t GetNumLocalDOFs() const { return block_offset_.back(); }

  /// Number of local unknowns: nodes x moments x groups. This count does not include pad entries.
  std::size_t GetNumLocalUnknowns() const { return num_local_unknowns_; }

  std::uint64_t GetNumLocalNodes() const { return num_local_nodes_; }

  unsigned int GetNumMoments() const { return num_moments_; }

  unsigned int GetNumGroups() const { return num_groups_; }

  /// Number of blocks: one per groupset, in groupset order.
  std::size_t GetNumBlocks() const { return block_offset_.size() - 1; }

  /**
   * Index in the whole vector of the first entry of block `block`. It is a multiple of
   * GetBlockAlignment().
   */
  std::size_t GetBlockOffset(std::size_t block) const
  {
    assert(block < GetNumBlocks() && "FluxMomentLayout::GetBlockOffset block out of range.");
    return block_offset_[block];
  }

  /**
   * Number of entries of block `block`: nodes x moments x (groups of its groupset). The count does
   * not include pad entries.
   */
  std::size_t GetBlockSize(std::size_t block) const
  {
    assert(block < GetNumBlocks() && "FluxMomentLayout::GetBlockSize block out of range.");
    return block_size_[block];
  }

  /**
   * Alignment of every block offset, in entries: the SIMD width in doubles, as SimdAllocator
   * uses. It is 1 when the build has no SIMD instructions.
   */
  static std::size_t GetBlockAlignment();

  /**
   * Offsets in the whole vector of blocks with the entry counts `block_sizes`, in order, followed
   * by the end of the last block, which is the whole-vector size. Each block starts at the end of
   * the previous block, rounded up to a multiple of GetBlockAlignment(). This is the only place
   * that sets the block offsets: FluxMomentLayout and GroupsetBlockedVector both use it.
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
   * Returns a copy of `values`, given in this layout, in [node][moment][group] order: the order of
   * flux-moment files and of the Python flux accessors. The copy has GetNumLocalUnknowns()
   * entries and no pad entries. Throws std::invalid_argument when `values` does not have
   * GetNumLocalDOFs() entries.
   */
  std::vector<double> ToNodeMomentGroupOrder(std::span<const double> values) const;

  /**
   * Returns a copy of `values`, given in [node][moment][group] order, in this layout, with
   * GetNumLocalDOFs() entries and zero pad entries. Throws std::invalid_argument when `values`
   * does not have GetNumLocalUnknowns() entries.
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
