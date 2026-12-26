// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/simd/simd_allocator.h"
#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <type_traits>
#include <vector>

namespace opensn
{

class FluxMomentLayout;
template <typename T>
class GroupsetBlockedSpan;

/**
 * Owner of a local flux-moment vector, such as the scalar flux or the source moments: one
 * contiguous buffer split into blocks, one per groupset, in the order of FluxMomentLayout.
 *
 * The buffer and each block start on a SIMD-width boundary. Block offsets follow
 * FluxMomentLayout::ComputeBlockOffsets. Up to FluxMomentLayout::GetBlockAlignment() - 1 pad
 * entries come before each block after the first. Resize zeros the pad entries. Fill and Assign
 * preserve them, and Scale keeps them zero for a finite factor. Code that writes through Data
 * must also preserve zero padding.
 *
 * Block(b) returns the current storage of block b. That is the owned storage, unless a
 * ScopedBlockOverride redirects the block to other memory of the same size for the guard's
 * lifetime, for example to let a transport sweep write directly into a solver's vector. Code that
 * can run while a block is redirected must fetch the block with Block when it uses it and must not
 * keep the span across calls. A read-only override makes the mutable Block throw, so code that only
 * reads a block must use the const overload.
 *
 * Whole-vector access (Data, Fill, Scale, Assign) requires that no block is redirected and throws
 * std::logic_error otherwise, so it cannot silently read or write stale owned storage.
 *
 * The buffer can also hold a tail: spare entries directly after the last block, which a solver
 * can use to extend the last block's storage with unknowns that are not flux moments (see
 * ReserveTail and OwnedBlockWithTail). The tail is not part of the vector: Size, Empty, Data, Fill,
 * Scale and Assign cover the blocks and the pad entries between them only.
 *
 * Fill, Scale and Assign keep the buffer address. Only Resize and ReserveTail can reallocate the
 * buffer, and each call increments GetGeneration, so holders of pointers into the owned storage can
 * detect that they are stale.
 *
 * Installing and releasing overrides is not thread safe: do it outside threaded regions.
 */
class GroupsetBlockedVector
{
public:
  class ScopedBlockOverride;

  GroupsetBlockedVector() = default;

  /**
   * Zero-filled vector with a specified block layout.
   *
   * Use the offsets from FluxMomentLayout::ComputeBlockOffsets.
   *
   * \param block_sizes Entry count of each groupset block.
   * \throw std::length_error If the block layout exceeds the vector size limit.
   */
  explicit GroupsetBlockedVector(const std::vector<std::size_t>& block_sizes);

  // Overrides point at the vector, so it can be neither copied nor moved.
  GroupsetBlockedVector(const GroupsetBlockedVector&) = delete;
  GroupsetBlockedVector& operator=(const GroupsetBlockedVector&) = delete;
  GroupsetBlockedVector(GroupsetBlockedVector&&) = delete;
  GroupsetBlockedVector& operator=(GroupsetBlockedVector&&) = delete;
  ~GroupsetBlockedVector() = default;

  /**
   * Resize the blocks and zero the storage.
   *
   * Use the offsets from FluxMomentLayout::ComputeBlockOffsets and retain the tail capacity.
   * Zero the block entries, padding, and tail. The generation changes.
   *
   * \param block_sizes New entry count of each groupset block.
   * \throw std::logic_error If any block has an active override.
   * \throw std::length_error If the block layout and tail exceed the vector size limit.
   */
  void Resize(const std::vector<std::size_t>& block_sizes);

  /**
   * Ensures that at least `num_entries` owned entries follow the last block. When the capacity
   * grows, the buffer is reallocated with the block contents kept and the whole tail zero.
   * Otherwise the buffer does not change. The generation changes in both cases. Throws
   * std::logic_error while a block is redirected.
   */
  void ReserveTail(std::size_t num_entries);

  /// Number of owned entries after the last block.
  std::size_t GetTailCapacity() const { return data_.size() - block_offset_.back(); }

  std::size_t GetNumBlocks() const { return block_offset_.size() - 1; }

  /// Index in the whole vector of the first entry of block `block`.
  std::size_t GetBlockOffset(std::size_t block) const
  {
    assert(block < GetNumBlocks() && "GroupsetBlockedVector: block out of range.");
    return block_offset_[block];
  }

  /**
   * Return the entry count of a groupset block.
   *
   * \param block Valid zero-based block index.
   * \return Number of entries in the block, excluding padding.
   */
  std::size_t GetBlockSize(std::size_t block) const
  {
    assert(block < GetNumBlocks() && "GroupsetBlockedVector: block out of range.");
    return block_size_[block];
  }

  /**
   * Return the size of the whole vector.
   *
   * Count the block entries and padding before the tail. For a FluxMomentLayout, this is
   * GetStorageSize().
   */
  std::size_t Size() const { return block_offset_.back(); }

  bool Empty() const { return Size() == 0; }

  /**
   * Counts the calls of Resize and ReserveTail, the only functions that can reallocate the buffer.
   *
   * It counts calls rather than reallocations because a reallocation is local to a rank: only the
   * ranks whose tail must grow reallocate. When every rank makes the same calls, as for the flux
   * vectors of a problem, the generation is the same on every rank. A solver can then compare it
   * without communication before it rebuilds distributed objects that view the storage.
   */
  std::uint64_t GetGeneration() const { return generation_; }

  /// True while any block is redirected.
  bool IsRedirected() const { return num_redirected_ > 0; }

  /**
   * Get the content token of block `block`, for copies that live elsewhere, such as on a GPU.
   *
   * Each call that gives write access to the block's owned storage first gives the block a new
   * token: the non-const Block, OwnedBlock, OwnedBlockWithTail, Data and Blocks, and Fill, Scale,
   * Assign, Resize and ReserveTail, and the installation and removal of a ScopedBlockOverride.
   * CopyBlockFrom gives the block the token of its source. Tokens come from one counter for the
   * whole process, so two blocks with the same nonzero token hold the same values. A redirected
   * block has token 0, because the vector does not own its storage.
   *
   * The guarantee holds when code writes through a span only before the next call that reads a
   * token of the block. Code that keeps a span from a non-const access and writes through it later
   * breaks the guarantee.
   *
   * \param block Block index.
   * \return Content token, or zero for a redirected block.
   */
  std::uint64_t GetBlockRevision(std::size_t block) const
  {
    assert(block < GetNumBlocks() and "GroupsetBlockedVector: block out of range.");
    return redirect_[block].active ? 0 : revision_[block].load(std::memory_order_relaxed);
  }

  /**
   * Copy block `block` of `source`, in its current storage, to the current storage of block
   * `block`. The block then has the token of the source block.
   *
   * \param source Vector to copy from.
   * \param block Block index.
   * \throw std::invalid_argument If the block does not have the same size in both vectors.
   * \throw std::logic_error If the block has a read-only override.
   */
  void CopyBlockFrom(const GroupsetBlockedVector& source, std::size_t block);

  /**
   * Return a token that no block had before.
   * \return Nonzero token, unique in the process.
   */
  static std::uint64_t NewRevision();

  /// Current storage of block `block`. Throws std::logic_error under a read-only override.
  std::span<double> Block(std::size_t block)
  {
    assert(block < GetNumBlocks() && "GroupsetBlockedVector: block out of range.");
    Touch(block);
    const auto& redirect = redirect_[block];
    if (not redirect.active)
      return {data_.data() + block_offset_[block], GetBlockSize(block)};
    if (redirect.read_only)
      ThrowReadOnlyBlock(block);
    return {redirect.writable, GetBlockSize(block)};
  }

  /// Current storage of block `block`, for reading.
  std::span<const double> Block(std::size_t block) const
  {
    assert(block < GetNumBlocks() && "GroupsetBlockedVector: block out of range.");
    const auto& redirect = redirect_[block];
    if (not redirect.active)
      return {data_.data() + block_offset_[block], GetBlockSize(block)};
    return {redirect.readable, GetBlockSize(block)};
  }

  /// Owned storage of block `block`, whether or not the block is redirected.
  std::span<double> OwnedBlock(std::size_t block)
  {
    assert(block < GetNumBlocks() && "GroupsetBlockedVector: block out of range.");
    Touch(block);
    return {data_.data() + block_offset_[block], GetBlockSize(block)};
  }

  std::span<const double> OwnedBlock(std::size_t block) const
  {
    assert(block < GetNumBlocks() && "GroupsetBlockedVector: block out of range.");
    return {data_.data() + block_offset_[block], GetBlockSize(block)};
  }

  /**
   * Owned storage of block `block` followed by the first `tail_size` entries of the tail, whether
   * or not the block is redirected. Valid until the generation changes. Throws
   * std::invalid_argument unless `tail_size` is 0, or `block` is the last block and `tail_size` is
   * at most GetTailCapacity().
   */
  std::span<double> OwnedBlockWithTail(std::size_t block, std::size_t tail_size);

  /**
   * Return the writable portion of the owned vector before the tail.
   *
   * The span includes padding. Writes must preserve zero padding.
   *
   * \return Span of the owned block entries and padding.
   * \throw std::logic_error If any block has an active override.
   */
  std::span<double> Data()
  {
    if (IsRedirected())
      ThrowRedirected("Data");
    TouchAll();
    return {data_.data(), Size()};
  }

  /// The whole owned vector, for reading. Throws std::logic_error while a block is redirected.
  std::span<const double> Data() const
  {
    if (IsRedirected())
      ThrowRedirected("Data");
    return {data_.data(), Size()};
  }

  /**
   * The current blocks, for kernels that write them. Throws std::logic_error if a block is
   * redirected read-only. The spans are valid only until an override is installed or released,
   * or Resize or ReserveTail changes the generation.
   */
  GroupsetBlockedSpan<double> Blocks();

  /**
   * The current blocks, for kernels that only read them. The spans are valid only until an
   * override is installed or released, or Resize or ReserveTail changes the generation.
   */
  GroupsetBlockedSpan<const double> ConstBlocks() const;

  /**
   * Fill every block with a value.
   *
   * Padding retains its value.
   *
   * \param value Value to write to each block entry.
   * \throw std::logic_error If any block has an active override.
   */
  void Fill(double value);

  /// Multiplies every entry by `factor`. Throws std::logic_error while a block is redirected.
  void Scale(double factor);

  /**
   * Copy flux-moment block entries from another vector.
   *
   * Copy the blocks and preserve the padding. The source may be the owned buffer itself. Any other
   * overlap is invalid.
   *
   * \param values Whole vector with the same block offsets.
   * \throw std::invalid_argument If values does not contain Size() entries.
   * \throw std::logic_error If any block has an active override.
   */
  void Assign(std::span<const double> values);

private:
  struct Redirect
  {
    bool active = false;
    /// Set explicitly: an empty target, as on a rank without cells, may have a null address.
    bool read_only = false;
    /// Null for a read-only override.
    double* writable = nullptr;
    const double* readable = nullptr;
  };

  [[noreturn]] static void ThrowReadOnlyBlock(std::size_t block);
  [[noreturn]] static void ThrowRedirected(const char* operation);

  /// The blocks, in order, followed by the tail. The buffer starts on a SIMD-width boundary.
  SimdVector<double> data_;
  /**
   * Offsets of the blocks followed by the end of the last block.
   *
   * See FluxMomentLayout::ComputeBlockOffsets.
   */
  std::vector<std::size_t> block_offset_{0};
  /// Entry count of each block, without pad entries.
  std::vector<std::size_t> block_size_;
  /// Current override for each groupset block.
  std::vector<Redirect> redirect_;
  std::size_t num_redirected_ = 0;
  std::uint64_t generation_ = 0;
  /// Content token of each block.
  std::unique_ptr<std::atomic<std::uint64_t>[]> revision_;

  /**
   * Give block `block` a new token.
   * \param block Block index.
   */
  void Touch(std::size_t block)
  {
    revision_[block].store(NewRevision(), std::memory_order_relaxed);
  }
  /// Give every block a new token.
  void TouchAll();
};

/**
 * RAII guard that redirects one block of a GroupsetBlockedVector to external memory of the block's
 * size and restores the previous storage when it is destroyed, including during stack unwinding.
 * Guards on one block may nest; they must be released in reverse order, which scoping ensures.
 * The external memory must outlive the guard. Install and release guards outside threaded regions.
 */
class GroupsetBlockedVector::ScopedBlockOverride
{
public:
  /**
   * Redirects block `block` to the writable `target`. Throws std::invalid_argument unless
   * `target` has the block's size.
   */
  ScopedBlockOverride(GroupsetBlockedVector& vector, std::size_t block, std::span<double> target);

  /**
   * Redirects block `block` to the read-only `target`: the mutable Block throws while the guard is
   * active. Throws std::invalid_argument unless `target` has the block's size.
   */
  ScopedBlockOverride(GroupsetBlockedVector& vector,
                      std::size_t block,
                      std::span<const double> target);

  ScopedBlockOverride(const ScopedBlockOverride&) = delete;
  ScopedBlockOverride& operator=(const ScopedBlockOverride&) = delete;
  ScopedBlockOverride(ScopedBlockOverride&&) = delete;
  ScopedBlockOverride& operator=(ScopedBlockOverride&&) = delete;

  ~ScopedBlockOverride();

private:
  void Install(bool read_only, double* writable, const double* readable, std::size_t size);

  GroupsetBlockedVector& vector_;
  std::size_t block_;
  Redirect previous_;
};

/**
 * One span per groupset block of a flux-moment vector, in block order: a non-owning view that
 * kernels take instead of a whole vector, so they work on a GroupsetBlockedVector whose blocks may
 * be redirected as well as on any buffer in the flux-moment layout.
 *
 * Built from a GroupsetBlockedVector, it captures the current blocks, honoring overrides, so it
 * must not outlive the overrides active when it was built. `T` is `double` or `const double`.
 */
template <typename T>
class GroupsetBlockedSpan
{
  static_assert(std::is_same_v<std::remove_const_t<T>, double>,
                "GroupsetBlockedSpan holds double or const double.");

public:
  GroupsetBlockedSpan() = default;

  /// Current blocks of `vector`. Throws std::logic_error if a block is redirected read-only.
  explicit GroupsetBlockedSpan(GroupsetBlockedVector& vector)
    requires(not std::is_const_v<T>)
  {
    blocks_.reserve(vector.GetNumBlocks());
    for (std::size_t b = 0; b < vector.GetNumBlocks(); ++b)
      blocks_.push_back(vector.Block(b));
  }

  /// Current blocks of `vector`, for reading.
  explicit GroupsetBlockedSpan(const GroupsetBlockedVector& vector)
    requires(std::is_const_v<T>)
  {
    blocks_.reserve(vector.GetNumBlocks());
    for (std::size_t b = 0; b < vector.GetNumBlocks(); ++b)
      blocks_.push_back(vector.Block(b));
  }

  /**
   * Read-only view of a writable one. A template, so that it is not the copy constructor of
   * GroupsetBlockedSpan<double>, which stays implicitly copyable and movable.
   */
  template <typename U>
    requires(std::is_const_v<T> and std::is_same_v<U, double>)
  explicit GroupsetBlockedSpan(const GroupsetBlockedSpan<U>& other)
  {
    blocks_.reserve(other.GetNumBlocks());
    for (std::size_t b = 0; b < other.GetNumBlocks(); ++b)
      blocks_.push_back(other.Block(b));
  }

  /**
   * Blocks of `buffer`, a whole vector in the order of `layout`. Throws std::invalid_argument
   * unless `buffer` has layout.GetStorageSize() entries.
   */
  GroupsetBlockedSpan(std::span<T> buffer, const FluxMomentLayout& layout);

  /**
   * The given blocks, in block order. A kernel that uses only some blocks, such as a source
   * function, which writes only its groupset's block, can be given empty spans for the others.
   */
  explicit GroupsetBlockedSpan(std::vector<std::span<T>> blocks) : blocks_(std::move(blocks)) {}

  std::size_t GetNumBlocks() const { return blocks_.size(); }

  std::span<T> Block(std::size_t block) const
  {
    assert(block < blocks_.size() && "GroupsetBlockedSpan: block out of range.");
    return blocks_[block];
  }

  /**
   * The block that holds each group of `layout`, indexed by group, for kernels that read several
   * groupsets. Throws std::invalid_argument unless the block count matches `layout`.
   */
  std::vector<std::span<T>> GetGroupBlocks(const FluxMomentLayout& layout) const;

private:
  std::vector<std::span<T>> blocks_;
};

extern template class GroupsetBlockedSpan<double>;
extern template class GroupsetBlockedSpan<const double>;

inline GroupsetBlockedSpan<double>
GroupsetBlockedVector::Blocks()
{
  return GroupsetBlockedSpan<double>(*this);
}

inline GroupsetBlockedSpan<const double>
GroupsetBlockedVector::ConstBlocks() const
{
  return GroupsetBlockedSpan<const double>(*this);
}

} // namespace opensn
