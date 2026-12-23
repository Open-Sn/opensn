// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#if defined(__NVCC__) || defined(__HIPCC__)
#include "caribou/index.hpp"
#define CBCD_HOST_DEVICE __host__ __device__
#else
#define CBCD_HOST_DEVICE
#endif
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <type_traits>

namespace opensn::gpu_kernel
{

template <SweepKind>
struct Arguments;

/**
 * Explicit kernel argument layout for size and alignment checks.
 * The kernel receives metadata by value or through a device pointer.
 * - If `__NVCC__` or `__HIPCC__` is defined, the metadata is a value and follows the index.
 * - Otherwise, the metadata is a device pointer and there is no index.
 *
 * \tparam Launch Launch metadata type.
 */
template <typename Launch>
struct CBCD_ExplicitArguments
{
#if defined(__NVCC__) || defined(__HIPCC__)
  /// Execution index. Only available when `__NVCC__` or `__HIPCC__` is defined.
  caribou::Index index;
  /// Launch metadata by value.
  Launch launch;
#else
  /// Device pointer to the launch metadata.
  const Launch* launch;
#endif
  /// Device arguments indexed by angle set.
  const Arguments<SweepKind::CBC>* arguments;
  /// Number of logical blocks in the launch.
  std::uint64_t num_blocks;
};

// One entry has the alignment of the launch. Subtract its field to keep the index padding.
using CBCD_ArgumentLayout = CBCD_ExplicitArguments<std::uint64_t>;
/// Bytes of the kernel parameters other than the launch metadata, with the index padding.
inline constexpr std::size_t CBCD_OTHER_PARAMETER_ALLOWANCE =
  sizeof(CBCD_ArgumentLayout) - sizeof(CBCD_ArgumentLayout::launch);

/// CUDA limit for the kernel parameters in bytes, without support for large parameters.
inline constexpr std::size_t CBCD_CUDA_SMALL_PARAMETER_BYTES = 4096;
/// CUDA limit for the kernel parameters in bytes, with support for large parameters.
inline constexpr std::size_t CBCD_CUDA_LARGE_PARAMETER_BYTES = 32764;
/**
 * Budget for the CBC kernel parameters on HIP in bytes. HIP has no query for a limit, so this is a
 * choice: about the CUDA limit for large parameters, which keeps the batches of both backends
 * similar. MI300A with ROCm 7.2.1 also accepts 65536 bytes. Each launch copies its parameters, so
 * a larger budget also costs more per launch.
 */
inline constexpr std::size_t CBCD_HIP_PARAMETER_BYTES = 32768;
/// Bytes of launch metadata in the small class, after space for the other arguments.
inline constexpr std::size_t CBCD_SMALL_LAUNCH_BYTES =
  CBCD_CUDA_SMALL_PARAMETER_BYTES - CBCD_OTHER_PARAMETER_ALLOWANCE;
/// Whole 64-bit words of launch metadata in the large class, in bytes, after the other arguments.
inline constexpr std::size_t CBCD_LARGE_LAUNCH_BYTES =
  (CBCD_CUDA_LARGE_PARAMETER_BYTES - CBCD_OTHER_PARAMETER_ALLOWANCE) / sizeof(std::uint64_t) *
  sizeof(std::uint64_t);

/**
 * Choose the large class only when the CUDA compiler (12.1 or newer) and all compilation targets
 * (Volta or newer) support it.
 *
 * \param compiler_major Major version of the CUDA compiler.
 * \param compiler_minor Minor version of the CUDA compiler.
 * \param oldest_architecture Oldest compilation target as a `__CUDA_ARCH__` value, such as 700.
 * \return Budget for the launch metadata in bytes.
 */
constexpr std::size_t
CBCDCUDALaunchBudget(int compiler_major, int compiler_minor, int oldest_architecture)
{
  const bool compiler_support =
    compiler_major > 12 or (compiler_major == 12 and compiler_minor >= 1);
  return compiler_support and oldest_architecture >= 700 ? CBCD_LARGE_LAUNCH_BYTES
                                                         : CBCD_SMALL_LAUNCH_BYTES;
}

/// Number of 32-bit header words: the used slot count and the used entry count.
inline constexpr std::size_t CBCD_LAUNCH_HEADER_ENTRIES = 2;

/// Bit width of a cell identifier in a packed batch slot.
inline constexpr auto CBCD_CELL_ID_BITS = std::numeric_limits<std::uint32_t>::digits;
/// Bit width of each face offset in a packed batch slot.
inline constexpr auto CBCD_FACE_OFFSET_BITS = std::numeric_limits<std::uint16_t>::digits;
/// Bit offset of the outgoing face offset.
inline constexpr auto CBCD_OUTGOING_OFFSET_SHIFT = CBCD_CELL_ID_BITS + CBCD_FACE_OFFSET_BITS;
/// Mask for one packed face offset.
inline constexpr std::uint64_t CBCD_FACE_OFFSET_MASK = std::numeric_limits<std::uint16_t>::max();

/// Sentinel for a slot with no incoming or outgoing remote faces.
inline constexpr std::uint32_t CBCD_LOCAL_ONLY = std::numeric_limits<std::uint32_t>::max();

/**
 * Count the packed entries required by a local-only batch slot.
 *
 * \param cells Number of cells in the slot.
 * \return Number of entries at two cell IDs per entry.
 */
constexpr std::uint32_t
CBCDLocalCellEntries(std::uint32_t cells)
{
  return cells / 2 + cells % 2;
}

/**
 * Pack two rank-local cell IDs into one entry.
 *
 * \param first Cell ID stored in the lower half.
 * \param second Cell ID stored in the upper half.
 * \return Packed entry.
 */
constexpr std::uint64_t
EncodeCBCDLocalCells(std::uint32_t first, std::uint32_t second)
{
  return std::uint64_t{first} | (std::uint64_t{second} << CBCD_CELL_ID_BITS);
}

/**
 * Extract the rank-local cell ID from a batch entry.
 *
 * \param entry Packed cell data.
 * \param cell Cell index within the slot.
 * \param has_remote_faces Whether the slot uses the remote face representation.
 * \return Rank-local cell ID.
 */
CBCD_HOST_DEVICE constexpr std::uint32_t
DecodeCBCDCellID(std::uint64_t entry, std::uint32_t cell, bool has_remote_faces)
{
  const auto upper = (cell % 2 != 0) and not has_remote_faces;
  return static_cast<std::uint32_t>(entry >> (upper * CBCD_CELL_ID_BITS));
}

/// One angle set's ready cells in a fused CBCD launch.
struct CBCD_BatchSlot
{
  /// One past the last thread block of this slot within the launch.
  std::uint32_t block_end;
  /// Word index of the slot's first cell. Payload offsets follow the cell entries.
  std::uint32_t first_entry;
  /// Number of cells included in the slot.
  std::uint32_t num_cells;
  /**
   * Number of incoming offsets.
   * Use CBCD_LOCAL_ONLY if the slot has no remote faces.
   */
  std::uint32_t num_incoming_faces;
  /// Angle set that owns the work in the slot.
  std::uint32_t angle_set_id;
  /// Lanes in one tile (see GetRowTileLane). All slots of a launch have the same width.
  std::uint32_t tile_width;

  /**
   * Return whether the launch payload includes offsets for remote faces.
   * \return True if the slot has remote faces.
   */
  CBCD_HOST_DEVICE constexpr bool HasRemoteFaces() const
  {
    return num_incoming_faces != CBCD_LOCAL_ONLY;
  }
};

/// Pointers to a cell's incoming and outgoing remote face offsets.
struct CBCD_CellOffsets
{
  /// Start of the cell's incoming remote face offsets.
  const std::uint64_t* incoming;
  /// Start of the cell's outgoing remote face offsets.
  const std::uint64_t* outgoing;
};

/**
 * Decode the incoming and outgoing offsets for a cell in a slot.
 * A local slot uses its entry base for both pointers because its faces do not read these ranges.
 *
 * \param entries Array of packed launch entries.
 * \param slot Slot that contains the cell.
 * \param cell_data Packed cell data from that slot.
 * \return Cell offsets used to read and write remote face data.
 */
CBCD_HOST_DEVICE constexpr CBCD_CellOffsets
GetCBCDCellOffsets(const std::uint64_t* entries,
                   const CBCD_BatchSlot& slot,
                   std::uint64_t cell_data)
{
  const bool has_remote_faces = slot.HasRemoteFaces();
  const auto word = has_remote_faces ? cell_data : 0;
  const auto* faces = entries + (has_remote_faces ? slot.num_cells : 0);
  return {faces + ((word >> CBCD_CELL_ID_BITS) & CBCD_FACE_OFFSET_MASK),
          faces + (has_remote_faces ? slot.num_incoming_faces : 0) +
            (word >> CBCD_OUTGOING_OFFSET_SHIFT)};
}

/**
 * Fused launch metadata bounded by bytes.
 * Slots and entries share one array of 64-bit words, so neither count has its own cap. Slots
 * grow from the front, three words per slot. Each slot takes its entries from the back.
 * Local-only slots store two cell IDs per entry. Slots with remote faces store the cell ID and two
 * 16-bit indices in each cell entry. The incoming and outgoing payload offsets follow the cell
 * entries in face order.
 *
 * \tparam bytes Size of the launch metadata in bytes.
 */
template <std::size_t bytes>
struct CBCD_LaunchOf
{
  static_assert(bytes >= CBCD_LAUNCH_HEADER_ENTRIES * sizeof(std::uint32_t),
                "Device CBC launch extent is too small for its header.");
  /// Number of words shared by the slots and the entries.
  static constexpr std::uint32_t num_words = static_cast<std::uint32_t>(
    (bytes - CBCD_LAUNCH_HEADER_ENTRIES * sizeof(std::uint32_t)) / sizeof(std::uint64_t));
  /// Number of words of one stored slot.
  static constexpr std::uint32_t slot_words = sizeof(CBCD_BatchSlot) / sizeof(std::uint64_t);
  static_assert(slot_words * sizeof(std::uint64_t) == sizeof(CBCD_BatchSlot),
                "A device CBC batch slot must fill whole words.");
  /// Most slots the words can hold, reached only with no entries.
  static constexpr std::uint32_t max_slots = num_words / slot_words;

  /**
   * Pack the cell ID and remote face offsets into one entry.
   *
   * \param cell_local_id Rank-local cell ID.
   * \param first_incoming Offset to the first incoming face entry.
   * \param first_outgoing Offset to the first outgoing face entry.
   * \return Packed cell entry.
   */
  static constexpr std::uint64_t EncodeCellData(std::uint32_t cell_local_id,
                                                std::uint32_t first_incoming,
                                                std::uint32_t first_outgoing)
  {
    return std::uint64_t{cell_local_id} | (std::uint64_t{first_incoming} << CBCD_CELL_ID_BITS) |
           (std::uint64_t{first_outgoing} << CBCD_OUTGOING_OFFSET_SHIFT);
  }

  /**
   * Check whether the launch storage can hold the requested metadata.
   *
   * \param num_slots Number of slots needed.
   * \param num_entries Number of entries needed.
   * \return True if the slots and the entries fit in the shared words together.
   */
  static constexpr bool Fits(std::uint64_t num_slots, std::uint64_t num_entries)
  {
    return num_slots <= max_slots and num_entries <= num_words - num_slots * slot_words;
  }

  /**
   * Get the number of words not used by the given slots and entries.
   *
   * \param num_slots Number of slots. The slots and the entries must fit (see Fits).
   * \param num_entries Number of entries.
   * \return Number of free 64-bit words.
   */
  static constexpr std::uint64_t FreeWords(std::uint64_t num_slots, std::uint64_t num_entries)
  {
    return num_words - num_slots * slot_words - num_entries;
  }

  /**
   * Read the slot representation checked by the layout assertions below.
   * \param j Slot index, below num_slots.
   * \return Copy of the slot.
   */
  CBCD_HOST_DEVICE CBCD_BatchSlot GetSlot(std::uint32_t j) const
  {
    CBCD_BatchSlot slot{};
    memcpy(&slot, &words[std::size_t{j} * slot_words], sizeof(slot));
    return slot;
  }

  /**
   * Return one past the last block of the slot at index j.
   * \param j Slot index, below num_slots.
   * \return End of the slot's block range in the launch.
   */
  CBCD_HOST_DEVICE std::uint32_t GetSlotBlockEnd(std::uint32_t j) const
  {
    return GetSlot(j).block_end;
  }

  /**
   * Store the slot at index j.
   * \param j Slot index, below max_slots.
   * \param slot Slot to store.
   */
  void SetSlot(std::uint32_t j, const CBCD_BatchSlot& slot)
  {
    std::memcpy(&words[std::size_t{j} * slot_words], &slot, sizeof(slot));
  }

  /**
   * Copy used metadata.
   * The source counts must fit the destination.
   *
   * \tparam other_bytes Size of the source metadata in bytes.
   * \param launch Source metadata.
   */
  template <std::size_t other_bytes>
  void CopyUsed(const CBCD_LaunchOf<other_bytes>& launch)
  {
    num_slots = launch.num_slots;
    num_entries = launch.num_entries;
    const auto source_begin = launch.num_words - num_entries;
    const auto begin = num_words - num_entries;
    std::copy_n(launch.words.data() + source_begin, num_entries, words.data() + begin);
    // Each slot addresses its cells by word index in this launch.
    for (std::uint32_t j = 0; j < num_slots; ++j)
    {
      auto slot = launch.GetSlot(j);
      slot.first_entry = begin + (slot.first_entry - source_begin);
      SetSlot(j, slot);
    }
  }

  /// Number of occupied slots.
  std::uint32_t num_slots;
  /// Number of occupied entries.
  std::uint32_t num_entries;
  /// Slots from the front, entries from the back.
  std::array<std::uint64_t, num_words> words;
};

/**
 * Select the smaller argument type only when it is distinct and holds the entire batch.
 *
 * \param full_bytes Size of the full launch metadata in bytes.
 * \param num_slots Number of used slots.
 * \param num_entries Number of used entries.
 * \return Launch class index: 0 for the small class and 1 for the full class.
 */
constexpr std::size_t
GetCBCDLaunchClass(std::size_t full_bytes, std::uint32_t num_slots, std::uint32_t num_entries)
{
  return full_bytes > CBCD_SMALL_LAUNCH_BYTES and
             CBCD_LaunchOf<CBCD_SMALL_LAUNCH_BYTES>::Fits(num_slots, num_entries)
           ? 0
           : 1;
}

/// Batch slot index and the block index within that slot.
struct CBCD_SlotBlock
{
  /// Index of the slot in the launch.
  std::uint32_t slot;
  /// Index of the block relative to the slot.
  std::uint64_t block;
};

/**
 * Locate a block in the launch's slot ranges.
 *
 * \tparam Launch Type of the launch metadata.
 * \param launch Packed launch metadata.
 * \param block Block index in the full launch.
 * \return Slot index and block index within the slot.
 */
template <typename Launch>
CBCD_HOST_DEVICE constexpr CBCD_SlotBlock
GetCBCDSlotBlock(const Launch& launch, std::uint64_t block)
{
  std::uint32_t begin = 0;
  std::uint32_t end = launch.num_slots;
  while (begin < end)
  {
    const auto mid = begin + (end - begin) / 2;
    if (block < launch.GetSlotBlockEnd(mid))
      end = mid;
    else
      begin = mid + 1;
  }
  return {begin, block - (begin == 0 ? 0 : launch.GetSlotBlockEnd(begin - 1))};
}

/**
 * Check the size, alignment, and field offsets of the launch metadata.
 *
 * \tparam bytes Size of the launch metadata in bytes.
 * \return True if the metadata layout and entry capacity satisfy the kernel contract.
 */
template <std::size_t bytes>
constexpr bool
IsCBCDLaunchLayoutValid()
{
  using Launch = CBCD_LaunchOf<bytes>;
  return std::is_standard_layout_v<Launch> and std::is_trivially_copyable_v<Launch> and
         offsetof(Launch, num_slots) == 0 and
         offsetof(Launch, num_entries) == sizeof(std::uint32_t) and
         offsetof(Launch, words) == CBCD_LAUNCH_HEADER_ENTRIES * sizeof(std::uint32_t) and
         sizeof(Launch) == bytes and alignof(Launch) == alignof(std::uint64_t) and
         Launch::num_words <= CBCD_FACE_OFFSET_MASK;
}

static_assert(std::is_standard_layout_v<CBCD_BatchSlot> and
                std::is_trivially_copyable_v<CBCD_BatchSlot> and
                sizeof(CBCD_BatchSlot) == 6 * sizeof(std::uint32_t) and
                alignof(CBCD_BatchSlot) == alignof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, block_end) == 0 and
                offsetof(CBCD_BatchSlot, first_entry) == sizeof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, num_cells) == 2 * sizeof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, num_incoming_faces) == 3 * sizeof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, angle_set_id) == 4 * sizeof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, tile_width) == 5 * sizeof(std::uint32_t),
              "Device CBC batch-slot field layout changed.");

} // namespace opensn::gpu_kernel

#undef CBCD_HOST_DEVICE
