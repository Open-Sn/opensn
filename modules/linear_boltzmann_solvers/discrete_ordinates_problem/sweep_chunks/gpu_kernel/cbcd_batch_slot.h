// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include "external/caribou/caribou/device_limits.hpp"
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
#include <stdexcept>
#include <type_traits>

namespace opensn::gpu_kernel
{

template <SweepKind>
struct Arguments;

/**
 * Explicit kernel argument layout for size and alignment checks.
 * The kernel receives metadata by value or through a device pointer.
 */
template <typename Launch>
struct CBCD_ExplicitArguments
{
#if defined(__NVCC__) || defined(__HIPCC__)
  caribou::Index index;
  Launch launch;
#else
  const Launch* launch;
#endif
  const Arguments<SweepKind::CBC>* arguments;
  std::uint64_t num_blocks;
};

// One entry has the alignment of the launch. Subtract its field to keep the index padding.
using CBCD_ArgumentLayout = CBCD_ExplicitArguments<std::uint64_t>;
inline constexpr std::size_t CBCD_OTHER_PARAMETER_ALLOWANCE =
  sizeof(CBCD_ArgumentLayout) - sizeof(CBCD_ArgumentLayout::launch);

/// A CBC budget of 32768 bytes has worked on MI300A with ROCm 7.2.1. The runtime can still
/// reject a launch.
inline constexpr std::size_t CBCD_HIP_PARAMETER_BYTES = 32768;
/// Reserve space for the other arguments and use only whole metadata words for the large class.
inline constexpr std::size_t CBCD_SMALL_LAUNCH_BYTES =
  caribou::small_kernel_parameter_bytes - CBCD_OTHER_PARAMETER_ALLOWANCE;
inline constexpr std::size_t CBCD_LARGE_LAUNCH_BYTES =
  (caribou::large_kernel_parameter_bytes - CBCD_OTHER_PARAMETER_ALLOWANCE) / sizeof(std::uint64_t) *
  sizeof(std::uint64_t);

/// Choose the large class only when all compilation targets support it.
constexpr std::size_t
CBCDCUDALaunchBudget(int compiler_major, int compiler_minor, int oldest_architecture)
{
  return caribou::supports_large_kernel_parameters(
           compiler_major, compiler_minor, oldest_architecture)
           ? CBCD_LARGE_LAUNCH_BYTES
           : CBCD_SMALL_LAUNCH_BYTES;
}

/// One word for the used slot count + one word for the used entry count.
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
  /// Zero selects the packed cell and angle-group mapping.
  std::uint16_t block_size_x;
  /// Number of blocks per cell in the padded grid.
  std::uint16_t num_stride_blocks;

  /// Return whether the launch payload includes offsets for remote faces.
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
 * Return the offset ranges for one cell.
 * A local slot can use its entry base for both pointers because its faces do not read these ranges.
 */
/**
 * Decode the incoming and outgoing offsets for a cell in a slot.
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
 * Blocks per cell for a positive angle-group stride, or zero if the stride cannot be launched.
 * The backend's block thread count is positive and a multiple of its warp size.
 */
constexpr std::uint16_t
GetCBCDStrideBlocks(std::size_t stride, unsigned int block_threads, std::uint32_t max_launch_blocks)
{
  const auto blocks = stride / block_threads + (stride % block_threads != 0);
  if (blocks > max_launch_blocks or
      blocks > std::numeric_limits<decltype(CBCD_BatchSlot::num_stride_blocks)>::max())
    return 0;
  return static_cast<std::uint16_t>(blocks);
}

/**
 * Return the packed grid size.
 * Zero identifies a slot that uses its padded grid.
 */
constexpr std::uint32_t
GetCBCDShortStrideBlocks(std::uint32_t cells,
                         unsigned int stride,
                         unsigned int block_threads,
                         unsigned int wave_width)
{
  if (stride >= wave_width)
    return 0;
  const auto work = std::uint64_t{cells} * stride;
  return static_cast<std::uint32_t>(work / block_threads + (work % block_threads != 0));
}

/**
 * Choose whether to launch a packed grid for the batch.
 * \param padded Number of blocks in the padded grid.
 * \param packed Number of blocks in the packed grid.
 * \param resident Number of blocks that can reside on the device.
 * \return True if the packed grid is selected.
 */
constexpr bool
CBCDUsePackedGrid(std::uint64_t padded, std::uint64_t packed, std::uint64_t resident)
{
  return resident != 0 and packed < padded and packed >= resident;
}

/// Packed batch data for one angular flux thread.
struct CBCD_PackedThread
{
  unsigned int cell;
  unsigned int angle_group;
};

/**
 * Map one packed-grid thread to its cell and angle-group work.
 * \param block Block index within the slot.
 * \param thread Thread index within the block.
 * \param block_threads Number of threads per block.
 * \param stride Number of angle-group pairs per cell.
 * \return Cell index and angle-group index within that cell.
 */
CBCD_HOST_DEVICE constexpr CBCD_PackedThread
GetCBCDShortStrideThread(unsigned int block,
                         unsigned int thread,
                         unsigned int block_threads,
                         unsigned int stride)
{
  const auto index = block * block_threads + thread;
  const auto cell = index / stride;
  return {cell, index - cell * stride};
}

/**
 * Fused launch metadata bounded by bytes.
 * Slots and entries share one array of 64-bit words, so neither count has its own cap. Slots
 * grow from the front, three words per slot. Each slot takes its entries from the back.
 * Local-only slots store two cell IDs per entry. Slots with remote faces store the cell ID and two
 * 16-bit indices in each cell entry. The incoming and outgoing payload offsets follow the cell
 * entries in face order.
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
   * \param num_slots Number of slots needed.
   * \param num_entries Number of entries needed.
   * \return True if the slots and the entries fit in the shared words together.
   */
  static constexpr bool Fits(std::uint64_t num_slots, std::uint64_t num_entries)
  {
    return num_slots <= max_slots and num_entries <= num_words - num_slots * slot_words;
  }

  /// Number of words not used by the given slots and entries.
  static constexpr std::uint64_t FreeWords(std::uint64_t num_slots, std::uint64_t num_entries)
  {
    return num_words - num_slots * slot_words - num_entries;
  }

  /// Read the slot representation checked by the layout assertions below.
  CBCD_HOST_DEVICE CBCD_BatchSlot GetSlot(std::uint32_t j) const
  {
    CBCD_BatchSlot slot{};
    memcpy(&slot, &words[std::size_t{j} * slot_words], sizeof(slot));
    return slot;
  }

  /// Return one past the last block of the slot at index j.
  CBCD_HOST_DEVICE std::uint32_t GetSlotBlockEnd(std::uint32_t j) const
  {
    return GetSlot(j).block_end;
  }

  /// Store the slot at index j.
  void SetSlot(std::uint32_t j, const CBCD_BatchSlot& slot)
  {
    std::memcpy(&words[std::size_t{j} * slot_words], &slot, sizeof(slot));
  }

  /**
   * Copy used metadata.
   * The source counts must fit the destination.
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

/// Select the smaller argument type only when it is distinct and holds the entire batch.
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

/// Thread coordinates for the padded part of a batch.
struct CBCD_PaddedThread
{
  std::uint64_t cell;
  unsigned int angle_group;
};

/**
 * Map a thread in the padded grid to its cell and angle-group work.
 * \param block Block index within the slot.
 * \param thread Thread index within the block.
 * \param block_threads Number of threads per block.
 * \param block_size_x Number of threads assigned to the angle-group dimension.
 * \param num_stride_blocks Number of blocks used for a cell's angle-group work.
 * \return Padded-grid thread coordinates.
 */
CBCD_HOST_DEVICE constexpr CBCD_PaddedThread
GetCBCDPaddedThread(std::uint64_t block,
                    unsigned int thread,
                    unsigned int block_threads,
                    unsigned int block_size_x,
                    unsigned int num_stride_blocks)
{
  const auto cell =
    thread / block_size_x + (block_threads / block_size_x) * (block / num_stride_blocks);
  const auto angle_group =
    static_cast<unsigned int>(thread % block_size_x + block_size_x * (block % num_stride_blocks));
  return {cell, angle_group};
}

/// Select packed slots while preserving coverage of the resident grid.
template <typename Launch, typename Stride>
bool
SelectCBCDShortStrideGrid(Launch& launch,
                          std::uint64_t resident,
                          unsigned int block_threads,
                          unsigned int wave_width,
                          const Stride& slot_stride)
{
  const std::uint64_t padded_grid = launch.GetSlotBlockEnd(launch.num_slots - 1);
  if (resident == 0 or padded_grid <= resident)
    return false;

  std::array<std::uint32_t, Launch::max_slots> packed_blocks{};
  std::uint64_t previous_end = 0;
  std::uint64_t packed_grid = 0;
  for (std::uint32_t j = 0; j < launch.num_slots; ++j)
  {
    const auto slot = launch.GetSlot(j);
    const auto padded = slot.block_end - previous_end;
    const auto packed =
      GetCBCDShortStrideBlocks(slot.num_cells, slot_stride(slot), block_threads, wave_width);
    packed_blocks[j] = packed < padded ? packed : 0;
    packed_grid += packed_blocks[j] == 0 ? padded : packed_blocks[j];
    previous_end = slot.block_end;
  }
  if (not CBCDUsePackedGrid(padded_grid, packed_grid, resident))
    return false;

  previous_end = 0;
  std::uint64_t block_end = 0;
  for (std::uint32_t j = 0; j < launch.num_slots; ++j)
  {
    auto slot = launch.GetSlot(j);
    const auto padded = slot.block_end - previous_end;
    previous_end = slot.block_end;
    if (packed_blocks[j] != 0)
      slot.block_size_x = 0;
    block_end += packed_blocks[j] == 0 ? padded : packed_blocks[j];
    if (block_end > std::numeric_limits<std::uint32_t>::max())
      throw std::overflow_error("Device CBC packed slot exceeds the block index limit.");
    slot.block_end = static_cast<std::uint32_t>(block_end);
    launch.SetSlot(j, slot);
  }
  return true;
}

/**
 * Check the size, alignment, and field offsets of the launch metadata.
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
                sizeof(CBCD_BatchSlot) == 5 * sizeof(std::uint32_t) + 2 * sizeof(std::uint16_t) and
                alignof(CBCD_BatchSlot) == alignof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, block_end) == 0 and
                offsetof(CBCD_BatchSlot, first_entry) == sizeof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, num_cells) == 2 * sizeof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, num_incoming_faces) == 3 * sizeof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, angle_set_id) == 4 * sizeof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, block_size_x) == 5 * sizeof(std::uint32_t) and
                offsetof(CBCD_BatchSlot, num_stride_blocks) ==
                  5 * sizeof(std::uint32_t) + sizeof(std::uint16_t),
              "Device CBC batch-slot field layout changed.");

} // namespace opensn::gpu_kernel

#undef CBCD_HOST_DEVICE
