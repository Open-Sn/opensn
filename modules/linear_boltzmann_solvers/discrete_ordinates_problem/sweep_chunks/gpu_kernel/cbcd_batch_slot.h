// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#ifdef __HIPCC__
#include <hip/hip_version.h>
#endif
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace opensn::gpu_kernel
{

/// Bytes reserved for the kernel parameters other than the metadata (at most 32 bytes: the CUDA
/// index, two pointers and a count) and their alignment. IsCBCDExplicitArgumentLayoutValid in
/// cbcd_fused_main.h checks it.
inline constexpr std::size_t CBCD_OTHER_PARAMETER_ALLOWANCE = 64;

/// Kernel parameter limit of CUDA before 12.1 and of GPUs before Volta: 4 KB. See "__global__
/// Function Parameters" in the CUDA C++ Programming Guide,
/// https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/cpp-language-support.html#global-function-parameters
inline constexpr std::size_t CBCD_SMALL_PARAMETER_BYTES = 4096;
/// Kernel parameter budget used with ROCm 7.2 and later. The HIP documentation gives no limit, so
/// this is a chosen value, not a hardware fact. The checked launch reports a launch failure.
inline constexpr std::size_t CBCD_HIP_PARAMETER_BYTES = 32768;
inline constexpr std::size_t CBCD_SMALL_LAUNCH_BYTES =
  CBCD_SMALL_PARAMETER_BYTES - CBCD_OTHER_PARAMETER_ALLOWANCE;

/// Medium metadata class. CUDA 12.1 and later accept 32,764 bytes of parameters on Volta and
/// later GPUs; the class uses half of that, because every launch copies the whole declared extent.
inline constexpr std::size_t CBCD_MEDIUM_LAUNCH_BYTES = 16384;

/// Launch metadata byte budgets by compiler profile. CUDA uses the larger parameter budget
/// where supported. See the CUDA C++ Programming Guide, “__global__ Function Parameters.”
/// HIP uses a fixed budget. SYCL passes a pointer to device USM.
inline constexpr std::size_t CBCD_LAUNCH_BYTES =
#ifdef __NVCC__
  (__CUDACC_VER_MAJOR__ > 12 or (__CUDACC_VER_MAJOR__ == 12 and __CUDACC_VER_MINOR__ >= 1))
    ? CBCD_MEDIUM_LAUNCH_BYTES
    : CBCD_SMALL_LAUNCH_BYTES;
#elif defined(__HIPCC__)
  (HIP_VERSION_MAJOR > 7 or (HIP_VERSION_MAJOR == 7 and HIP_VERSION_MINOR >= 2))
    ? CBCD_HIP_PARAMETER_BYTES - CBCD_OTHER_PARAMETER_ALLOWANCE
    : CBCD_SMALL_LAUNCH_BYTES;
#else
  CBCD_SMALL_LAUNCH_BYTES;
#endif

/// Metadata size classes in bytes, smallest first. Dispatch uses the smallest distinct class that
/// fits because the whole declared extent of a by-value parameter is copied.
inline constexpr std::array<std::size_t, 3> CBCD_LAUNCH_CLASS_BYTES{
  std::min(CBCD_SMALL_LAUNCH_BYTES, CBCD_LAUNCH_BYTES),
  std::min(CBCD_MEDIUM_LAUNCH_BYTES, CBCD_LAUNCH_BYTES),
  CBCD_LAUNCH_BYTES};

/// Number of positions in the launch-function table, including duplicate size classes.
inline constexpr std::size_t CBCD_NUM_LAUNCH_CLASSES = CBCD_LAUNCH_CLASS_BYTES.size();

/// Choose how much of the metadata extent to reserve for angle-set slots. A slot uses 24 bytes, so
/// the slots use at most 1536 of 16384, 768 of 4032 or 384 bytes, and the face entries keep the
/// rest. The counts are tuning values.
constexpr std::uint32_t
CBCDMaxBatchSlots(std::size_t bytes)
{
  return bytes >= CBCD_MEDIUM_LAUNCH_BYTES ? 64 : (bytes >= CBCD_SMALL_LAUNCH_BYTES ? 32 : 16);
}

/// Number of uint32 counts before a launch's slots: used slots and used entries.
inline constexpr std::size_t CBCD_LAUNCH_HEADER_ENTRIES = 2;

inline constexpr auto CBCD_CELL_ID_BITS = std::numeric_limits<std::uint32_t>::digits;
inline constexpr auto CBCD_FACE_OFFSET_BITS = std::numeric_limits<std::uint16_t>::digits;
inline constexpr auto CBCD_OUTGOING_OFFSET_SHIFT = CBCD_CELL_ID_BITS + CBCD_FACE_OFFSET_BITS;
inline constexpr std::uint64_t CBCD_FACE_OFFSET_MASK = std::numeric_limits<std::uint16_t>::max();

inline constexpr std::uint32_t CBCD_LOCAL_ONLY = std::numeric_limits<std::uint32_t>::max();

constexpr std::uint32_t
CBCDLocalCellEntries(std::uint32_t cells)
{
  return cells / 2 + cells % 2;
}

constexpr std::uint64_t
EncodeCBCDLocalCells(std::uint32_t first, std::uint32_t second)
{
  return std::uint64_t{first} | (std::uint64_t{second} << CBCD_CELL_ID_BITS);
}

#if defined(__NVCC__) || defined(__HIPCC__)
__host__ __device__
#endif
constexpr std::uint32_t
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
  /// Index in CBCD_Launch::entries of the slot's first cell; its payload offsets follow its cells.
  std::uint32_t first_entry;
  std::uint32_t num_cells;
  /// Number of incoming offsets. Use CBCD_LOCAL_ONLY if the slot has no remote faces.
  std::uint32_t num_incoming_faces;
  std::uint32_t angle_set_id;
  /// Zero selects the packed cell and angle-group mapping.
  std::uint16_t block_size_x;
  std::uint16_t num_stride_blocks;
};

struct CBCD_CellOffsets
{
  const std::uint64_t* incoming;
  const std::uint64_t* outgoing;
};

/// Return the offset ranges for one cell. A local slot can use its entry base for both
/// pointers because its faces do not read these ranges.
#if defined(__NVCC__) || defined(__HIPCC__)
__host__ __device__
#endif
constexpr CBCD_CellOffsets
GetCBCDCellOffsets(const std::uint64_t* entries,
                   const CBCD_BatchSlot& slot,
                   std::uint64_t cell_data)
{
  const bool has_remote_faces = slot.num_incoming_faces != CBCD_LOCAL_ONLY;
  const auto word = has_remote_faces ? cell_data : 0;
  const auto* faces = entries + (has_remote_faces ? slot.num_cells : 0);
  return {faces + ((word >> CBCD_CELL_ID_BITS) & CBCD_FACE_OFFSET_MASK),
          faces + (has_remote_faces ? slot.num_incoming_faces : 0) +
            (word >> CBCD_OUTGOING_OFFSET_SHIFT)};
}

/// Blocks per cell for a positive angle-group stride, or zero if the stride cannot be
/// launched. The backend's block thread count is positive and a multiple of its warp size.
constexpr std::uint16_t
GetCBCDStrideBlocks(std::size_t stride, unsigned int block_threads, std::uint32_t max_launch_blocks)
{
  const auto blocks = stride / block_threads + (stride % block_threads != 0);
  if (blocks > max_launch_blocks or
      blocks > std::numeric_limits<decltype(CBCD_BatchSlot::num_stride_blocks)>::max())
    return 0;
  return static_cast<std::uint16_t>(blocks);
}

/// Return the packed grid size. Zero identifies a slot that uses its padded grid.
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

constexpr bool
CBCDUsePackedGrid(std::uint64_t padded, std::uint64_t packed, std::uint64_t resident)
{
  return resident != 0 and packed < padded and packed >= resident;
}

struct CBCD_PackedThread
{
  unsigned int cell;
  unsigned int angle_group;
};

#if defined(__NVCC__) || defined(__HIPCC__)
__host__ __device__
#endif
constexpr CBCD_PackedThread
GetCBCDShortStrideThread(unsigned int block,
                         unsigned int thread,
                         unsigned int block_threads,
                         unsigned int stride)
{
  const auto index = block * block_threads + thread;
  const auto cell = index / stride;
  return {cell, index - cell * stride};
}

/// Fused launch metadata bounded by bytes. Local-only slots store two cell IDs per entry.
/// Slots with remote faces store the cell ID and two 16-bit indices in each cell entry.
/// The incoming and outgoing payload offsets follow the cell entries in face order.
template <std::size_t bytes>
struct CBCD_LaunchOf
{
  static constexpr std::uint32_t max_slots = CBCDMaxBatchSlots(bytes);
  static_assert(bytes >= CBCD_LAUNCH_HEADER_ENTRIES * sizeof(std::uint32_t) +
                           max_slots * sizeof(CBCD_BatchSlot),
                "Device CBC launch extent is too small for its header and batch slots.");
  static constexpr std::uint32_t max_entries =
    static_cast<std::uint32_t>((bytes - CBCD_LAUNCH_HEADER_ENTRIES * sizeof(std::uint32_t) -
                                max_slots * sizeof(CBCD_BatchSlot)) /
                               sizeof(std::uint64_t));

  static constexpr std::uint64_t EncodeCellData(std::uint32_t cell_local_id,
                                                std::uint32_t first_incoming,
                                                std::uint32_t first_outgoing)
  {
    return std::uint64_t{cell_local_id} | (std::uint64_t{first_incoming} << CBCD_CELL_ID_BITS) |
           (std::uint64_t{first_outgoing} << CBCD_OUTGOING_OFFSET_SHIFT);
  }

  static constexpr bool Fits(std::uint32_t num_slots, std::uint32_t num_entries)
  {
    return num_slots <= max_slots and num_entries <= max_entries;
  }

  /// Copy used metadata. The source counts must fit the destination's capacities.
  template <std::size_t other_bytes>
  void CopyUsed(const CBCD_LaunchOf<other_bytes>& launch)
  {
    num_slots = launch.num_slots;
    num_entries = launch.num_entries;
    std::copy_n(launch.slots.begin(), num_slots, slots.begin());
    std::copy_n(launch.entries.begin(), num_entries, entries.begin());
  }

  std::uint32_t num_slots;
  std::uint32_t num_entries;
  /// Slots, ordered by block range.
  std::array<CBCD_BatchSlot, max_slots> slots;
  std::array<std::uint64_t, max_entries> entries;
};

struct CBCD_SlotBlock
{
  std::uint32_t slot;
  std::uint64_t block;
};

template <typename Launch>
#if defined(__NVCC__) || defined(__HIPCC__)
__host__ __device__
#endif
constexpr CBCD_SlotBlock
GetCBCDSlotBlock(const Launch& launch, std::uint64_t block)
{
  std::uint32_t begin = 0;
  std::uint32_t end = launch.num_slots;
  while (begin < end)
  {
    const auto mid = begin + (end - begin) / 2;
    if (block < launch.slots[mid].block_end)
      end = mid;
    else
      begin = mid + 1;
  }
  return {begin, block - (begin == 0 ? 0 : launch.slots[begin - 1].block_end)};
}

struct CBCD_PaddedThread
{
  std::uint64_t cell;
  unsigned int angle_group;
};

#if defined(__NVCC__) || defined(__HIPCC__)
__host__ __device__
#endif
constexpr CBCD_PaddedThread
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
  const std::uint64_t padded_grid = launch.slots[launch.num_slots - 1].block_end;
  if (resident == 0 or padded_grid <= resident)
    return false;

  std::array<std::uint32_t, Launch::max_slots> packed_blocks{};
  std::uint64_t previous_end = 0;
  std::uint64_t packed_grid = 0;
  for (std::uint32_t j = 0; j < launch.num_slots; ++j)
  {
    const auto& slot = launch.slots[j];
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
    auto& slot = launch.slots[j];
    const auto padded = slot.block_end - previous_end;
    previous_end = slot.block_end;
    if (packed_blocks[j] != 0)
      slot.block_size_x = 0;
    block_end += packed_blocks[j] == 0 ? padded : packed_blocks[j];
    if (block_end > std::numeric_limits<std::uint32_t>::max())
      throw std::overflow_error("Device CBC packed slot exceeds the block index limit.");
    slot.block_end = static_cast<std::uint32_t>(block_end);
  }
  return true;
}

template <std::size_t launch_class>
using CBCD_LaunchClass = CBCD_LaunchOf<CBCD_LAUNCH_CLASS_BYTES[launch_class]>;

// Launch of the full parameter budget, in which the host builds every launch.
using CBCD_Launch = CBCD_LaunchClass<CBCD_NUM_LAUNCH_CLASSES - 1>;

/// Skip classes duplicated by the next class. The full-budget class is always used.
constexpr bool
IsCBCDLaunchClassUsed(std::size_t launch_class)
{
  return launch_class + 1 == CBCD_NUM_LAUNCH_CLASSES or
         CBCD_LAUNCH_CLASS_BYTES[launch_class] < CBCD_LAUNCH_CLASS_BYTES[launch_class + 1];
}

/// Find the smallest used class that fits both counts. Both must fit the full class.
template <std::size_t launch_class = 0>
constexpr std::size_t
GetCBCDLaunchClass(std::uint32_t num_slots, std::uint32_t num_entries)
{
  if constexpr (launch_class + 1 == CBCD_NUM_LAUNCH_CLASSES)
    return launch_class; // NOLINT(bugprone-branch-clone)
  else if (IsCBCDLaunchClassUsed(launch_class) and
           CBCD_LaunchClass<launch_class>::Fits(num_slots, num_entries))
    return launch_class;
  else
    return GetCBCDLaunchClass<launch_class + 1>(num_slots, num_entries);
}

template <std::size_t bytes>
constexpr bool
IsCBCDLaunchLayoutValid()
{
  using Launch = CBCD_LaunchOf<bytes>;
  return std::is_standard_layout_v<Launch> and std::is_trivially_copyable_v<Launch> and
         offsetof(Launch, num_slots) == 0 and
         offsetof(Launch, num_entries) == sizeof(std::uint32_t) and
         offsetof(Launch, slots) == CBCD_LAUNCH_HEADER_ENTRIES * sizeof(std::uint32_t) and
         offsetof(Launch, entries) == CBCD_LAUNCH_HEADER_ENTRIES * sizeof(std::uint32_t) +
                                        Launch::max_slots * sizeof(CBCD_BatchSlot) and
         sizeof(Launch) == bytes and alignof(Launch) == alignof(std::uint64_t) and
         Launch::max_entries <= CBCD_FACE_OFFSET_MASK;
}

// The wire/parameter layout is five uint32 fields followed by two uint16 fields.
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
// NOLINTNEXTLINE(misc-redundant-expression): Profiles may share class extents deliberately.
static_assert(IsCBCDLaunchLayoutValid<CBCD_LAUNCH_CLASS_BYTES[0]>() and
                IsCBCDLaunchLayoutValid<CBCD_LAUNCH_CLASS_BYTES[1]>() and
                IsCBCDLaunchLayoutValid<CBCD_LAUNCH_CLASS_BYTES[2]>(),
              "Device CBC launch header, slots, entries or metadata extent changed.");

} // namespace opensn::gpu_kernel
