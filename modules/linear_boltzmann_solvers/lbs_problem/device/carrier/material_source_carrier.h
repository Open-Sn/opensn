// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/source_functions/source_flags.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include "caribou/main.hpp"
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace crb = caribou;

namespace opensn
{

class LBSGroupset;
class LBSProblem;
class MultiGroupXS;

/**
 * Device copies of the cross sections and local mesh data that build the scattering and prompt
 * fission source moments of a groupset on the GPU.
 */
class MaterialSourceCarrier
{
public:
  /**
   * Copies the transfer and production matrices of the problem's mode (adjoint or forward) and the
   * material of every local node to the device.
   *
   * \param lbs_problem Problem whose cross sections and local mesh are copied.
   * \throw std::overflow_error If the group, moment, material, or node counts exceed 32 bits.
   * \throw std::logic_error If the local nodes are not numbered cell by cell.
   */
  explicit MaterialSourceCarrier(const LBSProblem& lbs_problem);

  /**
   * Whether Apply computes every term of `terms` for `lbs_problem`. Apply computes the within- and
   * across-groupset scattering and prompt fission sources of a steady-state problem in the mode the
   * carrier was built for, and needs at least one scattering term. Refreshes the cached matrices
   * when the cross-section objects or their revisions change. Call before Apply on the same thread.
   * \throw std::runtime_error If a material no longer covers all problem groups.
   */
  bool Supports(const LBSProblem& lbs_problem, SourceFlags terms) const;

  /**
   * Sets the groupset's block of `q_device` to its initial values plus the sources of `terms`
   * computed from `phi`. Every entry of the block is written. The call returns after the device has
   * finished.
   *
   * \param groupset Groupset whose groups receive the sources.
   * \param phi Host flux moments the sources are computed from. Only the blocks that `terms` read
   *        through a nonzero pattern of the cross sections are uploaded.
   * \param q_device Device copy of the whole source-moment vector, in the problem layout.
   * \param terms Source terms; Supports(terms) must be true.
   * \param own_block_device Optional device copy of the groupset's own flux block, used instead of
   *        uploading that block of `phi`.
   * \param initial_block Optional host values the groupset's block starts from, in the layout of
   *        that block.
   * \param initial_block_device Optional device copy of the values the groupset's block starts
   *        from. Without either initial value, the block starts at zero.
   * \throw std::invalid_argument If a pointer is null, a block has the wrong size, or both initial
   *        values are given.
   */
  void Apply(const LBSGroupset& groupset,
             const GroupsetBlockedSpan<const double>& phi,
             double* q_device,
             SourceFlags terms,
             const double* own_block_device = nullptr,
             std::span<const double> initial_block = {},
             const double* initial_block_device = nullptr);

private:
  /// Data that must change together when the cross sections change.
  struct MaterialData
  {
    /// Whether any material is fissionable.
    bool any_fissionable = false;
    /// Cross sections of each material and their revision when the carrier copied them.
    std::vector<std::pair<const MultiGroupXS*, std::uint64_t>> xs_revisions;
    /// Whether a transfer matrix of any material has a nonzero entry from a group of the second
    /// block to a group of the first, by first block and then second block.
    std::vector<std::uint8_t> scatter_couples_blocks;

    /// Start of each (material, moment, group) row in the sparse transfer matrices, plus the end.
    crb::DeviceMemory<std::uint64_t> scatter_row_offsets;
    /// Source group of each sparse transfer-matrix entry.
    crb::DeviceMemory<std::uint32_t> scatter_columns;
    /// Value of each sparse transfer-matrix entry.
    crb::DeviceMemory<double> scatter_values;
    /// Dense production matrix of each fissionable material, by destination and then source group.
    crb::DeviceMemory<double> production;
    /// Index of each material's matrix in production, or the largest uint32 value for a material
    /// that is not fissionable.
    crb::DeviceMemory<std::uint32_t> production_index;
  };

  MaterialData BuildMaterialData(const LBSProblem& lbs_problem) const;
  mutable MaterialData materials_;

  std::size_t num_groups_ = 0;
  std::size_t num_moments_ = 0;
  std::size_t num_cells_ = 0;
  bool adjoint_ = false;
  /// Offset of each block in the whole flux-moment vector.
  std::vector<std::size_t> block_offsets_;
  /// Number of entries in each block, excluding padding between blocks.
  std::vector<std::size_t> block_sizes_;
  /// Block of each group.
  std::vector<std::size_t> group_block_;
  /// Material index of each local cell.
  crb::DeviceMemory<std::uint32_t> cell_materials_;
  /// Local node index of each local cell's first node, plus the node count.
  crb::DeviceMemory<std::uint32_t> cell_node_offsets_;
  /// FluxMomentLayout::MapDOF(0, 0, g) of each group g.
  crb::DeviceMemory<std::uint64_t> group_base_;
  /// FluxMomentLayout::GetMomentStride(g) of each group g.
  crb::DeviceMemory<std::uint32_t> group_stride_;
  /// Harmonic degree of each moment group, the first moment of each, and the moments by degree.
  crb::DeviceMemory<std::uint32_t> ell_values_;
  crb::DeviceMemory<std::uint32_t> ell_moment_offsets_;
  crb::DeviceMemory<std::uint32_t> ell_moments_;
  std::size_t num_ells_ = 0;
  /// Device copy of the flux moments, in the problem layout.
  crb::DeviceMemory<double> phi_;
};

} // namespace opensn
