// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/psi_local_storage.h"
#include "framework/simd/simd_allocator.h"
#include <vector>

namespace opensn
{

/**
 * Angular flux on the host, laid out cell > angle set > direction > group > node.
 *
 * With O_c the nodes of the local cells before cell c, N_c the nodes of cell c, A the directions
 * and G the groups of the groupset, S the directions of the angle sets before the one holding
 * direction d, and k the position of d in its angle set, group g of direction d at node i of cell
 * c is at O_c * A * G + ((S + k) * G + g) * N_c + i. The N_c * G values of one cell and direction
 * are contiguous, group by group, which is how the CPU sweep kernels hold the solution.
 */
class CpuPsiLocalStorage final : public PsiLocalStorage
{
public:
  double& Get(std::uint32_t cell_local_id,
              std::uint32_t angle,
              std::size_t groupset_id,
              unsigned int group,
              std::uint32_t node) override
  {
    return data_[groupset_id][Index(cell_local_id, angle, groupset_id, group, node)];
  }

  const double& Get(std::uint32_t cell_local_id,
                    std::uint32_t angle,
                    std::size_t groupset_id,
                    unsigned int group,
                    std::uint32_t node) const override
  {
    return data_[groupset_id][Index(cell_local_id, angle, groupset_id, group, node)];
  }

  /**
   * The G * N_c values of a cell and direction, group-major: group g at node i is entry
   * g * N_c + i. The groupset must be allocated.
   */
  double*
  GetCellAngleData(std::uint32_t cell_local_id, std::uint32_t angle, std::size_t groupset_id)
  {
    return data_[groupset_id].data() + CellAngleOffset(cell_local_id, angle, groupset_id);
  }

  /// Read-only overload of GetCellAngleData.
  const double*
  GetCellAngleData(std::uint32_t cell_local_id, std::uint32_t angle, std::size_t groupset_id) const
  {
    return data_[groupset_id].data() + CellAngleOffset(cell_local_id, angle, groupset_id);
  }

  void Allocate(std::size_t groupset_id) override;
  void Release(std::size_t groupset_id) override;
  void Zero(std::size_t groupset_id) override;
  bool IsAllocated(std::size_t groupset_id) const override
  {
    return groupset_id < allocated_.size() and allocated_[groupset_id];
  }

protected:
  std::size_t
  CellAngleOffset(std::uint32_t cell_local_id, std::uint32_t angle, std::size_t groupset_id) const
  {
    return cell_offsets_[cell_local_id] * groupset_strides_[groupset_id] +
           angle_offsets_[groupset_id][angle] * GetCellNumNodes(cell_local_id);
  }

  std::size_t Index(std::uint32_t cell_local_id,
                    std::uint32_t angle,
                    std::size_t groupset_id,
                    unsigned int group,
                    std::uint32_t node) const override
  {
    return CellAngleOffset(cell_local_id, angle, groupset_id) +
           static_cast<std::size_t>(group) * GetCellNumNodes(cell_local_id) + node;
  }

  double* HostData(std::size_t groupset_id) override { return data_.at(groupset_id).data(); }
  const double* HostData(std::size_t groupset_id) const override
  {
    return data_.at(groupset_id).data();
  }
  void ResizeGroupsets(std::size_t num_groupsets) override;
  bool HasSameLayoutAs(const PsiLocalStorage& other) const override;

private:
  /// Buffers of the groupsets, with SIMD-aligned base addresses.
  std::vector<SimdVector<double>> data_;
  /// Whether each groupset is allocated. An empty partition holds no values when allocated.
  std::vector<bool> allocated_;
};

/**
 * Returns `psi` as CPU storage, which every host sweep chunk writes. Throws std::logic_error if it
 * is another storage.
 */
CpuPsiLocalStorage& AsCpuPsiLocalStorage(PsiLocalStorage& psi);

/// Read-only overload of AsCpuPsiLocalStorage.
const CpuPsiLocalStorage& AsCpuPsiLocalStorage(const PsiLocalStorage& psi);

} // namespace opensn
