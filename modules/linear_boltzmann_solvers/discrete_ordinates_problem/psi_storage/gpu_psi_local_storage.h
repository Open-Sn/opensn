// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/psi_local_storage.h"
#include "caribou/main.hpp"
#include <atomic>
#include <deque>
#include <mutex>
#include <utility>
#include <vector>

namespace crb = caribou;

namespace opensn
{

/**
 * Angular flux on the device with a host copy, laid out cell > angle set > node > direction >
 * group.
 *
 * With O_c the nodes of the local cells before cell c, N_c the nodes of cell c, A the directions
 * and G the groups of the groupset, S the directions of the angle sets before the one holding
 * direction d, n the size of that angle set, and k the position of d in it, group g of direction d
 * at node i of cell c is at O_c * A * G + S * G * N_c + i * n * G + k * G + g. For a fixed node,
 * the threads of a GPU sweep kernel, which enumerate (k, g) of one angle set, write consecutive
 * addresses.
 *
 * A sweep that writes the device values leaves them on the device until an operation reads them
 * on the host. A write through non-const Get marks the device copy stale, and
 * CopyToDeviceIfHostChanged uploads those values before a sweep reads them. With integrated
 * memory (LBSProblem::HasIntegratedMemory), host access uses the device allocation directly.
 */
class GpuPsiLocalStorage final : public PsiLocalStorage
{
public:
  double& Get(std::uint32_t cell_local_id,
              std::uint32_t angle,
              std::size_t groupset_id,
              unsigned int group,
              std::uint32_t node) override
  {
    auto* values = HostData(groupset_id);
    if (not data_[groupset_id].first.empty())
      state_[groupset_id].store(CopyState::HOST_MODIFIED, std::memory_order_relaxed);
    return values[Index(cell_local_id, angle, groupset_id, group, node)];
  }

  const double& Get(std::uint32_t cell_local_id,
                    std::uint32_t angle,
                    std::size_t groupset_id,
                    unsigned int group,
                    std::uint32_t node) const override
  {
    return HostData(groupset_id)[Index(cell_local_id, angle, groupset_id, group, node)];
  }

  void Allocate(std::size_t groupset_id) override;
  void Release(std::size_t groupset_id) override;
  void Zero(std::size_t groupset_id) override;
  bool IsAllocated(std::size_t groupset_id) const override
  {
    return groupset_id < allocated_.size() and allocated_[groupset_id];
  }

  void AdoptFrom(PsiLocalStorage& scratch, std::size_t groupset_id) override;
  void MarkDeviceValuesChanged(std::size_t groupset_id) override;
  void CopyToHost(std::size_t groupset_id) override;
  void CopyToDevice(std::size_t groupset_id) override;
  void CopyToDeviceIfHostChanged(std::size_t groupset_id) override;

  /// Device values of a groupset, or nullptr if it is not allocated or holds no values.
  double* GetDeviceData(std::size_t groupset_id)
  {
    return IsAllocated(groupset_id) ? data_[groupset_id].second.get() : nullptr;
  }

  /// S * G for a direction: the directions of the angle sets before its own times the groups.
  std::uint64_t GetAngleSetOffset(std::size_t groupset_id, std::uint32_t angle) const
  {
    return angleset_offsets_[groupset_id][angle];
  }

  /// n * G for a direction: the size of its angle set times the groups.
  std::uint64_t GetAngleSetStride(std::size_t groupset_id, std::uint32_t angle) const
  {
    return angleset_strides_[groupset_id][angle];
  }

protected:
  std::size_t Index(std::uint32_t cell_local_id,
                    std::uint32_t angle,
                    std::size_t groupset_id,
                    unsigned int group,
                    std::uint32_t node) const override
  {
    const auto angleset_offset = angleset_offsets_[groupset_id][angle];
    return cell_offsets_[cell_local_id] * groupset_strides_[groupset_id] +
           angleset_offset * GetCellNumNodes(cell_local_id) +
           node * angleset_strides_[groupset_id][angle] +
           (angle_offsets_[groupset_id][angle] - angleset_offset) + group;
  }

  double* HostData(std::size_t groupset_id) override;
  const double* HostData(std::size_t groupset_id) const override;
  double* HostDataForOverwrite(std::size_t groupset_id) override;
  void HostValuesChanged(std::size_t groupset_id) override { CopyToDevice(groupset_id); }
  bool FormBDF2StartingStateOnDevice(PsiLocalStorage& history,
                                     std::size_t groupset_id,
                                     double weight) override;
  void ResizeGroupsets(std::size_t num_groupsets) override;
  void BuildDerivedMaps() override;
  bool HasSameLayoutAs(const PsiLocalStorage& other) const override;

private:
  /// Relation between the host and device copies of a groupset.
  enum class CopyState
  {
    SYNCHRONIZED,
    HOST_MODIFIED,
    DEVICE_MODIFIED
  };

  /**
   * Return host-accessible storage, downloading into the mutable cache if needed.
   * Several threads may call it at the same time.
   *
   * \param groupset_id Groupset index.
   * \return Host copy of the values, or the device allocation with integrated memory.
   */
  double* CurrentHostData(std::size_t groupset_id) const;

  /**
   * Download the current device values with download_mutex_ held.
   * \param groupset_id Groupset index.
   */
  void Download(std::size_t groupset_id) const;

  /// Host copy (empty with integrated memory) and device values of each groupset.
  mutable std::vector<std::pair<crb::HostVector<double>, crb::DeviceMemory<double>>> data_;
  /// Whether each groupset is allocated. An empty partition holds no values when allocated.
  std::vector<bool> allocated_;
  /// Copy state of each groupset. Const host readers share the first download.
  mutable std::deque<std::atomic<CopyState>> state_;
  /// Mutex that serializes downloads by const host readers.
  mutable std::mutex download_mutex_;
  /// Per groupset, S * G for each direction number.
  std::vector<std::vector<std::uint64_t>> angleset_offsets_;
  /// Per groupset, n * G for each direction number.
  std::vector<std::vector<std::uint64_t>> angleset_strides_;
};

} // namespace opensn
