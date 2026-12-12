// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/psi_local_storage.h"
#include "caribou/main.hpp"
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
 * The host copy is authoritative outside a sweep. A sweep that writes the device values copies
 * them to the host when it ends (CopyToHost). A write through the non-const Get marks the groupset
 * as changed on the host, and CopyToDeviceIfHostChanged uploads it before a sweep reads the device
 * values. With integrated memory (LBSProblem::HasIntegratedMemory) there is no separate host copy:
 * host access goes through the device pointer and the copy functions do nothing.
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
    host_changed_[groupset_id] = true;
    return HostData(groupset_id)[Index(cell_local_id, angle, groupset_id, group, node)];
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
  void HostValuesChanged(std::size_t groupset_id) override { CopyToDevice(groupset_id); }
  void ResizeGroupsets(std::size_t num_groupsets) override;
  void BuildDerivedMaps() override;
  bool HasSameLayoutAs(const PsiLocalStorage& other) const override;

private:
  /// Host copy (empty with integrated memory) and device values of each groupset.
  std::vector<std::pair<crb::HostVector<double>, crb::DeviceMemory<double>>> data_;
  /// Whether each groupset is allocated. An empty partition holds no values when allocated.
  std::vector<bool> allocated_;
  /// Whether each groupset's host values were written through Get since the copies last matched.
  std::vector<bool> host_changed_;
  /// Per groupset, S * G for each direction number.
  std::vector<std::vector<std::uint64_t>> angleset_offsets_;
  /// Per groupset, n * G for each direction number.
  std::vector<std::vector<std::uint64_t>> angleset_strides_;
};

} // namespace opensn
