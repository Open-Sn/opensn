// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace opensn
{

class Mesh;
class SpatialDiscretization;
class LBSGroupset;

/**
 * Local angular flux of every groupset, one value per local cell node, direction, and group.
 *
 * The values of a groupset are laid out in the order in which the sweeps traverse them: cells by
 * local ID, then the angle sets of the groupset in aggregation order, then their directions and
 * groups, with the nodes of the cell placed so that a sweep writes them in memory order. Where
 * the nodes go is the choice of the derived class:
 *
 * - CpuPsiLocalStorage (cell > angle set > direction > group > node) keeps the nodes of one
 *   direction and group together, as the CPU sweep kernels solve them.
 * - GpuPsiLocalStorage (cell > angle set > node > direction > group) keeps the directions and
 *   groups of one angle set and node together, as the threads of a GPU sweep kernel write them.
 *
 * Restart files, angular-flux files, and the Python API use the nodal order of the spatial
 * discretization's NODAL unknown storage: node > direction > group. GetNodalVector and
 * SetNodalVector convert to and from it.
 *
 * Elements are addressed by direction number, so every layout reads and writes the same values.
 * After a device sweep writes the values, the first host access refreshes the host copy if needed.
 * Allocate, Zero, CopyFrom and SetNodalVector keep the host and device copies synchronized.
 * A write through non-const Get changes the host copy. CopyToDeviceIfHostChanged uploads it
 * before device code uses it.
 */
class PsiLocalStorage
{
public:
  /// Angular structure of one groupset.
  struct GroupsetLayout
  {
    /// Number of groups of the groupset.
    unsigned int num_groups = 0;
    /// Direction numbers of each angle set, in the order in which the sweeps traverse them.
    std::vector<std::vector<std::uint32_t>> angle_sets;

    bool operator==(const GroupsetLayout& other) const = default;
  };

  PsiLocalStorage() = default;
  PsiLocalStorage(const PsiLocalStorage&) = delete;
  PsiLocalStorage& operator=(const PsiLocalStorage&) = delete;
  virtual ~PsiLocalStorage() = default;

  /**
   * Builds the index maps from the cells of a mesh and the angle sets of the groupsets.
   * Every groupset must have an angle aggregation. If the layout of an allocated groupset changes,
   * its values are carried over by cell, node, direction number, and group. A groupset whose
   * number of values changes is released.
   */
  void Configure(const Mesh& grid,
                 const SpatialDiscretization& discretization,
                 const std::vector<LBSGroupset>& groupsets);

  /// Builds the index maps from explicit groupset layouts. See the overload above.
  void Configure(const Mesh& grid,
                 const SpatialDiscretization& discretization,
                 const std::vector<GroupsetLayout>& layouts);

  /// Number of configured groupsets.
  std::size_t GetNumGroupsets() const { return layouts_.size(); }

  /// Angular structure of a groupset.
  const GroupsetLayout& GetLayout(std::size_t groupset_id) const
  {
    return layouts_.at(groupset_id);
  }

  /**
   * Angular flux of group `group` of the groupset (groupset-local index) and direction `angle`
   * (direction number of the groupset's quadrature) at node `node` of local cell `cell_local_id`.
   * The groupset must be allocated.
   */
  virtual double& Get(std::uint32_t cell_local_id,
                      std::uint32_t angle,
                      std::size_t groupset_id,
                      unsigned int group,
                      std::uint32_t node) = 0;

  /// Read-only element access. See the non-const overload.
  virtual const double& Get(std::uint32_t cell_local_id,
                            std::uint32_t angle,
                            std::size_t groupset_id,
                            unsigned int group,
                            std::uint32_t node) const = 0;

  /// Allocates a groupset's values, zeroed. Does nothing if it is allocated.
  virtual void Allocate(std::size_t groupset_id) = 0;

  /// Frees a groupset's values.
  virtual void Release(std::size_t groupset_id) = 0;

  /// Sets an allocated groupset's values to zero. Does nothing for an unallocated groupset.
  virtual void Zero(std::size_t groupset_id) = 0;

  /// Whether a groupset's values are allocated.
  virtual bool IsAllocated(std::size_t groupset_id) const = 0;

  /**
   * Copies a groupset's values from another storage configured with the same groupset layouts and
   * mesh. Releases the groupset if `other` does not hold it, allocates it otherwise.
   */
  void CopyFrom(const PsiLocalStorage& other, std::size_t groupset_id);

  /**
   * Publish a scratch groupset's values. The scratch values may change.
   *
   * \param scratch Storage with the same groupset layouts and mesh.
   * \param groupset_id Groupset index.
   */
  virtual void AdoptFrom(PsiLocalStorage& scratch, std::size_t groupset_id)
  {
    CopyFrom(scratch, groupset_id);
  }

  /**
   * Check whether both storages hold the same groupsets, with the same cells, directions and
   * groups.
   *
   * \param other Storage to compare with.
   * \return True if the unknowns are the same. Their order may differ.
   */
  bool HasSameUnknownsAs(const PsiLocalStorage& other) const;

  /**
   * Form the BDF2 starting state (1 + weight) psi - weight `history` of an allocated groupset in
   * this storage and move its former values to `history`. The two storages may order their values
   * differently.
   *
   * \param history Storage of the older values, overwritten with the former values of this storage.
   * \param groupset_id Groupset index.
   * \param weight Extrapolation weight.
   * \throw std::invalid_argument If `history` is this storage or holds other unknowns.
   */
  void FormBDF2StartingState(PsiLocalStorage& history, std::size_t groupset_id, double weight);

  /**
   * Mark the host copy stale after asynchronous device writes have completed.
   * \param groupset_id Groupset index.
   */
  virtual void MarkDeviceValuesChanged(std::size_t groupset_id) {}

  /// Number of values of a groupset when allocated: local nodes times directions times groups.
  std::size_t Size(std::size_t groupset_id) const
  {
    return num_local_nodes_ * groupset_strides_.at(groupset_id);
  }

  /// A groupset's values in nodal order, or an empty vector if it is not allocated.
  std::vector<double> GetNodalVector(std::size_t groupset_id) const;

  /**
   * Sets a groupset's values from a vector in nodal order. Allocates the groupset if needed.
   *
   * An empty vector releases the groupset only where Size() is not zero. On a rank whose partition
   * holds no values of the groupset (Size() is zero), an empty vector is a vector of every value,
   * so it allocates the zero-sized groupset or keeps it allocated. A caller that must release the
   * groupset on every rank calls Release(). Throws std::invalid_argument for a nonempty vector of
   * any other size than Size().
   */
  void SetNodalVector(std::size_t groupset_id, const std::vector<double>& values);

  /// Copies a groupset's device values to the host. Does nothing without a separate device copy.
  virtual void CopyToHost(std::size_t groupset_id) {}

  /// Copies a groupset's host values to the device. Does nothing without a separate device copy.
  virtual void CopyToDevice(std::size_t groupset_id) {}

  /**
   * Copies a groupset's host values to the device if an element was written through the
   * non-const Get since the two copies last matched. Does nothing without a separate device copy.
   */
  virtual void CopyToDeviceIfHostChanged(std::size_t groupset_id) {}

  /// Number of nodes of the local cells before cell `cell_local_id`.
  std::uint64_t GetCellNodeOffset(std::uint32_t cell_local_id) const
  {
    return cell_offsets_[cell_local_id];
  }

  /// Number of nodes of local cell `cell_local_id`.
  std::uint32_t GetCellNumNodes(std::uint32_t cell_local_id) const
  {
    return static_cast<std::uint32_t>(cell_offsets_[cell_local_id + 1] -
                                      cell_offsets_[cell_local_id]);
  }

  /// Node offsets of the local cells by local ID, with the total node count as the last entry.
  const std::vector<std::uint64_t>& GetCellNodeOffsets() const { return cell_offsets_; }

  /// Directions times groups of a groupset: the values of one node.
  std::size_t GetGroupsetStride(std::size_t groupset_id) const
  {
    return groupset_strides_.at(groupset_id);
  }

  /**
   * (S + k) * G for a direction, where S is the number of directions in the angle sets before the
   * one holding it, k its position in that angle set, and G the number of groups.
   */
  std::uint64_t GetAngleOffset(std::size_t groupset_id, std::uint32_t angle) const
  {
    return angle_offsets_[groupset_id][angle];
  }

  /// Total number of local nodes.
  std::uint64_t GetNumLocalNodes() const { return num_local_nodes_; }

protected:
  /// Position of an element in the groupset's values.
  virtual std::size_t Index(std::uint32_t cell_local_id,
                            std::uint32_t angle,
                            std::size_t groupset_id,
                            unsigned int group,
                            std::uint32_t node) const = 0;

  /// Host values of an allocated groupset.
  virtual double* HostData(std::size_t groupset_id) = 0;
  virtual const double* HostData(std::size_t groupset_id) const = 0;

  /**
   * Return host storage for writing every value, followed by HostValuesChanged.
   *
   * \param groupset_id Groupset index.
   * \return Host storage, which may hold stale values.
   */
  virtual double* HostDataForOverwrite(std::size_t groupset_id) { return HostData(groupset_id); }

  /// Called after the host values of a groupset were written in bulk, to write them through.
  virtual void HostValuesChanged(std::size_t groupset_id) {}

  /**
   * Form the BDF2 starting state on the device. See FormBDF2StartingState.
   *
   * \param history Storage of the older values.
   * \param groupset_id Groupset index.
   * \param weight Extrapolation weight.
   * \return True if done, false if a store has no device values or the layouts differ.
   */
  virtual bool
  FormBDF2StartingStateOnDevice(PsiLocalStorage& history, std::size_t groupset_id, double weight)
  {
    return false;
  }

  /// Resizes the per-groupset containers. Groupsets beyond the new count are released first.
  virtual void ResizeGroupsets(std::size_t num_groupsets) = 0;

  /// Builds maps a derived layout needs, after the base maps are set.
  virtual void BuildDerivedMaps() {}

  /// Whether `other` stores its values at the same positions as this storage.
  virtual bool HasSameLayoutAs(const PsiLocalStorage& other) const;

  /// Node offsets of the local cells, by local ID, with the total as the last entry.
  std::vector<std::uint64_t> cell_offsets_;
  /// Per groupset, (S + k) * G for each direction number.
  std::vector<std::vector<std::uint64_t>> angle_offsets_;
  /// Per groupset, directions times groups.
  std::vector<std::size_t> groupset_strides_;
  /// Angular structure of each groupset.
  std::vector<GroupsetLayout> layouts_;
  /// Total number of local nodes.
  std::uint64_t num_local_nodes_ = 0;
};

/**
 * Creates the angular-flux storage of a problem: GPU storage if `use_gpus`, CPU storage otherwise.
 * Throws if `use_gpus` and OpenSn was built without GPU support.
 */
std::unique_ptr<PsiLocalStorage> MakePsiLocalStorage(bool use_gpus);

} // namespace opensn
