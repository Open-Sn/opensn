// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once
#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/cell_outflow_view.h"
#include <map>
#include <memory>
#include <utility>

namespace opensn
{

class Mesh;

/**
 * Active face-group entries in a device bank.
 * The groupset supplies the layout.
 */
struct DeviceOutflowSlice
{
  double* data = nullptr;
  std::size_t count = 0;
  unsigned int max_grid_blocks = 0;
};

/**
 * Contiguous storage manager for local face outflow tallies.
 *
 * The bank owns the outflow values and builds one CellOutflowView per local cell. Each view stores
 * offsets into the bank's contiguous storage for every cell face.
 */
class OutflowBank
{
public:
  OutflowBank() = default;
  OutflowBank(OutflowBank&&) noexcept = default;
  OutflowBank& operator=(OutflowBank&&) noexcept = default;

  /**
   * Construct outflow storage and cell-local views for a mesh.
   * \param grid Local mesh used to discover cell faces.
   * \param num_groups Number of energy groups stored per face.
   * \param include_internal_faces If true, allocate storage for internal faces in addition to
   * physical boundary faces.
   */
  OutflowBank(const Mesh& grid, unsigned int num_groups, bool include_internal_faces);

  /**
   * Transfer cell-local outflow views to the caller.
   * \return Views indexed by local cell id.
   * \note After this operation, the bank no longer owns the view collection, but the returned views
   * still refer to this bank's outflow storage.
   */
  std::vector<CellOutflowView> GetCellOutflowViews() { return std::move(views_); }

  /// Return a writable borrow of the fixed-size storage, valid until the next solver operation.
  std::vector<double>& GetOutflowData()
  {
    if (host_access_ and *host_access_)
      (*host_access_)(OutflowHostAccess::WRITE);
    return outflows_;
  }

  /// Return a read-only borrow of the published data until the next solver operation.
  const std::vector<double>& ReadOutflowData() const
  {
    Publish();
    return outflows_;
  }

  /// Publish pending values for a host reader without marking the host copy writable.
  void Publish() const
  {
    if (host_access_ and *host_access_)
      (*host_access_)(OutflowHostAccess::READ);
  }

  /// Replace all values from a snapshot of the same size, discarding pending device values.
  void OverwriteOutflowData(std::span<const double> values);

  /// Stable hook shared with a device carrier; moving the bank preserves view hook addresses.
  std::shared_ptr<OutflowHostObserver> GetHostAccessCallback() const { return host_access_; }

  /**
   * Return the first group offset for a face.
   * \param cell_local_idx Cell index local to the current process.
   * \param face_idx Face index local to the cell.
   * \return Offset of the face's first group value in the contiguous outflow storage.
   * \throw std::out_of_range If the cell-face pair is not present.
   */
  std::uint64_t GetOffset(std::uint32_t cell_local_idx, std::uint32_t face_idx) const;

  /// Return whether a face has contiguous outflow storage.
  bool HasOffset(std::uint32_t cell_local_idx, std::uint32_t face_idx) const;

  /**
   * Return whether the bank stores outflow for faces of one kind.
   * If this is false, no face of this kind has storage, and the caller need not read the cell view.
   *
   * \param has_neighbor Whether the face has a neighbor cell.
   * \return False if the bank stores no outflow for this kind of face.
   */
  bool StoresOutflow(bool has_neighbor) const noexcept
  {
    return include_internal_faces_ or not has_neighbor;
  }

  /// Return the number of contiguous outflow values.
  std::size_t GetSize() const { return outflows_.size(); }

private:
  std::shared_ptr<OutflowHostObserver> host_access_ = std::make_shared<OutflowHostObserver>();

  /**
   * Group-wise outflow values for all local faces.
   * Energy groups are the most contiguous index.
   */
  std::vector<double> outflows_;

  /**
   * Map from packed cell-face indices to contiguous outflow offsets.
   * Each offset points to the first energy group for the face.
   */
  std::map<std::uint64_t, std::uint64_t> cellface_map_;

  /// Cell-local views into the contiguous outflow storage.
  std::vector<CellOutflowView> views_;
  /// Whether the bank stores outflow for faces that have a neighbor cell.
  bool include_internal_faces_ = false;
};

} // namespace opensn
