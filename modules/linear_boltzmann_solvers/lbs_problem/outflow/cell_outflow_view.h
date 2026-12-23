// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <vector>

namespace opensn
{

/// Use of the outflow bank by a host operation.
enum class OutflowHostAccess
{
  READ,     ///< Reads values.
  WRITE,    ///< Changes some values, so the host copy must hold the current values first.
  OVERWRITE ///< Replaces all values, so pending device values are discarded.
};

using OutflowHostObserver = std::function<void(OutflowHostAccess)>;

/**
 * Non-owning view of group-wise outflow values for the faces of one local cell.
 *
 * Face offsets are relative to the first outflow value assigned to the cell.
 */
class CellOutflowView
{
public:
  CellOutflowView() = default;

  /**
   * Construct a view for a cell with a fixed face count and energy group count.
   * \param num_faces Number of faces on the viewed cell.
   * \param num_groups Number of energy groups stored per face.
   */
  CellOutflowView(std::size_t num_faces, unsigned int num_groups)
    : num_faces_(num_faces), num_groups_(num_groups)
  {
  }

  /**
   * Attach the bank's stable host-observation hook; the bank must outlive this view.
   * \param callback Hook owned by the bank, or null for no observation.
   */
  void SetHostAccessCallback(const OutflowHostObserver* callback) { host_access_ = callback; }

  /// Return whether the view was initialized with at least one face or group.
  bool IsInitialized() const { return num_faces_ > 0 or num_groups_ > 0; }

  /// Return whether face offset metadata has been allocated.
  bool HasFaceOffsets() const { return not face_offsets_.empty(); }

  /// Allocate face offset metadata.
  void InitializeFaceOffsets()
  {
    face_offsets_.reserve(num_faces_);
    face_offsets_.assign(num_faces_, static_cast<std::int64_t>(-1));
  }

  /**
   * Assign the first outflow value for this cell.
   * \param outflow Pointer to the first group-wise outflow value owned by the outflow bank.
   * \note The view does not own the assigned storage.
   */
  void Assign(double* outflow) { outflow_ = outflow; }

  /**
   * Set the group-wise outflow offset for a face.
   * \param f Face index local to the viewed cell.
   * \param offset Offset of the face's first group value relative to the cell outflow pointer.
   */
  void SetFaceOffset(std::size_t f, std::int64_t offset)
  {
    assert(f < num_faces_ && "CellOutflowView::SetFaceOffset face index out of range.");
    assert(f < face_offsets_.size() &&
           "CellOutflowView::SetFaceOffset called before face offsets were initialized.");
    face_offsets_[f] = offset;
  }

  /**
   * Set one face-group outflow value to zero when storage exists.
   * \param f Face index local to the viewed cell.
   * \param g Energy group index.
   */
  void Zero(std::size_t f, unsigned int g)
  {
    const auto offset = GetOffset(f, g);
    if (offset >= 0)
    {
      ObserveHost(OutflowHostAccess::WRITE);
      outflow_[offset] = 0.0;
    }
  }

  /// Multiply the stored outflow on local face f in energy group g by the flux correction.
  void Scale(std::size_t f, unsigned int g, double ratio)
  {
    const auto offset = GetOffset(f, g);
    if (offset >= 0)
    {
      ObserveHost(OutflowHostAccess::WRITE);
      outflow_[offset] *= ratio;
    }
  }

  /**
   * Borrow a face's contiguous group slice for immediate writes, or an empty view if absent.
   * The requested range must be within the cell's groups. The borrow is valid until the next
   * solver operation or outflow storage rebuild. A writable borrow synchronizes locally and
   * makes the host copy authoritative.
   *
   * \param f Face index local to the cell.
   * \param first_group First energy group in the slice.
   * \param count Number of consecutive groups in the slice.
   * \return Writable group slice, or an empty span if storage or the group range is invalid.
   */
  std::span<double>
  GetWritableFaceGroups(std::size_t f, unsigned int first_group, unsigned int count)
  {
    if (first_group >= num_groups_ or count > num_groups_ - first_group)
      return {};
    const auto offset = GetOffset(f, first_group);
    if (offset < 0)
      return {};
    ObserveHost(OutflowHostAccess::WRITE);
    return {outflow_ + offset, count};
  }

  /**
   * Return writable outflow storage for a face starting at group g.
   * The outflow values for the face are contiguous in energy group order.
   *
   * \param f Face index local to the viewed cell.
   * \param g First energy group to access. Use an index below the number of groups.
   * \return Borrowed pointer to group g, or nullptr if the face has no storage.
   */
  double* GetFaceOutflow(std::size_t f, unsigned int g)
  {
    const auto offset = GetOffset(f, g);
    if (offset < 0)
      return nullptr;
    ObserveHost(OutflowHostAccess::WRITE);
    return outflow_ + offset;
  }

  /**
   * Add a contribution to one face-group outflow value when storage exists.
   * \param f Face index local to the viewed cell.
   * \param g Energy group index.
   * \param intS_mu_psi Surface-integral contribution to the outflow tally.
   */
  void Add(std::size_t f, unsigned int g, double intS_mu_psi)
  {
    const auto offset = GetOffset(f, g);
    if (offset >= 0)
    {
      ObserveHost(OutflowHostAccess::WRITE);
      outflow_[offset] += intS_mu_psi;
    }
  }

  /**
   * Return one face-group outflow value, or zero when storage is absent.
   * \param f Face index local to the viewed cell.
   * \param g Energy group index.
   * \return Stored outflow tally for the face and group.
   */
  double Get(std::size_t f, unsigned int g) const
  {
    const auto offset = GetOffset(f, g);
    if (offset < 0)
      return 0.0;
    ObserveHost(OutflowHostAccess::READ);
    return outflow_[offset];
  }

private:
  /**
   * Call the hook, if any, before a host access.
   * \param access How the host operation uses the outflow data.
   */
  void ObserveHost(OutflowHostAccess access) const
  {
    if (host_access_ and *host_access_)
      (*host_access_)(access);
  }

  /// Borrowed hook called before each host access, or null.
  const OutflowHostObserver* host_access_ = nullptr;

  /**
   * Return the storage offset for a face-group pair, or a negative value when storage is absent.
   * \param f Face index local to the viewed cell.
   * \param g Energy group index.
   * \return Relative offset into the assigned outflow storage.
   */
  std::int64_t GetOffset(std::size_t f, unsigned int g) const
  {
    if (f >= num_faces_)
      return -1;

    assert(g < num_groups_ && "CellOutflowView group index out of range.");
    if (outflow_ == nullptr or f >= face_offsets_.size() or face_offsets_[f] < 0 or
        g >= num_groups_)
      return -1;

    return face_offsets_[f] + static_cast<std::int64_t>(g);
  }

  /// Number of faces on the viewed cell.
  std::size_t num_faces_ = 0;

  /// Number of energy groups stored per face.
  unsigned int num_groups_ = 0;

  /// Pointer to the first outflow value for the viewed cell.
  double* outflow_ = nullptr;

  /**
   * Relative offset into the cell outflow array for each face.
   * Faces without allocated outflow storage are assigned to -1.
   */
  std::vector<std::int64_t> face_offsets_;
};

} // namespace opensn
