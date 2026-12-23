// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/device/view/inline_macro.h"
#include <array>
#include <cstdint>

namespace opensn
{

/**
 * Header of one face.
 * The headers of a cell are contiguous and come before the face matrices.
 */
struct FaceHeader
{
  /// Offset in bytes of the face matrices from the end of the headers of the cell.
  std::uint64_t data_offset;
  /// Number of face nodes.
  std::uint64_t num_nodes;
  /// Outflow tally of the face on the device, or null.
  double* outflow;
  /// Outward unit normal of the face.
  std::array<double, 3> normal;
};

static_assert(sizeof(FaceHeader) ==
              2 * sizeof(std::uint64_t) + sizeof(double*) + 3 * sizeof(double));

// NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast,
//             cppcoreguidelines-pro-type-member-init,
//             modernize-use-auto,
//             bugprone-implicit-widening-of-multiplication-result)

/// Face view from contiguous block of memory
struct FaceView
{
  OPENSN_INLINE_HOST_DEV FaceView() {}
  /**
   * Set the face header and nodal data for this view.
   * \param header Header that describes the face data.
   * \param face_data Address of the face data.
   */
  OPENSN_INLINE_HOST_DEV void Update(const FaceHeader& header, const char* face_data)
  {
    num_face_nodes = static_cast<std::uint32_t>(header.num_nodes);
    outflow = header.outflow;
    normal = header.normal;
    // M_surf matrix
    M_surf_data = reinterpret_cast<const double*>(face_data);
    face_data = reinterpret_cast<const char*>(M_surf_data + num_face_nodes * num_face_nodes);
    // IntS_shapeI_data
    IntS_shapeI_data = reinterpret_cast<const double*>(face_data);
    face_data = reinterpret_cast<const char*>(IntS_shapeI_data + num_face_nodes);
    // cell mapping data
    cell_mapping_data = reinterpret_cast<const std::uint32_t*>(face_data);
  }

  std::uint32_t num_face_nodes;
  double* outflow;
  std::array<double, 3> normal;
  const double* M_surf_data;
  const double* IntS_shapeI_data;
  const std::uint32_t* cell_mapping_data;
};

/// Cell view from contiguous block of memory
struct CellView
{
  OPENSN_INLINE_HOST_DEV CellView() {}
  OPENSN_INLINE_HOST_DEV void Update(const char* cell_data)
  {
    // number of faces and nodes (num_node = num_dof!)
    const std::uint32_t* num_node_and_face_data = reinterpret_cast<const std::uint32_t*>(cell_data);
    num_nodes = *(num_node_and_face_data++);
    num_faces = *(num_node_and_face_data++);
    cell_data = reinterpret_cast<const char*>(num_node_and_face_data);
    // total cross section pointer
    const double* const* total_xs_data = reinterpret_cast<const double* const*>(cell_data);
    total_xs = *(total_xs_data++);
    cell_data = reinterpret_cast<const char*>(total_xs_data);
    // first node times number of moments, in the flux-moment layout
    const std::uint64_t* phi_offset_data = reinterpret_cast<const std::uint64_t*>(cell_data);
    phi_node_moment_offset = *(phi_offset_data++);
    cell_data = reinterpret_cast<const char*>(phi_offset_data);
    // save psi index
    const std::uint64_t* save_psi_index_data = reinterpret_cast<const std::uint64_t*>(cell_data);
    save_psi_index = *(save_psi_index_data++);
    cell_data = reinterpret_cast<const char*>(save_psi_index_data);
    // GM matrix
    GM_data = reinterpret_cast<const double*>(cell_data);
    cell_data = reinterpret_cast<const char*>(GM_data + num_nodes * num_nodes * 4);
    // face data
    face_headers = reinterpret_cast<const FaceHeader*>(cell_data);
    face_data = reinterpret_cast<const char*>(face_headers + num_faces);
  }

  OPENSN_INLINE_HOST_DEV void GetFaceView(FaceView& face, const std::uint32_t& face_index)
  {
    const FaceHeader& header = face_headers[face_index];
    face.Update(header, face_data + header.data_offset);
  }

  std::uint32_t num_nodes;
  std::uint32_t num_faces;
  const double* total_xs;
  /**
   * Local node index of the cell's node 0 times the number of moments. Times the groupset's
   * moment stride, it is the flux-moment offset of the cell's first node.
   */
  std::uint64_t phi_node_moment_offset;
  std::uint64_t save_psi_index;
  const double* GM_data;
  /// Headers of the faces of the cell.
  const FaceHeader* face_headers;
  const char* face_data;
};

/// Mesh view from contiguous block of memory
struct MeshView
{
  OPENSN_INLINE_HOST_DEV MeshView(const char* mesh_data)
  {
    const std::uint64_t* num_cells_data = reinterpret_cast<const std::uint64_t*>(mesh_data);
    num_cells = *(num_cells_data++);
    offset_cell_data = num_cells_data;
    cell_data = reinterpret_cast<const char*>(offset_cell_data + num_cells);
  }

  OPENSN_INLINE_HOST_DEV void GetCellView(CellView& cell, const std::uint32_t& cell_index)
  {
    cell.Update(cell_data + offset_cell_data[cell_index]);
  }

  const char* cell_data;
  std::uint64_t num_cells;
  const std::uint64_t* offset_cell_data;
};

// NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast,
//           cppcoreguidelines-pro-type-member-init,
//           modernize-use-auto,
//           bugprone-implicit-widening-of-multiplication-result)

} // namespace opensn
