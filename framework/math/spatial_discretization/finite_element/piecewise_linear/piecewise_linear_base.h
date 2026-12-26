// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/math/spatial_discretization/finite_element/finite_element_base.h"
#include "framework/math/quadratures/spatial/line_quadrature.h"
#include "framework/math/quadratures/spatial/triangle_quadrature.h"
#include "framework/math/quadratures/spatial/tetrahedra_quadrature.h"
#include <cstdint>
#include <optional>
#include <string>

namespace opensn
{

/**
 * Base class for PieceWiseLinear based discretization.
 *
 * \ingroup doc_SpatialDiscretization
 */
class PieceWiseLinearBase : public FiniteElementBase
{
protected:
  /// Constructor
  explicit PieceWiseLinearBase(const std::shared_ptr<Mesh>& grid,
                               QuadratureOrder q_order,
                               SpatialDiscretizationType sdm_type);

  LineQuadrature line_quad_order_arbitrary_;
  TriangleQuadrature tri_quad_order_arbitrary_;
  TetrahedraQuadrature tet_quad_order_arbitrary_;

  /**
   * Creates the mappings of the local and ghost cells. Returns the message of the error if a cell
   * has no valid mapping. Only the ranks that own or ghost the cell find the error, so pass it to
   * GatherNodeCounts, which raises it on every rank. Makes no MPI calls.
   */
  std::optional<std::string> CreateCellMappings();

  /**
   * Gathers the number of nodes on each rank into locJ_block_size_. If `mapping_error` has a value
   * on any rank, every rank throws std::invalid_argument with the error of the lowest such rank.
   * The gathered counts carry the failure, so the check adds no communication when no rank fails.
   * Collective.
   */
  void GatherNodeCounts(uint64_t local_node_count, const std::optional<std::string>& mapping_error);
};

} // namespace opensn
