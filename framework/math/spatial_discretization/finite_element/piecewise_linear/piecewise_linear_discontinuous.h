// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_base.h"
#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/piecewise_linear_base_mapping.h"

namespace opensn
{

/**
 * Generalization of the Galerkin Finite Element Method with piecewise linear basis functions for
 * use by a Discontinuous Finite Element Method (DFEM).
 *
 * \ingroup doc_SpatialDiscretization
 */
class PieceWiseLinearDiscontinuous : public PieceWiseLinearBase
{
public:
  void BuildSparsityPattern(std::vector<int64_t>& nodal_nnz_in_diag,
                            std::vector<int64_t>& nodal_nnz_off_diag,
                            const UnknownManager& unknown_manager) const override;

  uint64_t MapDOF(std::uint64_t cell_global_id,
                  unsigned int node,
                  const UnknownManager& unknown_manager,
                  unsigned int unknown_id,
                  unsigned int component) const override;

  uint64_t MapDOFLocal(std::uint32_t cell_local_id,
                       unsigned int node,
                       const UnknownManager& unknown_manager,
                       unsigned int unknown_id,
                       unsigned int component) const override;

  uint64_t MapDOF(std::uint64_t cell_global_id, unsigned int node) const override
  {
    return MapDOF(cell_global_id, node, UNITARY_UNKNOWN_MANAGER, 0, 0);
  }

  uint64_t MapDOFLocal(std::uint32_t cell_local_id, unsigned int node) const override
  {
    return MapDOFLocal(cell_local_id, node, UNITARY_UNKNOWN_MANAGER, 0, 0);
  }

  std::uint64_t GetNumGhostDOFs(const UnknownManager& unknown_manager) const override;

  std::vector<uint64_t> GetGhostDOFIndices(const UnknownManager& unknown_manager) const override;

protected:
  /// Reorders the nodes for parallel computation in a Continuous Finite Element calculation.
  void OrderNodes();

  uint64_t ghost_base_block_size_ = 0;
  std::vector<std::uint32_t> cell_local_block_address_;
  std::vector<uint64_t> ghost_cell_block_address_;
  std::vector<std::pair<uint64_t, int64_t>> neighbor_cell_block_address_;

private:
  explicit PieceWiseLinearDiscontinuous(const std::shared_ptr<Mesh>& grid, QuadratureOrder q_order);

public:
  /// Construct a shared object using the protected constructor.
  static std::shared_ptr<PieceWiseLinearDiscontinuous>
  New(const std::shared_ptr<Mesh>& grid, QuadratureOrder q_order = QuadratureOrder::SECOND);
};

} // namespace opensn
