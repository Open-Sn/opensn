// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_curvilinear_problem/sweep_chunks/cbc_sweep_chunk_curvilinear.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_curvilinear_problem/sweep_chunks/curvilinear_sweep_chunk_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_curvilinear_problem/discrete_ordinates_curvilinear_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_kernels.h"
#include "framework/math/quadratures/angular/curvilinear_product_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <stdexcept>

namespace opensn
{
namespace
{

const CurvilinearProductQuadrature&
RequireCurvilinearQuadrature(const LBSGroupset& groupset)
{
  const auto* quadrature =
    dynamic_cast<const CurvilinearProductQuadrature*>(groupset.quadrature.get());
  if (quadrature == nullptr)
    throw std::invalid_argument("CBCCurvilinearAngularTerms: the groupset quadrature must be a "
                                "CurvilinearProductQuadrature.");
  return *quadrature;
}

std::size_t
RadialCoordinate(const Mesh& grid)
{
  switch (grid.GetCoordinateSystem())
  {
    case CoordinateSystemType::CYLINDRICAL:
      return 0;
    case CoordinateSystemType::SPHERICAL:
      return 2;
    default:
      throw std::invalid_argument("CBCCurvilinearAngularTerms: the mesh coordinate system must be "
                                  "cylindrical or spherical.");
  }
}

} // namespace

CBCCurvilinearAngularTerms::CBCCurvilinearAngularTerms(DiscreteOrdinatesProblem& problem,
                                                       const LBSGroupset& groupset)
  : quadrature_(RequireCurvilinearQuadrature(groupset)),
    radial_coordinate_(RadialCoordinate(*problem.GetGrid())),
    direction_sequence_(groupset.quadrature->GetNumAngles(), 0),
    num_groups_(groupset.GetNumGroups())
{
  // Number the direction sequences in the order of the direction map.
  const auto& direction_map = quadrature_.GetDirectionMap();
  std::vector<bool> in_sequence(direction_sequence_.size(), false);
  for (const auto& entry : direction_map)
  {
    for (const auto direction : entry.second)
    {
      direction_sequence_.at(direction) = static_cast<unsigned int>(num_sequences_);
      in_sequence.at(direction) = true;
    }
    ++num_sequences_;
  }
  if (std::find(in_sequence.begin(), in_sequence.end(), false) != in_sequence.end())
    throw std::invalid_argument(
      "CBCCurvilinearAngularTerms: each direction must be in a direction sequence.");

  const auto& grid = *problem.GetGrid();
  const auto& cell_data = problem.GetAAHCellSweepData();
  const auto& secondary_matrices = dynamic_cast<const DiscreteOrdinatesCurvilinearProblem&>(problem)
                                     .GetSecondaryUnitCellMatrices();
  const auto zero_radius_faces = FindZeroRadiusBoundaryFaces(grid, radial_coordinate_);

  const auto num_cells = grid.GetLocalCellCount();
  aux_offsets_.resize(num_cells);
  std::size_t num_aux_values = 0;
  std::size_t num_faces = 0;
  std::size_t num_nodes = 0;
  for (std::size_t c = 0; c < num_cells; ++c)
  {
    const auto& cell = cell_data.GetCell(c);
    aux_offsets_[c] = num_aux_values;
    num_aux_values += static_cast<std::size_t>(cell.num_nodes) * cell.num_nodes;
    num_faces = std::max(num_faces, cell.face_offset + cell.num_faces);
    num_nodes = std::max(num_nodes, cell.first_node + cell.num_nodes);
  }

  aux_matrices_.resize(num_aux_values);
  zero_radius_boundary_faces_.assign(num_faces, 0);
  for (std::size_t c = 0; c < num_cells; ++c)
  {
    const auto& cell = cell_data.GetCell(c);
    const auto& aux = secondary_matrices[c].intV_shapeI_shapeJ;
    double* dst = &aux_matrices_[aux_offsets_[c]];
    for (std::size_t i = 0; i < cell.num_nodes; ++i)
      for (std::size_t j = 0; j < cell.num_nodes; ++j)
        dst[i * cell.num_nodes + j] = aux(i, j);
    for (std::size_t f = 0; f < cell.num_faces; ++f)
      zero_radius_boundary_faces_[cell.face_offset + f] = zero_radius_faces[c][f] ? 1 : 0;
  }

  edge_flux_.assign(num_nodes * num_sequences_ * num_groups_, 0.0);
}

void
CBCCurvilinearAngularTerms::BeginCell(std::uint32_t cell_local_id,
                                      const AAHCellSweepData::Cell& cell)
{
  cell_aux_ = &aux_matrices_[aux_offsets_[cell_local_id]];
  cell_face_offset_ = cell.face_offset;
  cell_first_node_ = cell.first_node;
}

bool
CBCCurvilinearAngularTerms::BeginDirection(unsigned int direction,
                                           const Vector3& omega,
                                           double weight)
{
  const auto sequence = direction_sequence_[direction];
  direction_edge_flux_ = &edge_flux_[(cell_first_node_ * num_sequences_ + sequence) * num_groups_];
  streaming_factor_ = quadrature_.GetStreamingOperatorFactor()[direction];
  edge_factor_new_ = 1.0 / quadrature_.GetDiamondDifferenceFactor()[direction];
  edge_factor_old_ = edge_factor_new_ - 1.0;

  // The final direction has zero weight and streams away from the axis or center. With
  // sigma_t = 0 its cell matrix is singular if the only inflow face of the cell is at r = 0.
  const double radial_cosine = radial_coordinate_ == 0 ? omega.x : omega.z;
  return weight != 0.0 or radial_cosine <= 0.0;
}

void
CBCCurvilinearAngularTerms::AddAngularTerms(double* A,
                                            double* b,
                                            std::size_t num_nodes,
                                            std::size_t num_groups) const
{
  const std::size_t node_stride = num_sequences_ * num_groups;
  for (std::size_t i = 0; i < num_nodes; ++i)
    for (std::size_t j = 0; j < num_nodes; ++j)
    {
      const double term = streaming_factor_ * cell_aux_[i * num_nodes + j];
      A[i * num_nodes + j] += term;
      const double* edge = direction_edge_flux_ + j * node_stride;
      double* bi = b + i * num_groups;
      for (std::size_t g = 0; g < num_groups; ++g)
        bi[g] += term * edge[g];
    }
}

void
CBCCurvilinearAngularTerms::AddAngularTerms(DenseMatrix<double>& A,
                                            std::vector<Vector<double>>& b,
                                            std::size_t num_nodes,
                                            std::size_t num_groups) const
{
  const std::size_t node_stride = num_sequences_ * num_groups;
  for (std::size_t i = 0; i < num_nodes; ++i)
    for (std::size_t j = 0; j < num_nodes; ++j)
    {
      const double term = streaming_factor_ * cell_aux_[i * num_nodes + j];
      A(i, j) += term;
      const double* edge = direction_edge_flux_ + j * node_stride;
      for (std::size_t g = 0; g < num_groups; ++g)
        b[g](i) += term * edge[g];
    }
}

bool
CBCCurvilinearAngularTerms::HasBoundaryInflow(std::uint32_t /*cell_local_id*/, std::size_t f) const
{
  return zero_radius_boundary_faces_[cell_face_offset_ + f] == 0;
}

void
CBCCurvilinearAngularTerms::SetUnsolvedFlux(double* b,
                                            std::size_t num_nodes,
                                            std::size_t num_groups) const
{
  const std::size_t node_stride = num_sequences_ * num_groups;
  for (std::size_t i = 0; i < num_nodes; ++i)
    std::copy_n(direction_edge_flux_ + i * node_stride, num_groups, b + i * num_groups);
}

void
CBCCurvilinearAngularTerms::SetUnsolvedFlux(std::vector<Vector<double>>& b,
                                            std::size_t num_nodes,
                                            std::size_t num_groups) const
{
  const std::size_t node_stride = num_sequences_ * num_groups;
  for (std::size_t i = 0; i < num_nodes; ++i)
    for (std::size_t g = 0; g < num_groups; ++g)
      b[g](i) = direction_edge_flux_[i * node_stride + g];
}

void
CBCCurvilinearAngularTerms::EndDirection(const double* b,
                                         std::size_t num_nodes,
                                         std::size_t num_groups)
{
  const std::size_t node_stride = num_sequences_ * num_groups;
  for (std::size_t i = 0; i < num_nodes; ++i)
  {
    double* edge = direction_edge_flux_ + i * node_stride;
    const double* bi = b + i * num_groups;
    for (std::size_t g = 0; g < num_groups; ++g)
      edge[g] = edge_factor_new_ * bi[g] - edge_factor_old_ * edge[g];
  }
}

void
CBCCurvilinearAngularTerms::EndDirection(const std::vector<Vector<double>>& b,
                                         std::size_t num_nodes,
                                         std::size_t num_groups)
{
  const std::size_t node_stride = num_sequences_ * num_groups;
  for (std::size_t i = 0; i < num_nodes; ++i)
  {
    double* edge = direction_edge_flux_ + i * node_stride;
    for (std::size_t g = 0; g < num_groups; ++g)
      edge[g] = edge_factor_new_ * b[g](i) - edge_factor_old_ * edge[g];
  }
}

CBCSweepChunkCurvilinear::CBCSweepChunkCurvilinear(DiscreteOrdinatesProblem& problem,
                                                   LBSGroupset& groupset)
  : CBCSweepChunk(problem, groupset),
    angular_terms_(problem, groupset),
    curvilinear_sweep_impl_(&CBCSweepChunkCurvilinear::SweepDispatch)
{
  if (min_num_cell_dofs_ == max_num_cell_dofs_)
  {
    switch (min_num_cell_dofs_)
    {
      case 2:
        curvilinear_sweep_impl_ = &CBCSweepChunkCurvilinear::SweepFixedN<2>;
        break;
      case 3:
        curvilinear_sweep_impl_ = &CBCSweepChunkCurvilinear::SweepFixedN<3>;
        break;
      case 4:
        curvilinear_sweep_impl_ = &CBCSweepChunkCurvilinear::SweepFixedN<4>;
        break;
      case 5:
        curvilinear_sweep_impl_ = &CBCSweepChunkCurvilinear::SweepFixedN<5>;
        break;
      case 6:
        curvilinear_sweep_impl_ = &CBCSweepChunkCurvilinear::SweepFixedN<6>;
        break;
      case 7:
        curvilinear_sweep_impl_ = &CBCSweepChunkCurvilinear::SweepFixedN<7>;
        break;
      case 8:
        curvilinear_sweep_impl_ = &CBCSweepChunkCurvilinear::SweepFixedN<8>;
        break;
      default:
        curvilinear_sweep_impl_ = &CBCSweepChunkCurvilinear::SweepGeneric;
        break;
    }
  }
}

void
CBCSweepChunkCurvilinear::Sweep(AngleSet& angle_set)
{
  (this->*curvilinear_sweep_impl_)(angle_set);
}

void
CBCSweepChunkCurvilinear::SweepDispatch(AngleSet& angle_set)
{
  // A mesh with mixed cell types selects the kernel for each cell.
  switch (cell_data_.GetCell(cell_->local_id).num_nodes)
  {
    case 2:
      SweepFixedN<2>(angle_set);
      break;
    case 3:
      SweepFixedN<3>(angle_set);
      break;
    case 4:
      SweepFixedN<4>(angle_set);
      break;
    case 5:
      SweepFixedN<5>(angle_set);
      break;
    case 6:
      SweepFixedN<6>(angle_set);
      break;
    case 7:
      SweepFixedN<7>(angle_set);
      break;
    case 8:
      SweepFixedN<8>(angle_set);
      break;
    default:
      SweepGeneric(angle_set);
      break;
  }
}

void
CBCSweepChunkCurvilinear::SweepGeneric(AngleSet& angle_set)
{
  CBC_Sweep_Generic<false>(*this, angle_set);
}

template <unsigned int NumNodes>
void
CBCSweepChunkCurvilinear::SweepFixedN(AngleSet& angle_set)
{
  CBC_Sweep_FixedN<NumNodes, false>(*this, angle_set);
}

} // namespace opensn
