// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <vector>

namespace opensn
{
void
SweepChunk::DeviceTransientAngularFlux::Initialize(const DiscreteOrdinatesProblem& problem,
                                                   std::size_t groupset_id)
{
  if (problem.GetOptions().deterministic_sweeps)
    deterministic_psi_ = problem.CreateAngularFluxStorage(groupset_id);
}

void
SweepChunk::DeviceTransientAngularFlux::RebuildDestinations(SweepChunk& chunk,
                                                            const AngleAggregation& angle_agg,
                                                            double theta) const
{
  OpenSnLogicalErrorIf(
    not deterministic_psi_,
    "Rebuilding time-dependent sweep destinations requires deterministic sweeps.");
  chunk.ComputeTimeDependentDestinationsFromAngularFlux(
    angle_agg, *deterministic_psi_, chunk.destination_psi_, theta);
  if (chunk.advance_angular_flux_)
    chunk.destination_psi_.AdoptFrom(*deterministic_psi_, chunk.groupset_.id);
}

void
SweepChunk::Sweep(AngleSet& angle_set)
{
  OpenSnLogicalError("This sweep chunk does not implement a sweep.");
}

void
SweepChunk::SetAngleSet(AngleSet& angle_set)
{
  OpenSnLogicalError("This sweep chunk does not take an angle set.");
}

void
SweepChunk::SetCell(Cell const* cell_ptr)
{
  cell_ = cell_ptr;
}

void
SweepChunk::ZeroDestinationPhi()
{
  FetchFluxBlocks();
  const auto gsi = groupset_.first_group;
  const auto gss = groupset_.GetNumGroups();

  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto& transport_view = cell_transport_views_[cell->local_id];
    const auto num_nodes = static_cast<size_t>(transport_view.GetNumNodes());
    for (size_t i = 0; i < num_nodes; ++i)
    {
      for (unsigned int m = 0; m < num_moments_; ++m)
      {
        const auto mapping = transport_view.MapBlockDOF(i, m, gsi);
        for (unsigned int g = 0; g < gss; ++g)
        {
          destination_phi_[mapping + g] = 0.0;
        } // for g
      } // for moment
    } // for dof

  } // for cell
}

void
SweepChunk::SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
{
  ComputeDestinationsFromAngularFlux(angle_agg);
}

namespace
{

/**
 * Overwrite a groupset's scalar flux moments and outflows with fixed-order sums over the angular
 * flux. load_psi(cell_local_id, direction, num_nodes) returns the G * N_c values of the groupset's
 * angular flux at one cell and direction, group-major: group g at node i is entry g * N_c + i, the
 * layout of CpuPsiLocalStorage::GetCellAngleData. The values stay valid until the next call.
 */
template <typename LoadPsi>
void
ComputeDestinations(const AngleAggregation& angle_agg,
                    const Mesh& grid,
                    const SpatialDiscretization& discretization,
                    const std::vector<UnitCellMatrices>& unit_cell_matrices,
                    const std::vector<CellLBSView>& cell_transport_views,
                    std::vector<CellOutflowView>& cell_outflow_views,
                    const LBSGroupset& groupset,
                    unsigned int num_moments,
                    std::span<double> destination_phi,
                    const LoadPsi& load_psi)
{
  const auto& quadrature = *groupset.quadrature;
  const auto& d2m_op = quadrature.GetDiscreteToMomentOperator();
  const auto gs_gi = groupset.first_group;
  const auto gs_size = groupset.GetNumGroups();

  for (const auto& cell : grid.GetLocalCells())
  {
    const auto cell_local_id = cell->local_id;
    const auto& transport_view = cell_transport_views[cell_local_id];
    const auto& cell_mapping = discretization.GetCellMapping(*cell);
    const auto& int_s_shape_i = unit_cell_matrices[cell_local_id].intS_shapeI;
    auto& outflow_view = cell_outflow_views[cell_local_id];
    const auto num_nodes = static_cast<size_t>(transport_view.GetNumNodes());
    const auto num_faces = cell->faces.size();

    for (size_t i = 0; i < num_nodes; ++i)
      for (unsigned int m = 0; m < num_moments; ++m)
        std::fill_n(&destination_phi[transport_view.MapBlockDOF(i, m, gs_gi)], gs_size, 0.0);
    for (size_t f = 0; f < num_faces; ++f)
      for (unsigned int gsg = 0; gsg < gs_size; ++gsg)
        outflow_view.Zero(f, gs_gi + gsg);

    // Same terms as the sweep chunks, summed in a fixed order.
    for (const auto& angle_set : angle_agg)
    {
      const auto& face_orientations = angle_set->GetSPDS().GetCellFaceOrientations()[cell_local_id];
      for (const auto direction_num : angle_set->GetAngleIndices())
      {
        const double* psi = load_psi(cell_local_id, direction_num, num_nodes);
        const double* d2m_row = d2m_op.data() + direction_num * static_cast<size_t>(num_moments);
        for (size_t i = 0; i < num_nodes; ++i)
        {
          for (unsigned int m = 0; m < num_moments; ++m)
          {
            const auto wn_d2m = d2m_row[m];
            double* phi = &destination_phi[transport_view.MapBlockDOF(i, m, gs_gi)];
            for (unsigned int gsg = 0; gsg < gs_size; ++gsg)
              phi[gsg] += wn_d2m * psi[gsg * num_nodes + i];
          }
        }

        const auto& omega = quadrature.GetOmega(direction_num);
        const auto wt = quadrature.GetWeight(direction_num);
        for (size_t f = 0; f < num_faces; ++f)
        {
          if (face_orientations[f] != FaceOrientation::OUTGOING)
            continue;
          const double mu = omega.Dot(cell->faces[f].normal);
          const auto& int_f_shape_i = int_s_shape_i[f];
          for (size_t fi = 0; fi < cell_mapping.GetNumFaceNodes(f); ++fi)
          {
            const int i = cell_mapping.MapFaceNode(f, fi);
            for (unsigned int gsg = 0; gsg < gs_size; ++gsg)
              outflow_view.Add(
                f, gs_gi + gsg, wt * mu * psi[gsg * num_nodes + i] * int_f_shape_i(i));
          }
        }
      }
    }
  } // for cell
}

} // namespace

void
SweepChunk::ComputeDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
{
  if (grid_->GetLocalCells().empty())
    return;
  OpenSnLogicalErrorIf(not SaveAngularFluxEnabled(),
                       "Rebuilding sweep destinations requires stored angular fluxes.");
  FetchFluxBlocks();
  const auto gs = groupset_.id;
  const PsiLocalStorage& psi = destination_psi_;
  const auto compute = [&](const auto& load_psi)
  {
    ComputeDestinations(angle_agg,
                        *grid_,
                        discretization_,
                        unit_cell_matrices_,
                        cell_transport_views_,
                        cell_outflow_views_,
                        groupset_,
                        num_moments_,
                        destination_phi_,
                        load_psi);
  };

  // The host storage holds each cell and direction in the order the rebuild reads it.
  if (const auto* cpu_psi = dynamic_cast<const CpuPsiLocalStorage*>(&psi))
  {
    compute([cpu_psi, gs](std::uint32_t c, std::uint32_t d, size_t)
            { return cpu_psi->GetCellAngleData(c, d, gs); });
    return;
  }

  // Other storage (the host copy of device storage) is read value by value, once per value.
  const auto gs_size = groupset_.GetNumGroups();
  std::vector<double> block(static_cast<size_t>(gs_size) * max_num_cell_dofs_);
  compute(
    [&psi, &block, gs, gs_size](std::uint32_t c, std::uint32_t d, size_t num_nodes)
    {
      for (unsigned int g = 0; g < gs_size; ++g)
        for (size_t i = 0; i < num_nodes; ++i)
          block[g * num_nodes + i] = psi.Get(c, d, gs, g, static_cast<std::uint32_t>(i));
      return static_cast<const double*>(block.data());
    });
}

void
SweepChunk::ComputeTimeDependentDestinationsFromAngularFlux(const AngleAggregation& angle_agg,
                                                            const PsiLocalStorage& psi_new,
                                                            const PsiLocalStorage& psi_old,
                                                            const double theta)
{
  const auto gs = groupset_.id;
  OpenSnLogicalErrorIf(not psi_new.IsAllocated(gs) or not psi_old.IsAllocated(gs),
                       "Time-dependent sweep destinations require the previous angular flux.");
  FetchFluxBlocks();
  const auto compute = [&](const auto& load_psi)
  {
    ComputeDestinations(angle_agg,
                        *grid_,
                        discretization_,
                        unit_cell_matrices_,
                        cell_transport_views_,
                        cell_outflow_views_,
                        groupset_,
                        num_moments_,
                        destination_phi_,
                        load_psi);
  };

  // psi^{n+theta} = theta psi^{n+1} + (1 - theta) psi^n, evaluated value by value.
  const auto gs_size = groupset_.GetNumGroups();
  std::vector<double> block(static_cast<size_t>(gs_size) * max_num_cell_dofs_);
  const auto* cpu_new = dynamic_cast<const CpuPsiLocalStorage*>(&psi_new);
  const auto* cpu_old = dynamic_cast<const CpuPsiLocalStorage*>(&psi_old);
  if (cpu_new != nullptr and cpu_old != nullptr)
  {
    compute(
      [cpu_new, cpu_old, &block, gs, gs_size, theta](
        std::uint32_t c, std::uint32_t d, size_t num_nodes)
      {
        const double* new_values = cpu_new->GetCellAngleData(c, d, gs);
        const double* old_values = cpu_old->GetCellAngleData(c, d, gs);
        for (size_t k = 0; k < gs_size * num_nodes; ++k)
          block[k] = theta * new_values[k] + (1.0 - theta) * old_values[k];
        return static_cast<const double*>(block.data());
      });
    return;
  }

  // Other storage (the host copy of device storage) is read value by value, once per value.
  compute(
    [&psi_new, &psi_old, &block, gs, gs_size, theta](
      std::uint32_t c, std::uint32_t d, size_t num_nodes)
    {
      for (unsigned int g = 0; g < gs_size; ++g)
        for (size_t i = 0; i < num_nodes; ++i)
        {
          const auto node = static_cast<std::uint32_t>(i);
          block[g * num_nodes + i] =
            theta * psi_new.Get(c, d, gs, g, node) + (1.0 - theta) * psi_old.Get(c, d, gs, g, node);
        }
      return static_cast<const double*>(block.data());
    });
}

void
SweepChunk::EnableCompactGroupsetMoments(const FluxMomentLayout& layout)
{
  const auto first_group = groupset_.first_group;
  OpenSnLogicalErrorIf(
    layout.GetGroupBlock(first_group) != flux_block_ or layout.GetNumMoments() != num_moments_ or
      destination_phi_owner_.GetBlockSize(flux_block_) != layout.GetBlockSize(flux_block_) or
      source_moments_owner_.GetBlockSize(flux_block_) != layout.GetBlockSize(flux_block_),
    "SweepChunk: the flux moments do not follow the flux-moment layout.");
  num_node_moments_ = static_cast<std::size_t>(layout.GetNumLocalNodes()) * num_moments_;
  groupset_base_ = layout.GetNumLocalNodes() > 0 ? layout.MapBlockDOF(0, 0, first_group) : 0;
  moment_stride_ = layout.GetMomentStride(first_group);
  // In the groupset's block, moment k = node * num_moments + moment of the groupset starts at
  // groupset_base_ + k * moment_stride_, and the layout keeps a groupset's groups consecutive
  // there. When the stride is the group count, the groupset's moments of a node are already
  // together.
  compact_groupset_moments_ = moment_stride_ > groupset_.GetNumGroups();
}

SweepChunk::~SweepChunk()
{
  ReleaseMassWeightedSource();
}

void
SweepChunk::EnableMassWeightedSource(std::shared_ptr<MassWeightedSourceStorage> storage,
                                     const std::size_t num_threads)
{
  OpenSnLogicalErrorIf(not storage, "SweepChunk: the mass-weighted source needs storage.");
  const auto num_directions = groupset_.quadrature->GetNumAngles();
  const bool saves_work =
    MassWeightedSourceSavesWork(num_directions, num_moments_, min_num_cell_dofs_);
  if (not saves_work)
    return;
  std::size_t num_nodes = 0;
  for (const auto& transport_view : cell_transport_views_)
    num_nodes += static_cast<std::size_t>(transport_view.GetNumNodes());
  mass_source_storage_ = std::move(storage);
  mass_source_size_ = num_nodes * num_moments_ * groupset_.GetNumGroups();
  mass_source_num_threads_ = num_threads;
}

SweepChunk::GroupsetMoments
SweepChunk::GetMassWeightedSource() const
{
  const std::size_t gs_size = groupset_.GetNumGroups();
  return {mass_source_, nullptr, num_moments_ * gs_size, gs_size, 0};
}

std::size_t
SweepChunk::MassWeightedSourceNode(const CellLBSView& cell_transport_view) const
{
  OpenSnLogicalErrorIf(not mass_source_storage_,
                       "SweepChunk: the chunk does not use the mass-weighted source.");
  return static_cast<std::size_t>(cell_transport_view.GetFirstNode());
}

void
SweepChunk::ReserveSweepBuffers()
{
  if (mass_source_storage_)
  {
    mass_source_storage_->Acquire(this, mass_source_size_);
    mass_source_storage_->Release(this);
  }
  if (compact_groupset_moments_)
  {
    const auto size = num_node_moments_ * groupset_.GetNumGroups();
    if (not mass_source_storage_)
      compact_source_.reserve(size);
    compact_phi_.reserve(size);
  }
}

void
SweepChunk::FreeSweepBuffers()
{
  if (mass_source_storage_)
    mass_source_storage_->FreeUnused();
  SimdVector<double>().swap(compact_source_);
  SimdVector<double>().swap(compact_phi_);
}

void
SweepChunk::BeginSweep()
{
  const std::size_t gs_size = groupset_.GetNumGroups();
  const std::size_t first_group = groupset_.first_group;
  if (mass_source_storage_)
  {
    const auto values = mass_source_storage_->Acquire(this, mass_source_size_);
    ComputeMassWeightedSource(unit_cell_matrices_,
                              cell_transport_views_,
                              source_moments_,
                              num_moments_,
                              static_cast<unsigned int>(first_group),
                              gs_size,
                              values,
                              mass_source_num_threads_,
                              &mass_source_storage_->GetWorkers());
    mass_source_ = values.data();
  }

  if (not compact_groupset_moments_)
    return;
  if (not mass_source_storage_)
  {
    compact_source_.resize(num_node_moments_ * gs_size);
    for (std::size_t k = 0; k < num_node_moments_; ++k)
      std::copy_n(&source_moments_[groupset_base_ + k * moment_stride_],
                  gs_size,
                  &compact_source_[k * gs_size]);
  }
  // The destination is zeroed before the sweep, so the copy starts from zero as well.
  compact_phi_.assign(num_node_moments_ * gs_size, 0.0);
}

void
SweepChunk::ReleaseMassWeightedSource() noexcept
{
  if (mass_source_storage_)
    mass_source_storage_->Release(this);
  mass_source_ = nullptr;
}

void
SweepChunk::EndSweep()
{
  ReleaseMassWeightedSource();

  if (not compact_groupset_moments_)
    return;
  const std::size_t gs_size = groupset_.GetNumGroups();
  for (std::size_t k = 0; k < num_node_moments_; ++k)
    std::copy_n(
      &compact_phi_[k * gs_size], gs_size, &destination_phi_[groupset_base_ + k * moment_stride_]);
  compact_source_.clear();
  compact_phi_.clear();
}

SweepChunk::GroupsetMoments
SweepChunk::GetGroupsetMoments()
{
  OpenSnLogicalErrorIf(moment_stride_ == 0,
                       "SweepChunk: EnableCompactGroupsetMoments must be called before "
                       "GetGroupsetMoments.");
  if (compact_groupset_moments_)
  {
    OpenSnLogicalErrorIf(compact_phi_.empty(),
                         "SweepChunk: compact groupset moments used outside a sweep.");
    const std::size_t gs_size = groupset_.GetNumGroups();
    return {compact_source_.data(), compact_phi_.data(), num_moments_ * gs_size, gs_size, 0};
  }
  // Without compaction the moments are read where the flux-moment layout puts them.
  return {source_moments_.data(),
          destination_phi_.data(),
          num_moments_ * moment_stride_,
          moment_stride_,
          groupset_base_};
}

} // namespace opensn
