// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/source_function.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "framework/logging/log.h"

namespace opensn
{

SourceFunction::SourceFunction(const DiscreteOrdinatesProblem& do_problem)
  : do_problem_(do_problem), lbs_problem_(do_problem)
{
}

void
SourceFunction::operator()(const LBSGroupset& groupset,
                           const GroupsetBlockedSpan<double>& q,
                           const GroupsetBlockedSpan<const double>& phi,
                           const SourceFlags source_flags)
{
  if (source_flags.Empty())
    return;

  // The GPU builds the scattering and fission terms on top of the destination block. Fixed sources
  // are added to the host block first, and the GPU starts from it.
  if (source_flags & BUILD_SOURCE_MOMENTS_ON_DEVICE)
  {
    auto device_terms = source_flags;
    for (const auto type : {BUILD_SOURCE_MOMENTS_ON_DEVICE,
                            ZERO_SOURCE_DESTINATION,
                            ZERO_INCOMING_DELAYED_PSI,
                            APPLY_FIXED_SOURCES})
      device_terms.Unset(type);
    if (lbs_problem_.SupportsDeviceSourceMoments(device_terms))
    {
      const bool fixed = source_flags & APPLY_FIXED_SOURCES;
      if (fixed)
      {
        if (lbs_problem_.GetOptions().use_src_moments)
          (*this)(groupset, q, phi, APPLY_FIXED_SOURCES);
        else
          AddAdditionalSources(groupset, q, phi, APPLY_FIXED_SOURCES);
      }
      // The annihilation photons of a CSDA problem are an across-groupset source that only the
      // host builds.
      bool annihilation = false;
      if (source_flags & APPLY_AGS_SCATTER_SOURCES)
        for (const auto& coupling : do_problem_.GetCSDAAnnihilations())
          annihilation |= coupling.photon_group >= groupset.first_group and
                          coupling.photon_group <= groupset.last_group;
      if (annihilation)
        AddCSDAAnnihilationSources(groupset, q, phi, APPLY_AGS_SCATTER_SOURCES);
      const bool zero = (source_flags & ZERO_SOURCE_DESTINATION) and not fixed and not annihilation;
      const auto q_block =
        q.Block(lbs_problem_.GetFluxMomentLayout().GetGroupBlock(groupset.first_group));
      const bool built = lbs_problem_.BuildSourceMomentsOnDevice(
        groupset,
        phi,
        device_terms,
        nullptr,
        zero ? std::span<const double>{} : std::span<const double>(q_block));
      OpenSnLogicalErrorIf(not built, "SourceFunction: the GPU did not build the sources.");
      return;
    }
  }

  // Sources written on the host into the problem's source block supersede a block built on the
  // GPU before, so the next sweep uploads the host block.
  const auto block = lbs_problem_.GetFluxMomentLayout().GetGroupBlock(groupset.first_group);
  if (q.Block(block).data() == lbs_problem_.GetQMomentsLocal().Block(block).data())
    static_cast<void>(lbs_problem_.TakeSourceBlockOnDevice(block));

  apply_fixed_src_ = (source_flags & APPLY_FIXED_SOURCES);
  apply_wgs_scatter_src_ = (source_flags & APPLY_WGS_SCATTER_SOURCES);
  apply_ags_scatter_src_ = (source_flags & APPLY_AGS_SCATTER_SOURCES);
  apply_wgs_fission_src_ = (source_flags & APPLY_WGS_FISSION_SOURCES);
  apply_ags_fission_src_ = (source_flags & APPLY_AGS_FISSION_SOURCES);
  apply_previous_precursor_src_ = (source_flags & APPLY_PREVIOUS_PRECURSOR_SOURCES);
  suppress_wg_scatter_src_ = (source_flags & SUPPRESS_WG_SCATTER);

  // Get group setup
  gs_i_ = groupset.first_group;
  gs_f_ = groupset.last_group;

  first_grp_ = 0;
  last_grp_ = lbs_problem_.GetNumGroups() - 1;

  default_zero_src_.assign(lbs_problem_.GetNumGroups(), 0.0);
  // Groups of phi read: the groupset's own groups for within-groupset terms, and every group when
  // an across-groupset term is applied.
  const bool reads_ags_phi = apply_ags_scatter_src_ or apply_ags_fission_src_;
  const bool reads_phi = reads_ags_phi or apply_wgs_scatter_src_ or apply_wgs_fission_src_;
  const auto read_first = reads_ags_phi ? first_grp_ : gs_i_;
  const auto read_last = reads_ags_phi ? last_grp_ : gs_f_;
  // Groups that the fission terms read. Their row of the production matrix is dense, so these
  // groups are gathered once per fissionable node, at moment 0 only.
  const bool reads_fission_phi = apply_ags_fission_src_ or apply_wgs_fission_src_;
  const auto fission_first = apply_ags_fission_src_ ? first_grp_ : gs_i_;
  const auto fission_last = apply_ags_fission_src_ ? last_grp_ : gs_f_;
  phi_node_moment_.assign(lbs_problem_.GetNumGroups(), 0.0);

  // The blocks are fetched now, not held, because a solver may redirect them between calls.
  const auto& layout = lbs_problem_.GetFluxMomentLayout();
  const auto q_block = q.Block(layout.GetGroupBlock(gs_i_));
  phi_group_blocks_.assign(lbs_problem_.GetNumGroups(), {});
  if (reads_phi)
    for (auto gp = read_first; gp <= read_last; ++gp)
      phi_group_blocks_[gp] = phi.Block(layout.GetGroupBlock(gp));

  const auto& cell_transport_views = lbs_problem_.GetCellTransportViews();

  const auto num_moments = lbs_problem_.GetNumMoments();
  const auto& ext_src_moments_local = lbs_problem_.GetExtSrcMomentsLocal();

  const auto& m_to_ell_em_map = groupset.quadrature->GetMomentToHarmonicsIndexMap();

  // The transfer and production matrices of the problem's mode (transposed in adjoint mode)
  const bool adjoint = lbs_problem_.GetOptions().adjoint;

  // Apply all nodal sources
  const auto& grid = lbs_problem_.GetGrid();
  const auto& discretization = lbs_problem_.GetSpatialDiscretization();
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& transport_view = cell_transport_views[cell->local_id];
    cell_volume_ = transport_view.GetVolume();

    // Obtain xs
    const auto& xs = transport_view.GetXS();

    const auto& S = xs.GetTransferMatrices(adjoint);
    const auto& F = xs.GetProductionMatrix(adjoint);
    const auto& precursors = xs.GetPrecursors();
    const auto& nu_delayed_sigma_f = xs.GetNuDelayedSigmaF();

    // Delayed emission spectrum of the cell, weighted by the precursor yields, for the delayed
    // fission source
    if ((apply_ags_fission_src_ or apply_wgs_fission_src_) and
        UseDelayedNeutronProduction(lbs_problem_) and xs.IsFissionable() and not precursors.empty())
    {
      delayed_spectrum_.assign(lbs_problem_.GetNumGroups(), 0.0);
      for (const auto& precursor : precursors)
        for (auto g = first_grp_; g <= last_grp_; ++g)
          delayed_spectrum_[g] += precursor.emission_spectrum[g] * precursor.fractional_yield;
    }

    // Loop over nodes
    const auto num_nodes = transport_view.GetNumNodes();
    for (int i = 0; i < num_nodes; ++i)
    {
      const auto node_id = discretization.MapDOFLocal(*cell, i);
      // Loop over moments
      for (unsigned int m = 0; m < num_moments; ++m)
      {
        const auto ell = m_to_ell_em_map[m].ell;
        // Groups of the groupset are contiguous at this node and moment, in q and in the
        // groupset's block of phi.
        const auto uk_map = transport_view.MapDOF(i, m, gs_i_);
        const auto q_map = transport_view.MapBlockDOF(i, m, gs_i_);
        // Within-groupset scattering reads the groupset's groups through this view, indexed
        // relative to gs_i_. Across-groupset scattering reads each coupled group in its own block,
        // so its cost follows the nonzeros of the transfer rows rather than the number of groups.
        const auto phi_gs = apply_wgs_scatter_src_
                              ? phi_group_blocks_[gs_i_].subspan(q_map, gs_f_ - gs_i_ + 1)
                              : std::span<const double>{};
        // The fission terms read every group in fission_first..fission_last, so those are
        // gathered, indexed by group. They are read only at moment 0 of a fissionable cell.
        if (reads_fission_phi and xs.IsFissionable() and ell == 0)
          for (auto gp = fission_first; gp <= fission_last; ++gp)
            phi_node_moment_[gp] = phi_group_blocks_[gp][transport_view.MapBlockDOF(i, m, gp)];
        const double* phi_im = phi_node_moment_.data();

        // Declare moment src
        fixed_src_moments_ = default_zero_src_.data();

        if (apply_fixed_src_ and lbs_problem_.GetOptions().use_src_moments and
            not ext_src_moments_local.empty())
          fixed_src_moments_ = &ext_src_moments_local[uk_map];

        // Loop over groupset groups
        for (auto g = gs_i_; g <= gs_f_; ++g)
        {
          g_ = g;

          double rhs = 0.0;

          // Apply fixed sources
          if (apply_fixed_src_)
            rhs += FixedSourceMoments();

          // Apply scattering sources
          if (ell < S.size())
          {
            const auto& S_ell = S[ell];
            // A material can have more groups than the problem. Only another simulated
            // groupset can supply an across-groupset scattering source.
            if (apply_ags_scatter_src_)
              for (const auto& [_, gp, sigma_sm] : S_ell.Row(g))
                if (gp <= last_grp_ and (gp < gs_i_ or gp > gs_f_))
                  rhs += sigma_sm * phi_group_blocks_[gp][transport_view.MapBlockDOF(i, m, gp)];

            // Add Within GroupSet Scattering (WGS)
            if (apply_wgs_scatter_src_)
              for (const auto& [_, gp, sigma_sm] : S_ell.Row(g))
                if (gp >= gs_i_ and gp <= gs_f_)
                {
                  if (suppress_wg_scatter_src_ and g_ == gp)
                    continue;
                  rhs += sigma_sm * phi_gs[gp - gs_i_];
                }
          }

          // Apply fission sources
          if (xs.IsFissionable() and ell == 0)
          {
            const auto& F_g = F[g];
            if (apply_ags_fission_src_)
              for (size_t gp = first_grp_; gp <= last_grp_; ++gp)
                if (gp < gs_i_ or gp > gs_f_)
                  rhs += F_g[gp] * phi_im[gp];

            if (apply_wgs_fission_src_)
              for (size_t gp = gs_i_; gp <= gs_f_; ++gp)
                rhs += F_g[gp] * phi_im[gp];

            if (UseDelayedNeutronProduction(lbs_problem_))
              rhs += DelayedFission(precursors, nu_delayed_sigma_f, phi_im, node_id);
          }

          // Add to destination vector
          q_block[q_map + (g - gs_i_)] += rhs;

        } // for g
      } // for m
    } // for dof i
  } // for cell

  AddAdditionalSources(groupset, q, phi, source_flags);
}

double
SourceFunction::FixedSourceMoments() const
{
  return fixed_src_moments_[g_ - gs_i_];
}

double
SourceFunction::DelayedFission(const PrecursorList& precursors,
                               const std::vector<double>& nu_delayed_sigma_f,
                               const double* phi,
                               std::size_t /*node_id*/) const
{
  if (precursors.empty())
    return 0.0;

  // In adjoint mode the delayed production chi_d[g] nu_d sigma_f[g'] is transposed, like the
  // production matrix.
  const bool adjoint = lbs_problem_.GetOptions().adjoint;
  double value = 0.0;
  if (apply_ags_fission_src_)
    for (auto gp = first_grp_; gp <= last_grp_; ++gp)
      if (gp < gs_i_ or gp > gs_f_)
        value +=
          delayed_spectrum_[adjoint ? gp : g_] * nu_delayed_sigma_f[adjoint ? g_ : gp] * phi[gp];

  if (apply_wgs_fission_src_)
    for (auto gp = gs_i_; gp <= gs_f_; ++gp)
      value +=
        delayed_spectrum_[adjoint ? gp : g_] * nu_delayed_sigma_f[adjoint ? g_ : gp] * phi[gp];

  return value;
}

void
SourceFunction::AddPointSources(const LBSGroupset& groupset,
                                const GroupsetBlockedSpan<double>& q,
                                const GroupsetBlockedSpan<const double>& /*unused*/,
                                const SourceFlags source_flags)
{
  const bool apply_fixed_src = (source_flags & APPLY_FIXED_SOURCES);

  const auto& transport_views = lbs_problem_.GetCellTransportViews();

  const auto gs_i = groupset.first_group;
  const auto gs_f = groupset.last_group;
  const double source_time = lbs_problem_.GetTime();
  const auto q_block = q.Block(lbs_problem_.GetFluxMomentLayout().GetGroupBlock(gs_i));

  // Apply point sources
  if (not lbs_problem_.GetOptions().use_src_moments and apply_fixed_src)
  {
    for (const auto& point_source : lbs_problem_.GetPointSources())
    {
      if (not point_source->IsActive(source_time))
        continue;

      for (const auto& subscriber : point_source->GetSubscribers())
      {
        const auto& transport_view = transport_views[subscriber.cell_local_id];

        const auto strength = point_source->GetStrength(source_time, lbs_problem_.GetNumGroups());
        const auto& node_weights = subscriber.node_weights;
        const auto volume_weight = subscriber.volume_weight;

        for (int i = 0; i < transport_view.GetNumNodes(); ++i)
        {
          const auto uk_map = transport_view.MapBlockDOF(i, 0, gs_i);
          for (auto g = gs_i; g <= gs_f; ++g)
            q_block[uk_map + (g - gs_i)] += strength[g] * node_weights(i) * volume_weight;
        } // for node i
      } // for subscriber
    } // for point source
  }
}

void
SourceFunction::AddVolumetricSources(const LBSGroupset& groupset,
                                     const GroupsetBlockedSpan<double>& q,
                                     const GroupsetBlockedSpan<const double>& phi,
                                     const SourceFlags source_flags)
{
  const bool apply_fixed_src = source_flags & APPLY_FIXED_SOURCES;

  const auto& grid = lbs_problem_.GetGrid();
  const auto& discretization = lbs_problem_.GetSpatialDiscretization();
  const auto& cell_transport_views = lbs_problem_.GetCellTransportViews();
  const auto num_groups = lbs_problem_.GetNumGroups();

  const auto gs_i = groupset.first_group;
  const auto gs_f = groupset.last_group;
  const double source_time = lbs_problem_.GetTime();
  const auto q_block = q.Block(lbs_problem_.GetFluxMomentLayout().GetGroupBlock(gs_i));

  // Go through each volumetric source, and its subscribing cells
  if (not lbs_problem_.GetOptions().use_src_moments and apply_fixed_src)
  {
    for (const auto& volumetric_source : lbs_problem_.GetVolumetricSources())
    {
      if (not volumetric_source->IsActive(source_time))
        continue;

      for (const auto local_id : volumetric_source->GetSubscribers())
      {
        const auto& cell = grid->GetLocalCell(local_id);
        const auto& transport_view = cell_transport_views[local_id];
        const auto nodes = discretization.GetCellNodeLocations(cell);
        const auto num_cell_nodes = discretization.GetCellNumNodes(cell);

        // Go through each of the cell nodes
        for (size_t i = 0; i < num_cell_nodes; ++i)
        {
          // Compute group-wise values for this node
          const auto src = volumetric_source->Evaluate(cell, nodes[i], num_groups, source_time);

          // Contribute to the source moments
          const auto dof_map = transport_view.MapBlockDOF(i, 0, gs_i);
          for (auto g = gs_i; g <= gs_f; ++g)
            q_block[dof_map + (g - gs_i)] += src[g];
        } // for node i
      } // for subscriber
    } // for volumetric source
  }
}

void
SourceFunction::AddCSDAAnnihilationSources(const LBSGroupset& groupset,
                                           const GroupsetBlockedSpan<double>& q,
                                           const GroupsetBlockedSpan<const double>& /*unused*/,
                                           const SourceFlags source_flags)
{
  const auto& annihilations = do_problem_.GetCSDAAnnihilations();
  if (annihilations.empty() or not(source_flags & APPLY_AGS_SCATTER_SOURCES))
    return;

  const auto& grid = lbs_problem_.GetGrid();
  const auto& discretization = lbs_problem_.GetSpatialDiscretization();
  const auto& cell_transport_views = lbs_problem_.GetCellTransportViews();
  const auto& emission = do_problem_.GetCSDAAnnihilationSource();
  const auto q_block =
    q.Block(lbs_problem_.GetFluxMomentLayout().GetGroupBlock(groupset.first_group));
  for (size_t a = 0; a < annihilations.size(); ++a)
  {
    const auto g_photon = annihilations[a].photon_group;
    if (g_photon < groupset.first_group or g_photon > groupset.last_group)
      continue;
    for (const auto& cell : grid->GetLocalCells())
    {
      const auto& transport_view = cell_transport_views[cell->local_id];
      for (int i = 0; i < transport_view.GetNumNodes(); ++i)
        q_block[transport_view.MapBlockDOF(i, 0, g_photon)] +=
          emission[a][discretization.MapDOFLocal(*cell, i)];
    }
  }
}

} // namespace opensn
