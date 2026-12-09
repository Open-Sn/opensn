// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/source_functions/source_flags.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include <cstdint>
#include <span>
#include <memory>
#include <utility>

namespace opensn
{

class LBSProblem;
class LBSGroupset;
class DiscreteOrdinatesProblem;

/**
 * Implements a customizable source function using virtual methods.
 * This base class will function well for steady simulations and kEigenvalue
 * simulations. It needs some customization for adjoint and transient.
 */
class SourceFunction
{
public:
  /// Constructor.
  explicit SourceFunction(const DiscreteOrdinatesProblem& do_problem);
  virtual ~SourceFunction() = default;

  /**
   * Sets the source moments for the groups in the current group set.
   *
   * \param groupset The groupset the under consideration.
   * \param q Source moments by groupset block; the sources are added to the groupset's block.
   * \param phi Flux moments by groupset block, read in every block that a selected term reads.
   * \param source_flags Flags for adding specific terms into the
   *        destination vector. Available flags are for applying
   *        the material source, across/within-group scattering,
   *        and across/within-groups fission.
   */
  virtual void operator()(const LBSGroupset& groupset,
                          const GroupsetBlockedSpan<double>& q,
                          const GroupsetBlockedSpan<const double>& phi,
                          SourceFlags source_flags);

  virtual double FixedSourceMoments() const;

  using PrecursorList = std::vector<MultiGroupXS::Precursor>;
  /**
   * Compute delayed particle precursor sources. `phi` holds the moment-0 flux at the current node,
   * indexed by group, of each group that an applied fission term reads: every group when the
   * across-groupset fission term is applied, otherwise the groups of the groupset. Other entries
   * are unspecified, and no entry is set when no fission term is applied.
   */
  virtual double DelayedFission(const PrecursorList& precursors,
                                const std::vector<double>& nu_delayed_sigma_f,
                                const double* phi,
                                std::size_t node_id) const;

  virtual void AddAdditionalSources(const LBSGroupset& groupset,
                                    const GroupsetBlockedSpan<double>& q,
                                    const GroupsetBlockedSpan<const double>& phi,
                                    SourceFlags source_flags)
  {
    AddPointSources(groupset, q, phi, source_flags);
    AddVolumetricSources(groupset, q, phi, source_flags);
    AddCSDAAnnihilationSources(groupset, q, phi, source_flags);
  }

  /// Adds point sources to the source moments.
  void AddPointSources(const LBSGroupset& groupset,
                       const GroupsetBlockedSpan<double>& q,
                       const GroupsetBlockedSpan<const double>& phi,
                       SourceFlags source_flags);

  /// Adds volumetric sources to the source moments.
  void AddVolumetricSources(const LBSGroupset& groupset,
                            const GroupsetBlockedSpan<double>& q,
                            const GroupsetBlockedSpan<const double>& phi,
                            SourceFlags source_flags);

  /**
   * Adds the annihilation photons of positrons slowing down through the cutoff of a CSDA problem
   * (see CSDAAnnihilation). Their emission depends on the energy slope of the positron flux,
   * which the Krylov vector does not carry, so it is the emission stored at the end of the latest
   * positron groupset solve (DiscreteOrdinatesProblem::GetCSDAAnnihilationSource), applied with
   * the across-groupset sources. It converges with the across-groupset iteration.
   */
  void AddCSDAAnnihilationSources(const LBSGroupset& groupset,
                                  const GroupsetBlockedSpan<double>& q,
                                  const GroupsetBlockedSpan<const double>& phi,
                                  SourceFlags source_flags);

protected:
  const DiscreteOrdinatesProblem& do_problem_;
  const LBSProblem& lbs_problem_;

  bool apply_fixed_src_ = false;
  bool apply_wgs_scatter_src_ = false;
  bool apply_ags_scatter_src_ = false;
  bool apply_wgs_fission_src_ = false;
  bool apply_ags_fission_src_ = false;
  bool apply_previous_precursor_src_ = false;
  bool suppress_wg_scatter_src_ = false;

  unsigned int gs_i_ = 0;
  unsigned int gs_f_ = 0;
  unsigned int first_grp_ = 0;
  unsigned int last_grp_ = 0;

  double cell_volume_ = 0.0;
  /// Delayed emission spectrum of the current cell, weighted by the precursor yields.
  std::vector<double> delayed_spectrum_;
  unsigned int g_ = 0;
  /// Fixed source of the current node and moment, indexed by group relative to gs_i_.
  const double* fixed_src_moments_ = nullptr;
  std::vector<double> default_zero_src_;
  /**
   * Moment-0 flux at the current node of the groups that the fission terms read, indexed by group.
   * Filled only at moment 0 of a fissionable cell; scattering reads phi in its blocks instead.
   */
  std::vector<double> phi_node_moment_;
  /// Block of phi that holds each group read by the current call, indexed by group.
  std::vector<std::span<const double>> phi_group_blocks_;
};

} // namespace opensn
