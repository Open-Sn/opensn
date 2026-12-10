// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aah_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds.h"
#include "framework/simd/simd_allocator.h"

namespace opensn
{

/// Implementation of the Adams-Adams-Hawkins Flux data structure.
class AAH_FLUDS : public FLUDS
{
public:
  /**
   * This constructor initializes an auxiliary FLUDS based on a primary FLUDS. The restriction here
   * is that the auxiliary FLUDS has the exact same sweep ordering as the primary FLUDS.
   */
  AAH_FLUDS(unsigned int num_groups,
            size_t num_angles,
            const AAH_FLUDSCommonData& common_data,
            bool csda_enabled);

  bool CSDASlopeEnabled() const { return csda_enabled_; }

  /**
   * Given a sweep ordering index, the outgoing face counter, the outgoing face dof, this function
   * computes the location of this position's upwind psi in the local upwind psi vector and returns
   * a reference to it.
   */
  double* OutgoingPsi(std::size_t cell_so_index,
                      int outb_face_counter,
                      std::size_t face_dof,
                      std::size_t n);
  double* OutgoingPsiE(std::size_t cell_so_index,
                       int outb_face_counter,
                       std::size_t face_dof,
                       std::size_t n);

  void CorrectNewDelayedAngularFlux(const DelayedFluxCorrection& correction) override;

  void AddToNewDelayedAngularSlope(const DelayedFluxCorrection& correction) override;

  void TallyDelayedIncomingCurrent(const AngularQuadrature& quadrature,
                                   const std::vector<std::uint32_t>& angle_indices,
                                   bool subtract_old,
                                   const DelayedCurrentTally& tally) const override;

  /**
   * Given a sweep ordering index, the incoming face counter, the incoming face dof, this function
   * computes the location where to store this position's outgoing psi and returns a reference to
   * it.
   */
  double* UpwindPsi(std::size_t cell_so_index,
                    int inc_face_counter,
                    std::size_t face_dof,
                    unsigned int g,
                    std::size_t n);
  double* UpwindPsiE(std::size_t cell_so_index,
                     int inc_face_counter,
                     std::size_t face_dof,
                     unsigned int g,
                     std::size_t n);

  /// Given a outbound face counter this method returns a pointer to the location
  double* NLOutgoingPsi(int outb_face_count, std::size_t face_dof, std::size_t n);
  double* NLOutgoingPsiE(int outb_face_count, std::size_t face_dof, std::size_t n);

  /**
   * Given a sweep ordering index, the incoming face counter, the incoming face dof, this function
   * computes the location where to obtain the position's upwind psi.
   */
  double*
  NLUpwindPsi(int nonl_inc_face_counter, std::size_t face_dof, unsigned int g, std::size_t n);
  double*
  NLUpwindPsiE(int nonl_inc_face_counter, std::size_t face_dof, unsigned int g, std::size_t n);

  size_t GetPrelocIFaceDOFCount(std::size_t prelocI) const;
  size_t GetDelayedPrelocIFaceDOFCount(std::size_t prelocI) const;
  size_t GetDeplocIFaceDOFCount(std::size_t deplocI) const;

  void ClearLocalAndReceivePsi() override;
  void ClearSendPsi() override;
  void AllocateInternalLocalPsi() override;
  void AllocateOutgoingPsi() override;

  void AllocateDelayedLocalPsi() override;
  void AllocatePrelocIOutgoingPsi() override;
  void AllocateDelayedPrelocIOutgoingPsi() override;

  void SetDelayedOutgoingPsiOldToNew() override;
  void SetDelayedOutgoingPsiNewToOld() override;

  void SetDelayedLocalPsiOldToNew() override;
  void SetDelayedLocalPsiNewToOld() override;

private:
  /// Adds the nodal values to the new delayed angular fluxes, or to their CSDA energy slopes.
  void AddToNewDelayedValues(const DelayedFluxCorrection& correction, bool energy_slope);

  /**
   * Calls `fn(cell_local_id, face, prelocI, block_stride, node_offsets)` for every incoming face
   * of a local cell that reads delayed angular fluxes. `prelocI` is the delayed predecessor
   * location that sends them, or -1 for a cyclic dependency within this location. The value of
   * face node fj, group g and direction n is at `block_stride * n + node_offsets[fj] + g` of that
   * delayed storage.
   */
  template <typename Fn>
  void ForEachDelayedIncomingFace(const Fn& fn) const;

  const AAH_FLUDSCommonData& common_data_;
  const bool csda_enabled_;

  // local_psi_n_block_stride[fc]. Given face category fc, the value is
  // total number of faces that store information in this category's buffer
  // per angle
  std::vector<size_t> local_psi_Gn_block_strideG_; // Custom G

  size_t delayed_local_psi_Gn_block_strideG_; // Custom G

  std::vector<SimdVector<double>> local_psi_;
  std::vector<SimdVector<double>> local_psiE_;
  SimdVector<double> delayed_local_psi_;
  SimdVector<double> delayed_local_psi_old_;
  SimdVector<double> delayed_local_psiE_;
  SimdVector<double> delayed_local_psiE_old_;
  std::vector<SimdVector<double>> deplocI_outgoing_psi_;
  std::vector<SimdVector<double>> prelocI_outgoing_psi_;
  std::vector<SimdVector<double>> boundryI_incoming_psi_;
  std::vector<SimdVector<double>> deplocI_outgoing_psiE_;
  std::vector<SimdVector<double>> prelocI_outgoing_psiE_;

  std::vector<SimdVector<double>> delayed_prelocI_outgoing_psi_;
  std::vector<SimdVector<double>> delayed_prelocI_outgoing_psi_old_;
  std::vector<SimdVector<double>> delayed_prelocI_outgoing_psiE_;
  std::vector<SimdVector<double>> delayed_prelocI_outgoing_psiE_old_;
};

} // namespace opensn
