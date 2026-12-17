// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/discrete_ordinates_keigen_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/psi_local_storage.h"
#include "framework/data_types/ndarray.h"
#include "framework/math/unknown_manager/unknown_manager.h"

namespace opensn
{
class DiffusionSolver;
class GhostedParallelSTLVector;

class SMMAcceleration : public DiscreteOrdinatesKEigenAcceleration
{
public:
  explicit SMMAcceleration(const InputParameters& params);

  void CheckRequirements(std::vector<std::string>& errors) const override;
  void Initialize() final;
  void PreExecute() final;
  void PrePowerIteration() final;
  double PostPowerIteration() final;

private:
  void ComputeAuxiliaryUnitCellMatrices();
  void ComputeBoundaryFactors();
  void AssembleDiffusionBCs() const;

  void ComputeClosures(const PsiLocalStorage& psi);
  std::vector<double> ComputeSourceCorrection() const;

  void SetNodalDiffusionFissionSource(const std::vector<double>& phi0,
                                      std::vector<double>& out) const;
  void SetNodalDiffusionScatterSource(const std::vector<double>& phi0,
                                      std::vector<double>& out) const;
  std::vector<double> AssembleDiffusionRHS(const std::vector<double>& q0) const;

  /**
   * Returns the position of a node in bndry_nodes_, which is its position in the boundary factor
   * and closure storage.
   *
   * \param node A local node index of the transport discretization.
   * \throw std::logic_error If the node is not on a boundary face.
   */
  size_t BoundaryNodeIndex(uint64_t node) const;

  /// Spatial discretization method, from parameters
  const std::string sdm_;
  /// Absolute residual tolerance of the diffusion solves, from parameters
  const double l_abs_tol_;
  /// Maximum diffusion solve iterations, from parameters
  const unsigned int max_iters_;
  /// Maximum inner power iteration count, from parameters
  const int pi_max_its_;
  /// k-eigenvalue tolerance for inner power iterations, from parameters
  const double pi_k_tol_;

  PsiLocalStorage& psi_new_local_;

  /// Grid dimension, set in Initialize()
  unsigned int dimension_;
  /**
   * Number of independent components of a symmetric tensor of the grid dimension d, d (d + 1) / 2,
   * set in Initialize(). The components (k, l) with k <= l are stored row by row: xx, xy, xz, yy,
   * yz, zz in three dimensions.
   */
  unsigned int num_sym_components_;
  /**
   * Cell-wise tensor stiffness matrices, set in Initialize(). With the basis functions b_i, their
   * derivatives d_k b_i and the volume element dV of the coordinate system, the entry (i, j, s)
   * for the symmetric component s = (k, l) holds int d_k b_i d_k b_j dV if k = l and
   * int (d_k b_i d_l b_j + d_l b_i d_k b_j) dV if k < l. The two integrals of an off-diagonal
   * component differ, and their sum makes sum_s T_s K(i, j, s) equal to the full contraction
   * sum_kl T_kl int d_k b_i d_l b_j dV for a symmetric tensor T.
   */
  std::vector<NDArray<double, 3>> K_tensor_matrices_;
  /**
   * Local node indices of the transport discretization on the faces without a neighbor, of every
   * boundary type, sorted and unique. The boundary factors and closures are stored for these
   * nodes only, in this order. Set in Initialize().
   */
  std::vector<uint64_t> bndry_nodes_;
  /**
   * Quadrature approximated boundary factors, set in Initialize(): for each node of bndry_nodes_,
   * one value per groupset. The factor depends on the face normal, and a node on several faces of
   * its cell holds the factor of the last of them in the cell's face order, whether that face is
   * on the boundary or not.
   */
  std::vector<double> bndry_factors_;

  // Second moment closures, set in Initialize()
  ///@{
  /// One unknown per group with the num_sym_components_ components of the closure tensor
  UnknownManager tensor_uk_man_;
  /// Nodal closure tensors T = int (Omega Omega - I / 3) psi dOmega, which are symmetric
  std::shared_ptr<GhostedParallelSTLVector> tensors_;
  /**
   * Boundary closures: for each node of bndry_nodes_, one value per group. A node on several
   * boundary faces holds the closure of the last of them in the cell's face order.
   */
  std::vector<double> betas_;
  ///@}

  /**
   * Work vectors
   */
  ///@{
  std::vector<double> phi0_;
  std::vector<double> phi0_old_;
  std::vector<double> phi0_m_;
  std::vector<double> Sf_;
  std::vector<double> Ss_;
  ///@}

public:
  static InputParameters GetInputParameters();

  static std::shared_ptr<SMMAcceleration> Create(const ParameterBlock& params);
};

} // namespace opensn
