// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "framework/data_types/dense_matrix.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace opensn
{
namespace
{

/**
 * Returns whether the directed graph of the nonzero entries of the n x n matrix C has a cycle (a
 * nonzero diagonal entry is a cycle). A non-negative matrix has a positive spectral radius exactly
 * when this graph has a cycle; otherwise it is nilpotent.
 */
bool
HasCouplingCycle(const DenseMatrix<double>& C, const unsigned int n)
{
  // Kahn's algorithm: repeatedly remove groups that no remaining group couples into. A cycle
  // remains exactly when some group is never removed.
  std::vector<unsigned int> in_degree(n, 0);
  for (unsigned int g = 0; g < n; ++g)
    for (unsigned int gp = 0; gp < n; ++gp)
      if (C(g, gp) != 0.0)
        ++in_degree[g];
  std::vector<unsigned int> removable;
  for (unsigned int g = 0; g < n; ++g)
    if (in_degree[g] == 0)
      removable.push_back(g);
  unsigned int num_removed = 0;
  while (not removable.empty())
  {
    const auto gp = removable.back();
    removable.pop_back();
    ++num_removed;
    for (unsigned int g = 0; g < n; ++g)
      if (g != gp and C(g, gp) != 0.0 and --in_degree[g] == 0)
        removable.push_back(g);
  }
  return num_removed < n;
}

} // namespace

TwoGridCollapsedInfo
MakeTwoGridCollapsedInfo(const MultiGroupXS& xs,
                         EnergyCollapseScheme scheme,
                         const unsigned int first_group,
                         const unsigned int last_group,
                         const double time_absorption_scale,
                         const bool adjoint)
{
  const std::string fname = "acceleration::MakeTwoGridCollapsedInfo";

  const auto num_groups = xs.GetNumGroups();
  if (first_group > last_group or last_group >= num_groups)
    throw std::logic_error(fname + ": invalid group range [" + std::to_string(first_group) + ", " +
                           std::to_string(last_group) + "] for a cross section with " +
                           std::to_string(num_groups) + " groups.");
  // The two-grid error mode lives in the groups of the accelerated groupset. Groups outside it are
  // not iterated with the groupset, so they are excluded from the collapse; scattering from the
  // groupset to them is removal (it is part of the total cross section).
  const unsigned int n = last_group - first_group + 1;
  const auto& diffusion_coeff_xs = xs.GetDiffusionCoefficient(adjoint);

  // Include the time absorption 1/(v theta dt) of the theta scheme in the total cross section
  // and the diffusion coefficient.
  std::vector<double> sigma_t(n);
  std::vector<double> diffusion_coeff(n);
  for (unsigned int i = 0; i < n; ++i)
  {
    sigma_t[i] = xs.GetSigmaTotal()[first_group + i];
    diffusion_coeff[i] = diffusion_coeff_xs[first_group + i];
  }
  if (time_absorption_scale > 0.0)
  {
    const auto& inv_velocity = xs.GetInverseVelocity();
    if (inv_velocity.size() < num_groups)
      throw std::logic_error(fname + ": time-dependent two-grid acceleration requires inverse "
                                     "velocities.");
    for (unsigned int i = 0; i < n; ++i)
    {
      const double tau = inv_velocity[first_group + i] * time_absorption_scale;
      sigma_t[i] += tau;
      diffusion_coeff[i] =
        AddTimeAbsorptionToDiffusionCoefficient(diffusion_coeff_xs[first_group + i], tau);
    }
  }

  // Make a Dense matrix from sparse transfer matrix
  if (xs.GetTransferMatrices(adjoint).empty())
    throw std::logic_error(fname + ": list of scattering matrices empty.");

  const auto& isotropic_transfer_matrix = xs.GetTransferMatrix(0, adjoint);

  DenseMatrix<double> S(n, n, 0.0);
  for (unsigned int i = 0; i < n; ++i)
    for (const auto& [row_g, gprime, sigma] : isotropic_transfer_matrix.Row(first_group + i))
      if (gprime >= first_group and gprime <= last_group)
        S(i, gprime - first_group) = sigma;

  // Compiling the A and B matrices for different methods
  DenseMatrix<double> A(n, n, 0.0);
  DenseMatrix<double> B(n, n, 0.0);
  for (unsigned int g = 0; g < n; ++g)
  {
    if (scheme == EnergyCollapseScheme::JFULL)
    {
      A(g, g) = sigma_t[g] - S(g, g);
      for (unsigned int gp = 0; gp < g; ++gp)
        B(g, gp) = S(g, gp);

      for (unsigned int gp = g + 1; gp < n; ++gp)
        B(g, gp) = S(g, gp);
    }
    else if (scheme == EnergyCollapseScheme::JPARTIAL)
    {
      A(g, g) = sigma_t[g];
      for (unsigned int gp = 0; gp < n; ++gp)
        B(g, gp) = S(g, gp);
    }
  } // for g

  // Correction for zero xs groups
  // Some cross sections developed from monte-carlo
  // methods can result in some of the groups
  // having zero cross sections. In that case
  // it will screw up the power iteration
  // initial guess of 1.0. Here we reset them
  for (unsigned int g = 0; g < n; ++g)
    if (sigma_t[g] < 1.0e-16)
      A(g, g) = 1.0;

  auto Ainv = Inverse(A);
  auto C = Mult(Ainv, B);
  Vector<double> E(n, 1.0);

  double collapsed_D = 0.0;
  double collapsed_sig_a = 0.0;
  std::vector<double> block_spectrum(n, 1.0);

  // Perform power iteration. Without group-to-group scattering within the groupset there is no
  // two-grid error mode coupling the groups; a flat spectrum is used instead. The same holds when
  // the scattering between the groups has no cycle and there is no lagged within-group scattering,
  // e.g. downscatter only or upscatter only: C is then nilpotent (rho = 0), the iteration error
  // vanishes after n iterations, and there is no dominant eigenvector.
  bool has_group_coupling = false;
  for (unsigned int g = 0; g < n; ++g)
    for (unsigned int gp = 0; gp < n; ++gp)
      if (g != gp)
        has_group_coupling = has_group_coupling or C(g, gp) != 0.0;
  const bool has_dominant_mode = has_group_coupling and HasCouplingCycle(C, n);

  // The spectral shape is the eigenvector of the largest real (Perron) eigenvalue rho > 0 of the
  // non-negative iteration matrix C. Plain power iteration finds the eigenvalue of largest
  // magnitude, which need not be unique: Jacobi iteration matrices can have -rho as an eigenvalue
  // as well (e.g. two groups coupled by down- and upscatter), and power iteration then oscillates
  // and returns a meaningless vector. Iterating with C + s I, s >= rho > 0, makes every shifted
  // eigenvalue lambda + s with lambda != rho smaller in magnitude than rho + s. rho itself can be a
  // multiple eigenvalue (mutually uncoupled sets of groups with the same spectral radius); the
  // iteration then returns a non-negative vector of its eigenspace determined by the flat start.
  // The Gershgorin bound s = max_g sum_g' |C(g,g')| satisfies s >= rho.
  double rho = 0.0;
  double sum = 0.0;
  bool converged = false;
  if (has_dominant_mode)
  {
    double shift = 0.0;
    for (unsigned int g = 0; g < n; ++g)
    {
      double row_sum = 0.0;
      for (unsigned int gp = 0; gp < n; ++gp)
        row_sum += std::fabs(C(g, gp));
      shift = std::max(shift, row_sum);
    }

    constexpr int max_iterations = 100000;
    constexpr double tolerance = 1.0e-13;
    for (unsigned int g = 0; g < n; ++g)
      E(g) = 1.0 / n;
    for (int it = 0; it < max_iterations and not converged; ++it)
    {
      Vector<double> E_new = Mult(C, E);
      double norm = 0.0;
      for (unsigned int g = 0; g < n; ++g)
      {
        E_new(g) += shift * E(g);
        norm += std::fabs(E_new(g));
      }
      if (not(norm > 0.0) or not std::isfinite(norm))
        break;
      double change = 0.0;
      for (unsigned int g = 0; g < n; ++g)
      {
        E_new(g) /= norm;
        change = std::max(change, std::fabs(E_new(g) - E(g)));
      }
      rho = norm - shift; // E has unit L1 norm and is non-negative
      E = E_new;
      converged = change <= tolerance;
    }
    if (not converged)
      log.Log0Warning() << fname
                        << ": two-grid spectrum did not converge; the TGDSA correction may be "
                           "less effective.";
    for (unsigned int g = 0; g < n; ++g)
      sum += std::fabs(E(g));
  }

  // Compute two-grid diffusion quantities
  if (has_dominant_mode and std::isfinite(sum) and sum > 0.0)
    for (unsigned int g = 0; g < n; ++g)
      block_spectrum[g] = std::fabs(E(g)) / sum;
  else
  {
    log.Log0Warning() << fname
                      << ": material has no lagged group-to-group scattering mode in groups ["
                      << first_group << ", " << last_group
                      << "]; using a flat two-grid spectrum for it.";
    std::fill(block_spectrum.begin(), block_spectrum.end(), 1.0 / n);
  }

  for (unsigned int g = 0; g < n; ++g)
  {
    collapsed_D += diffusion_coeff[g] * block_spectrum[g];

    collapsed_sig_a += sigma_t[g] * block_spectrum[g];

    for (unsigned int gp = 0; gp < n; ++gp)
      collapsed_sig_a -= S(g, gp) * block_spectrum[gp];
  }

  // Local correction of the error modes other than the Perron mode, L = h(C) (A - B)^-1 with
  // h(C) = (rho I - C) / (2 rho), and the weights c = (I - (A - B) L)^T 1 of the residual in the
  // diffusion source. (A - B)^-1 = (I - C)^-1 A^-1 amplifies the Perron mode by 1 / (1 - rho), and
  // rho I - C removes it only to the accuracy of rho, so a groupset that absorbs almost nothing
  // gets no local correction.
  constexpr double min_absorption = 1.0e-8;
  std::vector<double> local_correction;
  std::vector<double> source_weights(n, 1.0);
  if (has_dominant_mode and converged and rho > 0.0 and 1.0 - rho > min_absorption)
  {
    DenseMatrix<double> I_minus_C(n, n);
    DenseMatrix<double> rho_I_minus_C(n, n);
    DenseMatrix<double> A_minus_B(n, n);
    for (unsigned int g = 0; g < n; ++g)
      for (unsigned int gp = 0; gp < n; ++gp)
      {
        const double identity = g == gp ? 1.0 : 0.0;
        I_minus_C(g, gp) = identity - C(g, gp);
        rho_I_minus_C(g, gp) = rho * identity - C(g, gp);
        A_minus_B(g, gp) = A(g, gp) - B(g, gp);
      }
    const auto L =
      Mult(Mult(Mult(rho_I_minus_C, InverseGEPivoting(I_minus_C)), Ainv), 1.0 / (2.0 * rho));
    const auto AmB_L = Mult(A_minus_B, L);

    local_correction.assign(static_cast<size_t>(n) * n, 0.0);
    for (unsigned int g = 0; g < n; ++g)
      for (unsigned int gp = 0; gp < n; ++gp)
      {
        local_correction[static_cast<size_t>(g) * n + gp] = L(g, gp);
        source_weights[gp] -= AmB_L(g, gp);
      }
  }

  // The spectrum is indexed by global group and is zero outside the groupset.
  std::vector<double> spectrum(num_groups, 0.0);
  for (unsigned int g = 0; g < n; ++g)
    spectrum[first_group + g] = block_spectrum[g];

  // Verbose output the spectrum
  log.Log0Verbose1() << "Fundamental eigen-value: " << rho;
  std::stringstream outstr;
  for (auto& xi : block_spectrum)
    outstr << xi << '\n';
  log.Log0Verbose1() << outstr.str();

  TwoGridCollapsedInfo tgci{};
  tgci.collapsed_D = collapsed_D;
  tgci.collapsed_sig_a = collapsed_sig_a;
  tgci.spectrum = spectrum;
  tgci.local_correction = std::move(local_correction);
  tgci.source_weights = std::move(source_weights);
  return tgci;
}

} // namespace opensn
