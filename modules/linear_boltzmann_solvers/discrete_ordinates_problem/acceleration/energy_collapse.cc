// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "framework/data_types/dense_matrix.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace opensn
{
namespace
{

/**
 * Returns groups unreachable from any cycle of C or, with transpose, groups
 * that cannot reach a cycle. A nonzero diagonal counts as a cycle.
 * A non-negative matrix has positive spectral radius exactly when a cycle exists,
 * i.e. when this list contains fewer than n groups.
 */
std::vector<unsigned int>
GroupsWithoutCyclicInput(const DenseMatrix<double>& C,
                         const unsigned int n,
                         const bool transpose = false)
{
  const auto coupled = [&](unsigned int g, unsigned int gp)
  { return (transpose ? C(gp, g) : C(g, gp)) != 0.0; };
  // Kahn's algorithm: repeatedly remove groups that no remaining group couples into. A cycle
  // remains exactly when some group is never removed.
  std::vector<unsigned int> in_degree(n, 0);
  for (unsigned int g = 0; g < n; ++g)
    for (unsigned int gp = 0; gp < n; ++gp)
      if (coupled(g, gp))
        ++in_degree[g];
  std::vector<unsigned int> removable;
  for (unsigned int g = 0; g < n; ++g)
    if (in_degree[g] == 0)
      removable.push_back(g);
  for (std::size_t i = 0; i < removable.size(); ++i)
  {
    const auto gp = removable[i];
    for (unsigned int g = 0; g < n; ++g)
      if (g != gp and coupled(g, gp) and --in_degree[g] == 0)
        removable.push_back(g);
  }
  return removable;
}

} // namespace

TwoGridCollapsedInfo
MakeTwoGridCollapsedInfo(const MultiGroupXS& xs,
                         const std::vector<double>& dsa_diffusion_coeff,
                         EnergyCollapseScheme scheme,
                         const unsigned int first_group,
                         const unsigned int last_group,
                         const double time_absorption_scale)
{
  const std::string fname = "Two-grid energy collapse";

  const auto num_groups = xs.GetNumGroups();
  if (first_group > last_group or last_group >= num_groups)
    throw std::logic_error(fname + ": invalid group range [" + std::to_string(first_group) + ", " +
                           std::to_string(last_group) + "] for a cross section with " +
                           std::to_string(num_groups) + " groups.");
  if (dsa_diffusion_coeff.size() != num_groups)
    throw std::logic_error(fname + ": " + std::to_string(dsa_diffusion_coeff.size()) +
                           " diffusion coefficients given for a cross section with " +
                           std::to_string(num_groups) + " groups.");
  // The two-grid error mode lives in the groups of the accelerated groupset. Groups outside it are
  // not iterated with the groupset, so they are excluded from the collapse; scattering from the
  // groupset to them is removal (it is part of the total cross section).
  const unsigned int n = last_group - first_group + 1;
  const auto& diffusion_coeff_xs = dsa_diffusion_coeff;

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
  if (xs.GetTransferMatrices(false).empty())
    throw std::logic_error(fname + ": list of scattering matrices empty.");

  const auto& isotropic_transfer_matrix = xs.GetTransferMatrix(0, false);

  DenseMatrix<double> S(n, n, 0.0);
  for (unsigned int i = 0; i < n; ++i)
    for (const auto& [row_g, gprime, sigma] : isotropic_transfer_matrix.Row(first_group + i))
      if (gprime >= first_group and gprime <= last_group)
        S(i, gprime - first_group) = sigma;

  // Form A^{-1} B by rows. A conservative group may have positive total cross section
  // but zero removal. If its row of B also vanishes, the group is not driven by the
  // energy iteration. Leave it out of the initial spectrum and keep its row zero.
  // With nonzero input, a zero diagonal makes Jacobi undefined, and a negative one
  // (possible with multiplication) would violate non-negativity of the iteration matrix.
  // A ratio of finite cross sections can overflow. C then holds infinity, which still marks the
  // coupling. The downstream reconstruction below forms the ratio from S and the diagonal.
  DenseMatrix<double> C(n, n, 0.0);
  Vector<double> E(n, 0.0);
  std::vector<double> diagonal(n, 0.0);
  unsigned int undefined_row = n;
  const bool full = scheme == EnergyCollapseScheme::JFULL;
  for (unsigned int g = 0; g < n; ++g)
  {
    diagonal[g] = full ? sigma_t[g] - S(g, g) : sigma_t[g];
    for (unsigned int gp = 0; gp < n; ++gp)
    {
      if ((full and gp == g) or S(g, gp) == 0.0)
        continue;
      if (diagonal[g] > 0.0)
        C(g, gp) = S(g, gp) / diagonal[g];
      else
        undefined_row = std::min(undefined_row, g);
    }
  }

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
  const auto unforced = GroupsWithoutCyclicInput(C, n);
  const bool has_dominant_mode = undefined_row == n and has_group_coupling and unforced.size() < n;

  // The spectral shape is the eigenvector of the largest real (Perron) eigenvalue rho > 0 of the
  // non-negative iteration matrix C. Plain power iteration finds the eigenvalue of largest
  // magnitude, which need not be unique: Jacobi iteration matrices can have -rho as an eigenvalue
  // as well (e.g. two groups coupled by down- and upscatter), and power iteration then oscillates
  // and returns a meaningless vector. Iterating with C + s I, s >= rho > 0, makes every shifted
  // eigenvalue lambda + s with lambda != rho smaller in magnitude than rho + s. rho itself can be a
  // multiple eigenvalue (mutually uncoupled sets of groups with the same spectral radius); the
  // iteration then returns a non-negative vector of its eigenspace determined by the flat start.
  // The Gershgorin bound s = max_g sum_g' |C(g,g')| on the retained groups satisfies s >= rho.
  double rho = 0.0;
  double sum = 0.0;
  if (has_dominant_mode)
  {
    // For rho > 0, rho E(g) = sum_gp C(g,gp) E(gp) sets the unforced
    // entries to zero in removal order. The shift can otherwise leave a
    // residual that defeats the relative flux test in zero-flux groups.
    // Rows that cannot feed any cycle can be recovered by substitution.
    // Omit both sets from the shift bound and power iteration: a weakly
    // absorbing terminal group can have a huge row sum without affecting rho.
    const auto downstream = GroupsWithoutCyclicInput(C, n, /*transpose=*/true);
    std::vector<bool> keep(n, true);
    for (const auto g : unforced)
      keep[g] = false;
    for (const auto g : downstream)
      keep[g] = false;
    std::vector<unsigned int> active;
    for (unsigned int g = 0; g < n; ++g)
      if (keep[g])
        active.push_back(g);
    double shift = 0.0;
    for (const auto g : active)
    {
      double row_sum = 0.0;
      for (const auto gp : active)
        row_sum += std::fabs(C(g, gp));
      shift = std::max(shift, row_sum);
      E(g) = 1.0 / static_cast<double>(active.size());
    }

    constexpr int max_iterations = 100000;
    constexpr double tolerance = 1.0e-13;
    bool converged = false;
    for (int it = 0; it < max_iterations and not converged; ++it)
    {
      Vector<double> E_new(n, 0.0);
      double norm = 0.0;
      rho = 0.0;
      for (const auto g : active)
      {
        for (const auto gp : active)
          E_new(g) += C(g, gp) * E(gp);
        rho += E_new(g); // E has unit L1 norm and is non-negative.
        E_new(g) += shift * E(g);
        norm += std::fabs(E_new(g));
      }
      if (not(norm > 0.0) or not std::isfinite(norm))
        break;
      double change = 0.0;
      for (const auto g : active)
      {
        E_new(g) /= norm;
        change = std::max(change, std::fabs(E_new(g) - E(g)));
      }
      E = E_new;
      converged = change <= tolerance;
    }
    if (not converged)
      log.Log0Warning() << fname
                        << ": two-grid spectrum did not converge; the TGDSA correction may be "
                           "less effective";
    // Substitute in topological order so the absolute power-iteration
    // tolerance cannot swamp weakly fed groups. A long chain can amplify the
    // weights geometrically, past the range of a double. Each weight is
    // therefore stored as E(g) * 2^exponent[g], with |E(g)| in [0.5, 1) or
    // zero. A weight that later groups still read keeps its own exponent,
    // so neither overflow nor rescaling of the whole vector can lose it.
    std::vector<int> exponent(n, 0);
    const auto Normalize = [&](const unsigned int g, const int base)
    {
      int e = 0;
      E(g) = std::frexp(E(g), &e);
      exponent[g] = E(g) == 0.0 ? 0 : base + e;
    };
    for (const auto g : active)
      Normalize(g, 0);
    // Splits C(g, gp) = S(g, gp) / diagonal(g) into a mantissa in [0.5, 1) and an exponent
    // without forming the ratio, which can overflow.
    const auto SplitCoefficient = [&](const unsigned int g, const unsigned int gp, int& c_exponent)
    {
      int s_exponent = 0;
      int d_exponent = 0;
      const double ratio = std::frexp(S(g, gp), &s_exponent) / std::frexp(diagonal[g], &d_exponent);
      const double c_mantissa = std::frexp(ratio, &c_exponent);
      c_exponent += s_exponent - d_exponent;
      return c_mantissa;
    };
    if (rho > 0.0 and std::isfinite(rho))
    {
      int rho_exponent = 0;
      const double rho_mantissa = std::frexp(rho, &rho_exponent);
      for (auto it = downstream.rbegin(); it != downstream.rend(); ++it)
      {
        // Sum relative to the largest exponent among the products C(g, gp) E(gp). The
        // coefficients are split into mantissa and exponent as well, so that each term is below
        // 1 and the sum divided by rho_mantissa is below 2n. A coefficient near or beyond the
        // largest double then cannot overflow the sum or the quotient.
        int max_exponent = std::numeric_limits<int>::min();
        for (unsigned int gp = 0; gp < n; ++gp)
          if (C(*it, gp) != 0.0 and E(gp) != 0.0)
          {
            int c_exponent = 0;
            SplitCoefficient(*it, gp, c_exponent);
            max_exponent = std::max(max_exponent, exponent[gp] + c_exponent);
          }
        E(*it) = 0.0;
        if (max_exponent == std::numeric_limits<int>::min())
          continue;
        for (unsigned int gp = 0; gp < n; ++gp)
          if (C(*it, gp) != 0.0 and E(gp) != 0.0)
          {
            int c_exponent = 0;
            const double c_mantissa = SplitCoefficient(*it, gp, c_exponent);
            E(*it) += std::ldexp(c_mantissa * E(gp), exponent[gp] + c_exponent - max_exponent);
          }
        E(*it) /= rho_mantissa;
        Normalize(*it, max_exponent - rho_exponent);
      }
    }
    int max_exponent = std::numeric_limits<int>::min();
    for (unsigned int g = 0; g < n; ++g)
      if (E(g) != 0.0)
        max_exponent = std::max(max_exponent, exponent[g]);
    for (unsigned int g = 0; g < n; ++g)
    {
      E(g) = E(g) == 0.0 ? 0.0 : std::ldexp(E(g), exponent[g] - max_exponent);
      sum += std::fabs(E(g));
    }
  }

  // Compute two-grid diffusion quantities
  if (has_dominant_mode and std::isfinite(sum) and sum > 0.0)
    for (unsigned int g = 0; g < n; ++g)
      block_spectrum[g] = std::fabs(E(g)) / sum;
  else
  {
    if (undefined_row < n)
      log.Log0Warning()
        << fname << ": cannot form a nonnegative Jacobi iteration for group "
        << first_group + undefined_row
        << " with a nonpositive diagonal and nonzero incoming transfer. Using a flat "
           "two-grid spectrum.";
    else
      log.Log0Warning() << fname
                        << ": material has no lagged group-to-group scattering mode in groups ["
                        << first_group << ", " << last_group
                        << "]; using a flat two-grid spectrum for it";
    std::fill(block_spectrum.begin(), block_spectrum.end(), 1.0 / n);
  }

  for (unsigned int g = 0; g < n; ++g)
  {
    collapsed_D += diffusion_coeff[g] * block_spectrum[g];

    collapsed_sig_a += sigma_t[g] * block_spectrum[g];

    for (unsigned int gp = 0; gp < n; ++gp)
      collapsed_sig_a -= S(g, gp) * block_spectrum[gp];
  }

  // The sign of the collapsed absorption is taken from a second sum, in which the within-group
  // scattering is first subtracted from the total. Its roundoff is then that of the removal, also
  // where within-group scattering dominates. The n^2 products are off by at most about n^2 eps / 2
  // times the sum of their magnitudes. In a material that only scatters, the total is itself a
  // rounded sum of up to n transfers, off by at most about n eps / 2 times the total.
  double removal_balance = 0.0;
  double term_magnitude = 0.0;
  double total = 0.0;
  for (unsigned int g = 0; g < n; ++g)
  {
    const double removal = (sigma_t[g] - S(g, g)) * block_spectrum[g];
    removal_balance += removal;
    term_magnitude += std::fabs(removal);
    total += sigma_t[g] * block_spectrum[g];
    for (unsigned int gp = 0; gp < n; ++gp)
      if (gp != g)
      {
        const double transfer = S(g, gp) * block_spectrum[gp];
        removal_balance -= transfer;
        term_magnitude += std::fabs(transfer);
      }
  }
  const double sign_roundoff =
    std::numeric_limits<double>::epsilon() * ((n + 1.0) * (n + 1.0) * term_magnitude + n * total);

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
  tgci.negative_sig_a = removal_balance < -sign_roundoff;
  tgci.spectrum = spectrum;
  return tgci;
}

} // namespace opensn
