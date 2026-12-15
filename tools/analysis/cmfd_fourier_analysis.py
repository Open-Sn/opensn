#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Numerical Fourier analysis of CMFD with one transport sweep per update.

The analysis follows the standard approach for the convergence of acceleration methods: the
iteration is linearized about the infinite-medium solution, and the spectral radius of the
linearized update is its asymptotic convergence rate per update (Larsen, Diffusion-synthetic
acceleration methods for discrete-ordinates problems, Transport Theory Stat. Phys. 13, 1984;
for CMFD, Zhu et al., An optimally diffusive Coarse Mesh Finite Difference method to accelerate
neutron transport calculations, Ann. Nucl. Energy 95, 2016). The infinite medium is a periodic
slab of identical coarse cells. Its Fourier modes are the eigenvectors of the linearized update,
and with enough coarse cells per period the spectral radius of the update converges to the
supremum over all wavenumbers.

The discretization is the one OpenSn uses in 1D: linear discontinuous finite elements with the
exact mass matrix and upwind traces, as in test/assets/xs/cmfd_dg_slab_reference.py, and
Gauss-Legendre directions with weights normalized to one. One update is one source iteration
(one sweep with the scattering source of the previous iterate) followed by the CMFD correction of
OpenSn: the partial-current closure with the two-point diffusion coupling D / tau between equal
coarse cells (D = 1 / 3 in units of the mean free path), the coarse balance solved exactly, and
the multiplicative prolongation of the ratio of the coarse solution to the restricted flux. The
problem has one group, isotropic scattering with ratio c, and a uniform source, so that the
fixed point is the uniform flux. Lengths are in mean free paths.

Usage: cmfd_fourier_analysis.py [--directions N] [--coarse-cells K]
Prints the spectral radius per update against the coarse-cell thickness tau, for one and for four
transport cells per coarse cell and several scattering ratios.
"""
import argparse

import numpy as np

MASS = np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0


def sweep(phi, c, source, width, num_cells, mu, weights):
    """One source iteration on the periodic slab: returns the scalar flux and the angular flux.

    Each direction is swept cell by cell in its upwind order. The outgoing flux of the period is
    an affine function of its incoming flux, so one sweep with zero incoming flux and one
    without source give the periodic incoming flux. A general LU factorization of the periodic
    system is avoided: Gaussian elimination with partial pivoting can grow exponentially on it
    (Wilkinson, Rounding Errors in Algebraic Processes, 1963).
    """
    emission = c * phi + source
    psi = np.zeros((len(mu), 2 * num_cells))
    for m, direction in enumerate(mu):
        incoming = 0 if direction > 0 else 1
        block = direction * np.array([[-0.5, 0.5], [-0.5, 0.5]]) + width * MASS
        block[incoming, incoming] += abs(direction)
        inverse = np.array([[block[1, 1], -block[0, 1]], [-block[1, 0], block[0, 0]]]) / (
            block[0, 0] * block[1, 1] - block[0, 1] * block[1, 0])
        order = range(num_cells) if direction > 0 else range(num_cells - 1, -1, -1)

        def march(psi_in, with_source):
            values = np.zeros(2 * num_cells)
            for cell in order:
                rows = slice(2 * cell, 2 * cell + 2)
                rhs = width * MASS @ emission[rows] if with_source else np.zeros(2)
                rhs[incoming] += abs(direction) * psi_in
                values[rows] = inverse @ rhs
                psi_in = values[2 * cell + 1 - incoming]
            return values, psi_in

        _, out_source = march(0.0, True)
        _, transmission = march(1.0, False)
        psi[m], _ = march(out_source / (1.0 - transmission), True)
    return weights @ psi, psi


def cmfd_update(phi, c, source, width, cells_per_coarse, num_coarse, mu, weights,
                closure="partial", theta=0.0, prolongation="flat"):
    """One CMFD update: a source iteration, then the CMFD correction.

    closure: "partial" for the partial-current closure (pCMFD) of OpenSn, or "net" for the
    net-current closure of standard CMFD. theta: artificial diffusion added to the coupling
    D / tau, as in odCMFD, where the coarse diffusion coefficient is 1 / (3 Sigma_t) + theta tau
    (Zhu et al., Ann. Nucl. Energy 95, 2016). prolongation: "flat" for the multiplicative ratio of
    the coarse solution to the restricted flux, or "linear" for lpCMFD, which adds the difference
    of the two, interpolated linearly between its averages at the coarse-cell edges (Wang and
    Xiao, Nucl. Sci. Eng. 190, 2018).
    """
    num_cells = cells_per_coarse * num_coarse
    phi_half, psi = sweep(phi, c, source, width, num_cells, mu, weights)
    tau = width * cells_per_coarse
    # Restricted flux: the average of the cell averages of each coarse cell.
    cell_average = 0.5 * (phi_half[0::2] + phi_half[1::2])
    restricted = cell_average.reshape(num_coarse, cells_per_coarse).mean(axis=1)
    # Transport partial currents across the coarse face on the right of each coarse cell. The
    # outgoing node of the last transport cell of the coarse cell for mu > 0, and the incoming
    # node of the first transport cell of the next coarse cell for mu < 0.
    positive = mu > 0
    right_node = np.array([2 * (cells_per_coarse * (i + 1)) - 1 for i in range(num_coarse)])
    left_node_next = np.array([(2 * cells_per_coarse * (i + 1)) % (2 * num_cells)
                               for i in range(num_coarse)])
    current_right = (weights[positive] * mu[positive]) @ psi[positive][:, right_node]
    current_left = (weights[~positive] * -mu[~positive]) @ psi[~positive][:, left_node_next]
    d_tilde = (1.0 / 3.0) / tau + theta
    following = np.roll(restricted, -1)
    operator = np.zeros((num_coarse, num_coarse))
    if closure == "partial":
        # J+ = D/2 (Phi_I - Phi_J) + Dhat+ Phi_I and J- = D/2 (Phi_J - Phi_I) + Dhat- Phi_J.
        dhat_plus = (current_right - 0.5 * d_tilde * (restricted - following)) / restricted
        dhat_minus = (current_left - 0.5 * d_tilde * (following - restricted)) / following
        out_owner, out_next = d_tilde + dhat_plus, -d_tilde - dhat_minus
    else:
        # J = D (Phi_I - Phi_J) + Dhat (Phi_I + Phi_J) reproduces the transport net current.
        net = current_right - current_left
        dhat = (net - d_tilde * (restricted - following)) / (restricted + following)
        out_owner, out_next = d_tilde + dhat, -d_tilde + dhat
    for i in range(num_coarse):
        j = (i + 1) % num_coarse
        # The net current from I to J, out_owner Phi_I + out_next Phi_J, leaves I and enters J.
        operator[i, i] += out_owner[i]
        operator[i, j] += out_next[i]
        operator[j, i] -= out_owner[i]
        operator[j, j] -= out_next[i]
        operator[i, i] += (1.0 - c) * tau
    coarse = np.linalg.solve(operator, source * tau * np.ones(num_coarse))
    if prolongation == "flat":
        return phi_half * np.repeat(coarse / restricted, 2 * cells_per_coarse)
    difference = coarse - restricted
    left_edge = 0.5 * (np.roll(difference, 1) + difference)
    right_edge = 0.5 * (difference + np.roll(difference, -1))
    # Nodes of transport cell k of a coarse cell lie at fractions k/n and (k + 1)/n of it.
    fractions = np.array([[k / cells_per_coarse, (k + 1) / cells_per_coarse]
                          for k in range(cells_per_coarse)]).ravel()
    correction = left_edge[:, None] + (right_edge - left_edge)[:, None] * fractions[None, :]
    return phi_half + correction.ravel()


def spectral_radius(tau, c, cells_per_coarse, num_coarse, num_directions, **scheme):
    mu, weights = np.polynomial.legendre.leggauss(num_directions)
    weights = weights / 2.0
    width = tau / cells_per_coarse
    source = 1.0 - c
    fixed_point = np.ones(2 * cells_per_coarse * num_coarse)

    def update(phi):
        return cmfd_update(phi, c, source, width, cells_per_coarse, num_coarse, mu, weights,
                           **scheme)

    assert np.allclose(update(fixed_point), fixed_point, atol=1e-11), \
        "the uniform flux is not a fixed point"
    # Jacobian of the update at the fixed point by central differences. The update is smooth
    # there, and the differences agree with the derivative to O(h^2).
    step = 1.0e-6
    size = len(fixed_point)
    jacobian = np.zeros((size, size))
    for k in range(size):
        delta = np.zeros(size)
        delta[k] = step
        jacobian[:, k] = (update(fixed_point + delta) - update(fixed_point - delta)) / (2.0 * step)
    return float(np.max(np.abs(np.linalg.eigvals(jacobian))))


def mip_operator(width, num_cells, sigma_a):
    """MIP diffusion operator of OpenSn's DSA on the periodic slab, for nodal linear elements.

    The symmetric interior penalty form with D = 1/3, the penalty kappa = max(4 D / h_perp, 1/4)
    averaged over the two cells of a face, and h_perp = h / 2 for a slab cell, as in
    DiffusionMIPSolver (Wang and Ragusa, Nucl. Sci. Eng. 2010).
    """
    diffusion = 1.0 / 3.0
    size = 2 * num_cells
    matrix = np.zeros((size, size))
    stiffness = diffusion / width * np.array([[1.0, -1.0], [-1.0, 1.0]])
    for cell in range(num_cells):
        rows = slice(2 * cell, 2 * cell + 2)
        matrix[rows, rows] += stiffness + sigma_a * width * MASS
    kappa = max(4.0 * diffusion / (width / 2.0), 0.25)
    for cell in range(num_cells):
        left, right = cell, (cell + 1) % num_cells
        # The face between the right node of `left` and the left node of `right`, normal +x.
        # Jump [u] = u_left(face) - u_right(face); average flux {D u'} of the two cells.
        jump = np.zeros(size)
        jump[2 * left + 1], jump[2 * right] = 1.0, -1.0
        flux = np.zeros(size)
        flux[2 * left], flux[2 * left + 1] = -0.5 * diffusion / width, 0.5 * diffusion / width
        flux[2 * right] += -0.5 * diffusion / width
        flux[2 * right + 1] += 0.5 * diffusion / width
        matrix += kappa * np.outer(jump, jump) - np.outer(jump, flux) - np.outer(flux, jump)
    return matrix


def keigen_update(state, c, width, cells_per_coarse, num_coarse, mu, weights, dsa=None,
                  order="dsa-cmfd"):
    """One power iteration with CMFD in the infinite medium, linearizable about its fixed point.

    state is the nodal flux followed by k. The medium has scattering ratio c and production
    nu Sigma_f = 1 - c per unit Sigma_t, so that k_inf = 1 with a uniform flux. The update makes one
    sweep with the lagged scattering and fission sources, (c + (1 - c) / k) phi, solves the
    pCMFD coarse k-eigenproblem exactly for its fundamental mode, prolongs its shape with the flat
    multiplicative ratio, normalizes the flux to unit mean, and takes the coarse eigenvalue as k.
    dsa: None, "scatter" for OpenSn's within-group DSA after the sweep, which corrects with the
    scattering source of the sweep's change and the absorption 1 - c, or "total" for a DSA that
    also includes the lagged fission source, with the absorption 1 - c - (1 - c) / k. That
    operator is singular at criticality in the infinite medium, in the uniform mode only, which
    the coarse correction and the normalization treat, so its minimum-norm solution is used.
    order: "dsa-cmfd" (OpenSn's order), "cmfd-dsa", or "dsa-only", which updates k by the
    production ratio of the DSA-corrected flux instead of a coarse correction.
    """
    phi, k = state[:-1], state[-1]
    f = 1.0 - c
    num_cells = cells_per_coarse * num_coarse
    phi_half, psi = sweep(phi, c + f / k, 0.0, width, num_cells, mu, weights)

    def apply_dsa(flux):
        ratio = c if dsa == "scatter" else c + f / k
        rhs = np.zeros(2 * num_cells)
        change = flux - phi
        for cell in range(num_cells):
            rows = slice(2 * cell, 2 * cell + 2)
            rhs[rows] = ratio * width * MASS @ change[rows]
        operator = mip_operator(width, num_cells, 1.0 - ratio)
        return flux + np.linalg.lstsq(operator, rhs, rcond=None)[0]

    if order == "dsa-only":
        flux = apply_dsa(phi_half) if dsa is not None else phi_half
        # The production ratio of the uniform-production medium is the mean flux ratio.
        k_new = k * flux.mean() / phi.mean()
        return np.append(flux / flux.mean(), k_new)
    if dsa is not None and order == "dsa-cmfd":
        phi_half = apply_dsa(phi_half)
    phi_new, k_new = coarse_correction(phi_half, psi, c, width, cells_per_coarse, num_coarse,
                                       mu, weights)
    if dsa is not None and order == "cmfd-dsa":
        phi_new = apply_dsa(phi_new)
    return np.append(phi_new / phi_new.mean(), k_new)


def coarse_correction(phi_half, psi, c, width, cells_per_coarse, num_coarse, mu, weights):
    """pCMFD k-eigen correction of a swept flux: the flat-prolonged fundamental mode and its k."""
    f = 1.0 - c
    num_cells = cells_per_coarse * num_coarse
    tau = width * cells_per_coarse
    cell_average = 0.5 * (phi_half[0::2] + phi_half[1::2])
    restricted = cell_average.reshape(num_coarse, cells_per_coarse).mean(axis=1)
    positive = mu > 0
    right_node = np.array([2 * (cells_per_coarse * (i + 1)) - 1 for i in range(num_coarse)])
    left_node_next = np.array([(2 * cells_per_coarse * (i + 1)) % (2 * num_cells)
                               for i in range(num_coarse)])
    current_right = (weights[positive] * mu[positive]) @ psi[positive][:, right_node]
    current_left = (weights[~positive] * -mu[~positive]) @ psi[~positive][:, left_node_next]
    d_tilde = (1.0 / 3.0) / tau
    following = np.roll(restricted, -1)
    dhat_plus = (current_right - 0.5 * d_tilde * (restricted - following)) / restricted
    dhat_minus = (current_left - 0.5 * d_tilde * (following - restricted)) / following
    loss = np.zeros((num_coarse, num_coarse))
    for i in range(num_coarse):
        j = (i + 1) % num_coarse
        loss[i, i] += d_tilde + dhat_plus[i] + (1.0 - c) * tau
        loss[i, j] += -d_tilde - dhat_minus[i]
        loss[j, j] += d_tilde + dhat_minus[i]
        loss[j, i] += -d_tilde - dhat_plus[i]
    # Fundamental mode of loss Phi = (1 / k) f tau Phi: the largest eigenvalue of f tau loss^-1.
    values, vectors = np.linalg.eig(f * tau * np.linalg.inv(loss))
    mode = int(np.argmax(values.real))
    coarse = np.abs(vectors[:, mode].real)
    coarse *= restricted.mean() / coarse.mean()
    phi_new = phi_half * np.repeat(coarse / restricted, 2 * cells_per_coarse)
    return phi_new, values[mode].real


def keigen_spectral_radius(tau, c, cells_per_coarse, num_coarse, num_directions, dsa=None,
                           order="dsa-cmfd"):
    mu, weights = np.polynomial.legendre.leggauss(num_directions)
    weights = weights / 2.0
    width = tau / cells_per_coarse
    fixed_point = np.append(np.ones(2 * cells_per_coarse * num_coarse), 1.0)

    def update(state):
        return keigen_update(state, c, width, cells_per_coarse, num_coarse, mu, weights, dsa,
                             order)

    assert np.allclose(update(fixed_point), fixed_point, atol=1e-10), \
        "the uniform flux with k = 1 is not a fixed point"
    step = 1.0e-6
    size = len(fixed_point)
    jacobian = np.zeros((size, size))
    for k in range(size):
        delta = np.zeros(size)
        delta[k] = step
        jacobian[:, k] = (update(fixed_point + delta) - update(fixed_point - delta)) / (2.0 * step)
    return float(np.max(np.abs(np.linalg.eigvals(jacobian))))


def optimal_theta(tau, c, cells_per_coarse, num_coarse, num_directions, closure):
    """The theta of odCMFD: the artificial diffusion that minimizes the spectral radius."""
    def rate(theta):
        return spectral_radius(tau, c, cells_per_coarse, num_coarse, num_directions,
                               closure=closure, theta=theta)
    grid = np.linspace(0.0, 0.5, 11)
    rates = [rate(theta) for theta in grid]
    best = int(np.argmin(rates))
    low, high = grid[max(best - 1, 0)], grid[min(best + 1, len(grid) - 1)]
    golden = (np.sqrt(5.0) - 1.0) / 2.0
    a, b = high - golden * (high - low), low + golden * (high - low)
    rate_a, rate_b = rate(a), rate(b)
    for _ in range(14):
        if rate_a < rate_b:
            high, b, rate_b = b, a, rate_a
            a = high - golden * (high - low)
            rate_a = rate(a)
        else:
            low, a, rate_a = a, b, rate_b
            b = low + golden * (high - low)
            rate_b = rate(b)
    theta, value = (a, rate_a) if rate_a < rate_b else (b, rate_b)
    if rates[best] < value:
        theta, value = grid[best], rates[best]
    return theta, value


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--directions", type=int, default=16)
    parser.add_argument("--coarse-cells", type=int, default=16)
    parser.add_argument("--study", choices=["pcmfd", "od-lp", "keigen"], default="pcmfd",
                        help="pcmfd: OpenSn's scheme for several scattering ratios; od-lp: CMFD, "
                             "odCMFD and lpCMFD with both closures; keigen: OpenSn's scheme in "
                             "the power iteration of a k-eigenproblem")
    parser.add_argument("--scattering-ratio", type=float, default=0.99)
    args = parser.parse_args()
    thicknesses = [0.25, 0.5, 1.0, 1.35, 2.0, 3.0, 4.0, 5.4, 8.0, 16.0, 22.0]
    if args.study == "pcmfd":
        for cells_per_coarse in (1, 4):
            for c in (0.9, 0.99, 0.999):
                rates = [spectral_radius(tau, c, cells_per_coarse, args.coarse_cells,
                                         args.directions) for tau in thicknesses]
                table = " ".join(f"{tau:g}:{rate:.3f}" for tau, rate in zip(thicknesses, rates))
                print(f"cells_per_coarse={cells_per_coarse} c={c}: {table}", flush=True)
        return
    if args.study == "keigen":
        for cells_per_coarse in (1, 4):
            for c in (0.5, 0.9, 0.99):
                rates = [keigen_spectral_radius(tau, c, cells_per_coarse, args.coarse_cells,
                                                args.directions) for tau in thicknesses]
                table = " ".join(f"{tau:g}:{rate:.3f}" for tau, rate in zip(thicknesses, rates))
                print(f"k-eigen cells_per_coarse={cells_per_coarse} c={c}: {table}", flush=True)
        return
    c = args.scattering_ratio
    for cells_per_coarse in (1, 4):
        print(f"cells_per_coarse={cells_per_coarse} c={c}: rate per update (theta of od)",
              flush=True)
        for closure in ("net", "partial"):
            name = "CMFD" if closure == "net" else "pCMFD"
            common = (c, cells_per_coarse, args.coarse_cells, args.directions)
            plain = [spectral_radius(tau, *common, closure=closure) for tau in thicknesses]
            table = " ".join(f"{t:g}:{r:.3f}" for t, r in zip(thicknesses, plain))
            print(f"  {name:6s} flat  : {table}", flush=True)
            linear = [spectral_radius(tau, *common, closure=closure, prolongation="linear")
                      for tau in thicknesses]
            table = " ".join(f"{t:g}:{r:.3f}" for t, r in zip(thicknesses, linear))
            print(f"  {name:6s} linear: {table}", flush=True)
            od = [optimal_theta(tau, *common, closure) for tau in thicknesses]
            table = " ".join(f"{t:g}:{r:.3f}({th:.3f})" for t, (th, r) in zip(thicknesses, od))
            print(f"  {name:6s} od    : {table}", flush=True)


if __name__ == "__main__":
    main()
