#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
1D one-group k-eigenvalue problem with CMFD whose fundamental mode is nearly degenerate.

Two fuel slabs of 10 mean free paths are separated by 8 mean free paths of scatterer (c = 0.5),
with vacuum on both sides. All cross sections of the second slab are scaled by 1.001, so its own
eigenvalue is slightly larger, and the slabs are coupled only weakly through the scatterer. The
two largest eigenvalues differ by a relative gap of 5.7e-5. The coarse eigenproblem inherits the
gap, so its power iteration converges only once it is shifted close to the eigenvalue. A fixed
shift of 5% leaves it at about 0.999 per coarse iteration, and every correction was skipped.

The reference is the spectrum of the same discretization solved without OpenSn: linear
discontinuous cells with the exact mass matrix, upwind traces, Gauss-Legendre directions, and
isotropic scattering. CMFD must reproduce its largest eigenvalue to 1e-10 against a k tolerance of
1e-10, apply every correction, and converge in about 40 updates with coarse cells of one mean free
path.
"""

import os
import sys

import numpy as np
from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import (CMFDAcceleration, DiscreteOrdinatesProblem,
                                 PowerIterationKEigenSolver)
    from pyopensn.xs import MultiGroupXS


def reference_spectrum(sigma_t, sigma_s, nu_sigma_f, width, n_angles):
    """Return the eigenvalues of the discrete k-eigenvalue operator, largest magnitude first."""
    mu, weights = np.polynomial.legendre.leggauss(n_angles)
    weights = weights / 2.0
    n_cells = len(sigma_t)
    size = 2 * n_cells
    mass = width * np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0
    response = np.zeros((size, size))
    for direction, weight in zip(mu, weights):
        incoming = 0 if direction > 0 else 1
        loss = np.zeros((size, size))
        for c in range(n_cells):
            block = direction * np.array([[-0.5, 0.5], [-0.5, 0.5]]) + sigma_t[c] * mass
            block[incoming, incoming] += abs(direction)
            loss[2 * c:2 * c + 2, 2 * c:2 * c + 2] = block
            upwind = c - 1 if direction > 0 else c + 1
            if 0 <= upwind < n_cells:
                loss[2 * c + incoming, 2 * upwind + 1 - incoming] = -abs(direction)
        response += weight * np.linalg.solve(loss, np.kron(np.eye(n_cells), mass))
    scattering = np.diag(np.repeat(sigma_s, 2))
    fission = np.diag(np.repeat(nu_sigma_f, 2))
    operator = np.linalg.solve(np.eye(size) - response @ scattering, response @ fission)
    eigenvalues = np.linalg.eigvals(operator)
    return eigenvalues[np.argsort(-np.abs(eigenvalues))]


if __name__ == "__main__":
    dx = 0.5
    n_angles = 16
    widths = (10.0, 8.0, 10.0)
    scale = 1.001
    # sigma_t, sigma_s, and nu sigma_f of simple_fissile.xs. With precursors, the steady-state
    # fission source uses the total yield, prompt and delayed.
    fuel = (1.0, 0.3, 0.7)
    scatterer = (1.0, 0.5, 0.0)
    scaled_fuel = tuple(value * scale for value in fuel)

    xs_fuel = MultiGroupXS()
    xs_fuel.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")
    xs_scaled_fuel = MultiGroupXS()
    xs_scaled_fuel.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")
    xs_scaled_fuel.Scale(scale)
    xs_scatterer = MultiGroupXS()
    xs_scatterer.CreateSimpleOneGroup(sigma_t=scatterer[0], c=scatterer[1])

    n_cells = [int(round(w / dx)) for w in widths]
    sigma_t, sigma_s, nu_sigma_f = [], [], []
    for n, material in zip(n_cells, (fuel, scatterer, scaled_fuel)):
        sigma_t += [material[0]] * n
        sigma_s += [material[1]] * n
        nu_sigma_f += [material[2]] * n
    spectrum = reference_spectrum(sigma_t, sigma_s, nu_sigma_f, dx, n_angles)
    k_reference = spectrum[0].real
    gap = 1.0 - abs(spectrum[1]) / abs(spectrum[0])

    length = sum(widths)
    nodes = [i * dx for i in range(sum(n_cells) + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(zmin=widths[0], zmax=widths[0] + widths[1], infx=True, infy=True), 1, True
    )
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(zmin=widths[0] + widths[1], zmax=length, infx=True, infy=True), 2, True
    )
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLProductQuadrature1DSlab(
                    n_polar=n_angles, scattering_order=0
                ),
                "inner_linear_method": "classic_richardson",
                "l_max_its": 1,
            }
        ],
        xs_map=[
            {"block_ids": [0], "xs": xs_fuel},
            {"block_ids": [1], "xs": xs_scatterer},
            {"block_ids": [2], "xs": xs_scaled_fuel},
        ],
        options={
            "use_precursors": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )
    # Coarse cells of one mean free path.
    cmfd = CMFDAcceleration(
        problem=problem,
        coarse_mesh={"type": "cartesian", "z_edges": [float(i) for i in range(int(length) + 1)]},
    )
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=cmfd, max_iters=200, k_tol=1.0e-10
    )
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()
    if rank == 0:
        print(f"Python reference dominance gap: {gap:.3e}")
        print(f"Python CMFD-reference k-difference: {abs(k - k_reference):.3e}")
        print(f"Python CMFD converged: {int(solver.IsConverged())}")
        print(f"Python CMFD skipped corrections: {cmfd.GetNumSkippedCorrections()}")
        print(f"Python CMFD iterations: {solver.GetNumPowerIterations()}")
