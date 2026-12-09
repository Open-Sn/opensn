#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
1D one-group k-eigenvalue slab of optically thick cells, accelerated with SCDSA.

A fuel region of 224 mean free paths has a scatterer (c = 0.5) reflector of 16 mean free paths on
each side and vacuum beyond. Every cell is 16 mean free paths thick. The fuel's infinite-medium
multiplication factor is one, so the slab is near critical, and its dominance ratio is about
0.9998, so the unaccelerated power iteration needs thousands of iterations. A coarse-mesh
correction loses its effect in cells this thick, while SCDSA's diffusion correction on the
transport mesh's own nodes does not. The fuel has delayed neutrons, which the fission source
includes.

The reference is the spectrum of the same discretization solved without OpenSn: linear
discontinuous cells with the exact mass matrix, upwind traces, Gauss-Legendre directions, and
isotropic scattering. SCDSA with one sweep per update must reproduce its largest eigenvalue to
1e-9 against a k tolerance of 1e-10, apply every correction, and converge with a rate below 0.5.

Checks:
  SCDSA_SLAB_K_DIFF: |k - k_reference|.
  SCDSA_SLAB_CONVERGED, SCDSA_SLAB_SKIPPED: convergence (1) and skipped corrections (0).
  SCDSA_SLAB_ACCELERATED: 1 when the convergence rate is below 0.5. The dominance ratio of the
    reference, which bounds the unaccelerated rate, is printed as SCDSA_SLAB_DOMINANCE_RATIO.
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
    from pyopensn.solver import (DiscreteOrdinatesProblem, PowerIterationKEigenSolver,
                                 SCDSAAcceleration)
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
    dx = 16.0
    n_angles = 16
    n_fuel_cells = 14
    # sigma_t, sigma_s, and nu sigma_f of simple_fissile.xs. With precursors, the steady-state
    # fission source uses the total yield, prompt and delayed.
    fuel = (1.0, 0.3, 0.7)
    scatterer = (1.0, 0.5, 0.0)

    xs_fuel = MultiGroupXS()
    xs_fuel.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")
    xs_scatterer = MultiGroupXS()
    xs_scatterer.CreateSimpleOneGroup(sigma_t=scatterer[0], c=scatterer[1])

    materials = [1] + [0] * n_fuel_cells + [1]
    sigma_t = [(fuel, scatterer)[m][0] for m in materials]
    sigma_s = [(fuel, scatterer)[m][1] for m in materials]
    nu_sigma_f = [(fuel, scatterer)[m][2] for m in materials]
    spectrum = reference_spectrum(sigma_t, sigma_s, nu_sigma_f, dx, n_angles)
    k_reference = spectrum[0].real

    nodes = [i * dx for i in range(len(materials) + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(1)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(zmin=dx, zmax=(n_fuel_cells + 1) * dx, infx=True, infy=True), 0, True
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
        ],
        options={
            "use_precursors": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )
    scdsa = SCDSAAcceleration(problem=problem)
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=scdsa, max_iters=200, k_tol=1.0e-10
    )
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()
    if rank == 0:
        print(f"SCDSA_SLAB_DOMINANCE_RATIO {abs(spectrum[1]) / abs(spectrum[0]):.6f}")
        print(f"SCDSA_SLAB_K_DIFF {abs(k - k_reference):.3e}")
        print(f"SCDSA_SLAB_CONVERGED {int(solver.IsConverged())}")
        print(f"SCDSA_SLAB_SKIPPED {scdsa.GetNumSkippedCorrections()}")
        print(f"SCDSA_SLAB_ACCELERATED {int(solver.GetConvergenceRate() < 0.5)}")
        print(f"SCDSA_SLAB_ITERATIONS {solver.GetNumPowerIterations()}")
