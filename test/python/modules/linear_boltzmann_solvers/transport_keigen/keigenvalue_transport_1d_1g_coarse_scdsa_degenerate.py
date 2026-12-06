#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
1D one-group k-eigenvalue problem with a nearly degenerate fundamental mode, with coarse SCDSA.

Two fuel slabs, 30 and 31 mean free paths thick, are coupled through 6 mean free paths of
scatterer, with vacuum on both sides. The two largest eigenvalues differ by 0.03 percent, a
dominance ratio of 0.99973. The second mode changes sign between the slabs. Newton's method on the
coarse problem starts from the power-iteration k, which lies below both eigenvalues, and finds the
second mode. Without shifted inverse iteration for the fundamental, every correction is skipped and
the iteration does not converge.

The reference is the largest eigenvalue of the same discretization solved without OpenSn: linear
discontinuous cells with the exact mass matrix, upwind traces, Gauss-Legendre directions, and
isotropic scattering. Coarse SCDSA changes only the iterative path, so its eigenvalue must agree
with the reference to within the solve tolerance.

With plain=True, the power iteration runs without acceleration and with converged inner solves,
and its convergence-rate estimate must approach the reference dominance ratio.
"""

import os
import sys

import numpy as np
from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import CoarseSCDSAAcceleration, DiscreteOrdinatesProblem
    from pyopensn.solver import PowerIterationKEigenSolver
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
    plain = bool(globals().get("plain", False))
    dx = 0.5
    n_angles = 16
    widths = [float(globals().get(name, default))
              for name, default in (("left", 30.0), ("gap", 6.0), ("right", 31.0))]
    # sigma_t, sigma_s, and nu sigma_f of simple_fissile.xs. With precursors, the steady-state
    # fission source uses the total yield, prompt and delayed.
    fuel = (1.0, 0.3, 0.7)
    scatterer = (1.0, 0.9, 0.0)

    xs_fuel = MultiGroupXS()
    xs_fuel.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")
    xs_scatterer = MultiGroupXS()
    xs_scatterer.CreateSimpleOneGroup(sigma_t=scatterer[0], c=scatterer[1])

    n_cells = [int(round(w / dx)) for w in widths]
    sigma_t, sigma_s, nu_sigma_f = [], [], []
    for n, material in zip(n_cells, (fuel, scatterer, fuel)):
        sigma_t += [material[0]] * n
        sigma_s += [material[1]] * n
        nu_sigma_f += [material[2]] * n
    spectrum = reference_spectrum(sigma_t, sigma_s, nu_sigma_f, dx, n_angles)
    k_reference = spectrum[0].real

    nodes = [i * dx for i in range(sum(n_cells) + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(zmin=widths[0], zmax=widths[0] + widths[1], infx=True, infy=True), 1, True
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
                # Coarse SCDSA needs one Richardson sweep per update. Without acceleration the
                # inner solves converge, so that the power iteration converges at the dominance
                # ratio.
                "inner_linear_method": "petsc_gmres" if plain else "classic_richardson",
                "l_max_its": 500 if plain else 1,
                "l_abs_tol": 1.0e-12 if plain else 1.0e-11,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs_fuel}, {"block_ids": [1], "xs": xs_scatterer}],
        options={
            "use_precursors": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )
    dominance_ratio = abs(spectrum[1]) / abs(spectrum[0])
    if plain:
        solver = PowerIterationKEigenSolver(problem=problem, max_iters=100000, k_tol=1.0e-10)
        solver.Initialize()
        solver.Execute()
        k = solver.GetEigenvalue()
        if rank == 0:
            print(f"Python reference dominance ratio: {dominance_ratio:.6f}")
            print(f"Python PI dominance ratio estimate: {solver.GetConvergenceRate():.6f}")
            print(f"Python PI-reference k-difference: {abs(k - k_reference):.3e}")
            print(f"Python PI converged: {int(solver.IsConverged())}")
    else:
        total = sum(widths)
        edges = [min(2.0 * i, total) for i in range(int(np.ceil(total / 2.0)) + 1)]
        acceleration = CoarseSCDSAAcceleration(
            problem=problem, coarse_mesh={"type": "cartesian", "z_edges": edges}
        )
        solver = PowerIterationKEigenSolver(
            problem=problem,
            acceleration=acceleration,
            anderson_depth=5,
            max_iters=1000,
            k_tol=1.0e-10,
        )
        solver.Initialize()
        solver.Execute()
        k = solver.GetEigenvalue()

        if rank == 0:
            print(f"Python reference dominance ratio: {dominance_ratio:.6f}")
            print(f"Python coarse SCDSA k-eigenvalue: {k:.10f}")
            print(f"Python coarse SCDSA-reference k-difference: {abs(k - k_reference):.3e}")
            print(f"Python coarse SCDSA converged: {int(solver.IsConverged())}")
            print(f"Python coarse SCDSA sweeps: {solver.GetNumSweeps()}")
            # The unaccelerated power iteration needs tens of thousands of sweeps.
            print(f"Python coarse SCDSA accelerates: {int(solver.GetNumSweeps() < 500)}")
