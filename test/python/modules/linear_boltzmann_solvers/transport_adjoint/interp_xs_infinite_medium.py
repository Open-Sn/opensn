#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Forward and adjoint fixed-source transport with interpolated cross sections.

Two-group cross sections are given at the four corners of a two-dimensional state grid,
(T, b) in {300, 900} x {0, 1}. The corner (300, 1) has no upscattering, so its transfer matrix
has a different sparsity pattern from the others. A LinearInterpolator evaluated at the state
point (450, 0.6) gives an InterpXS that is the only material of a 1D slab with reflecting
boundaries, an infinite medium.

At the state point the bilinear weights are (1 - f_T)(1 - f_b), (1 - f_T) f_b, f_T (1 - f_b) and
f_T f_b with f_T = 0.25 and f_b = 0.6. The cross sections are blended with these weights here,
independently of OpenSn, and the exact infinite-medium fluxes are the solutions of
  (diag(sigma_t) - S) phi = Q          (forward, S[g_to][g_from]),
  (diag(sigma_t) - S^T) phi* = Q*      (adjoint),
whatever the spatial and angular discretization. S is not symmetric, so the adjoint solve checks
the transposed interpolated transfer matrix that adjoint mode builds in the interpolator.

Checks:
  INTERP_XS_FWD_MAX_REL_ERR, INTERP_XS_ADJ_MAX_REL_ERR: max over nodes and groups of
  |phi_g / phi_g,exact - 1|. The inner solves converge to 1e-11, far below the 1e-7 acceptance.
"""

import os
import sys
import numpy as np

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import CartesianGrid, LinearInterpolator, PointwiseXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver

GRID = [[300.0, 900.0], [0.0, 1.0]]
STATE = [450.0, 0.6]
# Corner data in C order of the grid indices: (300, 0), (300, 1), (900, 0), (900, 1).
SIGMA_T = [[1.0, 2.0], [1.2, 2.4], [0.9, 1.9], [1.1, 2.2]]
TRANSFER = [  # TRANSFER[corner][g_to][g_from]
    [[0.5, 0.1], [0.4, 1.8]],
    [[0.6, 0.0], [0.5, 2.0]],
    [[0.45, 0.15], [0.35, 1.6]],
    [[0.55, 0.05], [0.45, 1.9]],
]
Q_FORWARD = [1.0, 0.5]
Q_ADJOINT = [0.3, 1.0]


def write_xs(path, sigma_t, transfer):
    sigma_a = [sigma_t[g] - sum(transfer[gp][g] for gp in range(2)) for g in range(2)]
    with open(path, "w") as f:
        f.write("NUM_GROUPS 2\nNUM_MOMENTS 1\n\nSIGMA_T_BEGIN\n")
        for g in range(2):
            f.write(f"{g} {sigma_t[g]}\n")
        f.write("SIGMA_T_END\n\nSIGMA_A_BEGIN\n")
        for g in range(2):
            f.write(f"{g} {sigma_a[g]}\n")
        f.write("SIGMA_A_END\n\nTRANSFER_MOMENTS_BEGIN\n")
        for g_to in range(2):
            for g_from in range(2):
                if transfer[g_to][g_from] != 0.0:
                    f.write(f"M_GFROM_GTO_VAL 0 {g_from} {g_to} {transfer[g_to][g_from]}\n")
        f.write("TRANSFER_MOMENTS_END\n")


def solve(grid, xs, adjoint):
    q = Q_ADJOINT if adjoint else Q_FORWARD
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-11,
                "l_max_its": 300,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=q)],
        boundary_conditions=[
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
        ],
        options={"adjoint": adjoint, "verbose_inner_iterations": False},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return np.array(problem.GetPhiNewLocal())


def max_rel_error(phi, phi_exact):
    local = 0.0
    for g in range(2):
        if phi.size:
            err = np.max(np.abs(phi[g::2] / phi_exact[g] - 1.0))
            local = max(local, err if np.isfinite(err) else 1.0e300)
    return comm.allreduce(local, op=MPI.MAX)


if __name__ == "__main__":
    # The bilinear blend of the corner data, computed independently of OpenSn
    f = [(STATE[d] - GRID[d][0]) / (GRID[d][1] - GRID[d][0]) for d in range(2)]
    weights = [(1 - f[0]) * (1 - f[1]), (1 - f[0]) * f[1], f[0] * (1 - f[1]), f[0] * f[1]]
    sigma_t = sum(w * np.array(s) for w, s in zip(weights, SIGMA_T))
    transfer = sum(w * np.array(s) for w, s in zip(weights, TRANSFER))
    phi_exact = np.linalg.solve(np.diag(sigma_t) - transfer, Q_FORWARD)
    phi_adjoint_exact = np.linalg.solve(np.diag(sigma_t) - transfer.T, Q_ADJOINT)

    xs_data = np.empty((2, 2), dtype=object)
    paths = []
    for corner in range(4):
        path = f"interp_xs_infinite_medium_c{corner}_r{rank}.xs"
        write_xs(path, SIGMA_T[corner], TRANSFER[corner])
        xs = PointwiseXS()
        xs.LoadFromOpenSn(path)
        xs_data[corner // 2, corner % 2] = xs
        paths.append(path)
    for path in paths:
        os.remove(path)

    interpolator = LinearInterpolator(CartesianGrid(GRID), xs_data)
    interp_xs = interpolator.Evaluate(STATE)

    nodes = [i * 10.0 / 10 for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)

    fwd_err = max_rel_error(solve(grid, interp_xs, False), phi_exact)
    adj_err = max_rel_error(solve(grid, interp_xs, True), phi_adjoint_exact)

    if rank == 0:
        print(f"INTERP_XS_FWD_MAX_REL_ERR {fwd_err:.6e}")
        print(f"INTERP_XS_ADJ_MAX_REL_ERR {adj_err:.6e}")
