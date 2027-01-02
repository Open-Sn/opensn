#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Power iteration must converge the flux of groups that do not fission.

An infinite medium has three groups with a total cross section of 1. Group 0 fissions and scatters
only into group 1. Groups 1 and 2 scatter into each other and never back into group 0. The balance

    phi_0 = 0.6 phi_0 / k,  0.8 phi_1 = 0.4 phi_0 + 0.6 phi_2,  0.8 phi_2 = 0.6 phi_1

gives k = 0.6 and phi = (1, 8/7, 6/7). Neither k nor the fission source depends on groups 1 and 2,
so both settle in the first power iterations. The scattering between groups 1 and 2 takes more of
them in two cases: when the groups are in different groupsets, with one across-groupset pass per
power iteration, and when each power iteration makes one within-group iteration.

The error is the relative L2 error of (phi_0, phi_1, phi_2) divided by its fission source. It must
not exceed about flux_tol. With flux_tol=0 the solve stops with a much larger error.
"""

import math

from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

K_EXACT = 0.6
FLUX_EXACT = (1.0, 8.0 / 7.0, 6.0 / 7.0)
FLUX_TOL = 1.e-7

comm = MPI.COMM_WORLD
if comm.rank == 0:
    with open("flux_convergence.xs", "w") as f:
        f.write("NUM_GROUPS 3\nNUM_MOMENTS 1\n"
                "SIGMA_T_BEGIN\n0 1.0\n1 1.0\n2 1.0\nSIGMA_T_END\n"
                "SIGMA_F_BEGIN\n0 0.24\n1 0.0\n2 0.0\nSIGMA_F_END\n"
                "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 0.6\nPRODUCTION_MATRIX_END\n"
                "TRANSFER_MOMENTS_BEGIN\n"
                "M_GFROM_GTO_VAL 0 0 1 0.4\n"
                "M_GFROM_GTO_VAL 0 1 1 0.2\nM_GFROM_GTO_VAL 0 1 2 0.6\n"
                "M_GFROM_GTO_VAL 0 2 1 0.6\nM_GFROM_GTO_VAL 0 2 2 0.2\n"
                "TRANSFER_MOMENTS_END\n")
comm.barrier()
xs = MultiGroupXS()
xs.LoadFromOpenSn("flux_convergence.xs")
grid = OrthogonalMeshGenerator(node_sets=[[0.5 * i for i in range(5)]]).Execute()
grid.SetUniformBlockID(0)


def solve(groupsets, inner_iterations, flux_tol):
    """Return whether the solve converged, the relative error of k, and the flux error."""
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=3,
        groupsets=[dict(groups_from_to=groups,
                        angular_quadrature=GLProductQuadrature1DSlab(n_polar=2, scattering_order=0),
                        inner_linear_method="classic_richardson", l_abs_tol=1.e-12,
                        l_max_its=inner_iterations) for groups in groupsets],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[dict(name=name, type="reflecting") for name in ("zmin", "zmax")],
        options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False))
    solver = PowerIterationKEigenSolver(problem=problem, max_iters=500, flux_tol=flux_tol)
    solver.Initialize()
    solver.Execute()
    phi = problem.GetPhiNewLocal()
    totals = [comm.allreduce(sum(phi[g::3])) for g in range(3)]
    flux = [value / totals[0] for value in totals]
    error = math.dist(flux, FLUX_EXACT) / math.hypot(*FLUX_EXACT)
    return solver.IsConverged(), abs(solver.GetEigenvalue() / K_EXACT - 1.0), error


cases = {"GROUPSETS": ([(0, 1), (2, 2)], 200), "INNER": ([(0, 2)], 1)}
converged, k_error = True, 0.0
for name, case in cases.items():
    solved, case_k_error, error = solve(*case, FLUX_TOL)
    converged, k_error = converged and solved, max(k_error, case_k_error)
    Log(f"{name}_FLUX_ERROR_OVER_TOL {error / FLUX_TOL:.4f}")
    _, case_k_error, error = solve(*case, 0.0)
    k_error = max(k_error, case_k_error)
    Log(f"{name}_FLUX_ERROR_WITHOUT_TEST {error:.6f}")
Log(f"CONVERGED {int(converged)}")
Log(f"K_ERROR {k_error}")
