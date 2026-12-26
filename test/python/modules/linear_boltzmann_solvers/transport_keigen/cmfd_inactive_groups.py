#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""CMFD on a vacuum slab with a one-way transfer (issue #1375).

Only group 0 fissions and emits fission neutrons. In forward mode it scatters into group 1.
The adjoint transfer goes the other way, so the group 1 adjoint flux is zero. Both modes have
the same group 0 eigenproblem. Compare with tightly converged unaccelerated forward transport.

With identical total cross sections, the two groups have the same source-to-flux operator R.
On the fundamental spatial mode 1/R = 0.8 + 0.125/k, hence phi_1/phi_0 = 0.1/(1/R - 0.5)
in forward mode. Check this ratio and the adjoint zero relative to the peak group 0 flux.
The 1e-7 bounds allow for the 1e-10 iteration tolerances and the slab's high dominance ratio.
"""

import numpy as np
from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

grid = OrthogonalMeshGenerator(node_sets=[[0.5 * i for i in range(81)]]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.LoadFromOpenSn("../../../../assets/xs/cmfd_one_way_2g.xs")
quad = GLProductQuadrature1DSlab(n_polar=8, scattering_order=0)


def solve(method, adjoint, accelerate):
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2,
        groupsets=[dict(groups_from_to=(0, 1), angular_quadrature=quad,
                        inner_linear_method=method, l_abs_tol=1.e-12, l_max_its=200)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        options=dict(adjoint=adjoint, use_precursors=False, verbose_inner_iterations=False,
                     verbose_outer_iterations=False))
    options = {}
    if accelerate:
        cmfd = CMFDAcceleration(problem=problem, coarse_mesh="identity", coarse_groups=2)
        options["acceleration"] = cmfd
    solver = PowerIterationKEigenSolver(
        problem=problem, k_tol=1.e-10 if accelerate else 1.e-12, flux_tol=1.e-10,
        fission_source_tol=1.e-10, max_iters=500, compute_balance=True, **options)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError(f"Power iteration failed for {method}, {adjoint=}, {accelerate=}")
    if accelerate and (cmfd.GetNumAppliedCorrections() == 0 or cmfd.GetNumSkippedCorrections()):
        raise RuntimeError(f"Expected every CMFD correction to be applied for {method}, {adjoint=}")
    balance = solver.ComputeBalanceTable()
    phi = np.asarray(problem.GetPhiNewLocal()).reshape(-1, 2)
    k = solver.GetEigenvalue()
    ratio = 0. if adjoint else .1 / (.3 + .125 / k)
    error = MPI.COMM_WORLD.allreduce(np.max(abs(phi[:, 1] - ratio * phi[:, 0])), op=MPI.MAX)
    peak = MPI.COMM_WORLD.allreduce(np.max(abs(phi[:, 0])), op=MPI.MAX)
    imbalance = abs(balance["balance"] / balance["production_rate"])
    return k, solver.GetNumPowerIterations(), error / peak, imbalance


# Allow ample variation in iteration counts. Without the fix all adjoint corrections skip.
reference, iterations, _, _ = solve("petsc_gmres", False, False)
results = [solve(method, adjoint, True)
           for method in ("petsc_gmres", "classic_richardson") for adjoint in (False, True)]
Log(f"CMFD_ONE_WAY_K_ERROR {max(abs(r[0] - reference) for r in results)}")
Log(f"CMFD_ONE_WAY_SPECTRUM_ERROR {max(r[2] for r in results)}")
Log(f"CMFD_ONE_WAY_BALANCE {max(r[3] for r in results)}")
Log(f"CMFD_ONE_WAY_ACCELERATED {int(2 * max(r[1] for r in results) < iterations)}")
