#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check conservation on two fixed-work CBC power iterates."""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The balance
# target is zero at each prescribed iterate, since k + leakage = 0.7 + 0.3 * previous_k.

import math
from pathlib import Path

from mpi4py import MPI
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    comm = MPI.COMM_WORLD
    grid = OrthogonalMeshGenerator(
        node_sets=[[0.0, 0.5, 1.0]] * 3,
        partitioner=KBAGraphPartitioner(nx=comm.size, xcuts=[0.5] if comm.size == 2 else []),
    ).Execute()
    grid.SetUniformBlockID(0)
    quadrature = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8, scattering_order=0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(str(Path(__file__).resolve().parents[4] / "assets/xs/simple_fissile.xs"))

    # Eight allowances of 4096 binary64 unit round-offs cover the two sweeps, their
    # arithmetic per node and ordinate, outer updates and MPI reductions.
    tolerance = 8 * 4096 * 2.0 ** -53
    previous_k = 1.0
    max_error = 0.0
    for iterations in (1, 2):
        problem = DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            sweep_type="CBC",
            use_gpus=True,
            groupsets=[
                dict(
                    groups_from_to=(0, 0),
                    angular_quadrature=quadrature,
                    angle_aggregation_type="single",
                    allow_cycles=False,
                    inner_linear_method="petsc_richardson",
                    l_abs_tol=1.0e-13,
                    l_max_its=1,
                )
            ],
            xs_map=[dict(block_ids=[0], xs=xs)],
        )
        solver = PowerIterationKEigenSolver(problem=problem, max_iters=iterations, k_tol=1.0e-13)
        solver.Initialize()
        solver.Execute()
        if solver.GetNumPowerIterations() != iterations or solver.GetNumSweeps() != iterations:
            raise RuntimeError(f"Unexpected sweep count on power iterate {iterations}")

        k = solver.GetEigenvalue()
        leakage = solver.ComputeBalanceTable()["outflow_rate"]
        # On this unit-volume vacuum problem, the production ratio makes integrated phi = k.
        # Removal plus leakage equals the fission source 0.7 plus lagged scattering 0.3 k_prev.
        error = abs(k + leakage - (0.7 + 0.3 * previous_k))
        if not math.isfinite(error) or error > tolerance:
            raise RuntimeError(f"Power iterate {iterations} conservation error {error:.12e}")
        max_error = max(max_error, error)
        previous_k = k

    if comm.rank == 0:
        Log(f"CBC_POWER_MAX_BALANCE_ERROR={max_error:.16e}")
