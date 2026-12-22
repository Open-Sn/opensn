#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Test an RZ sweep through a cell cycle.

Two polygons fill the square r in [0.5, 0.75], z in [0.5, 0.75]. A notch in their shared
boundary gives two shared edges with opposite dependencies for oblique directions. Thus the
sweep graph has a cell cycle, and the sweep lags the flux on one face of it. On one rank the
cycle is local. On two ranks each rank owns one polygon, and the cycle crosses the rank boundary.

Case 0 (infinite-medium limit): isotropic inflow phi_inf on every boundary and the uniform source
Q = sigma_a phi_inf. The exact solution psi = phi_inf is constant in space and angle. It is also
the exact solution of the discrete equations. For a constant, the streaming term, the angular
redistribution term and the surface terms are zero. The error is the maximum of |phi - phi_inf|
over all nodes, divided by phi_inf.

Case 1 (conservation): the source is only in the notched polygon and all boundaries are vacuum.
The converged discrete solution conserves particles: production = absorption + outflow. The error
is |production - absorption - outflow| / production. A lagged face flux that the sweep reads from
the wrong storage breaks this balance.

Each case prints CASEn_LAGGED (the largest lagged-unknown count on rank 0) and CASEn_ERROR.
The iteration stops at l_abs_tol = 1e-12. With c = 0.5 the error from the iteration is below
1e-11. The check limit 1e-9 is far above this error. It is far below the error of a wrong face
flux.
The option sweep_type selects "AAH" (default) or "CBC".
"""

from math import inf, isfinite
import os
import re
import sys
from tempfile import TemporaryFile

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.context import Log
from pyopensn.aquad import GLCProductQuadrature2DRZ
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.solver import DiscreteOrdinatesCurvilinearProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

SIGMA_T = 2.0
SCATTERING_RATIO = 0.5
PHI_INF = 3.0


def run_logged(solver):
    """Run the solver and distribute the largest lagged-unknown count rank 0 logs.

    Parameters
    ----------
    solver : SteadyStateSourceSolver
        Solver to execute on every rank.

    Returns
    -------
    int
        Largest logged count, or -1 if the solver logged no count.
    """
    lagged = -1
    if rank == 0:
        with TemporaryFile() as log, os.fdopen(os.dup(1), "wb") as stdout:
            os.dup2(log.fileno(), 1)
            try:
                solver.Execute()
            finally:
                os.dup2(stdout.fileno(), 1)
            log.seek(0)
            output = log.read()
            stdout.write(output)
        counts = [int(n) for n in re.findall(rb"lagged_unknowns\s*=\s*(\d+)", output)]
        lagged = max(counts) if counts else -1
    else:
        solver.Execute()
    return MPI.COMM_WORLD.allreduce(lagged, op=MPI.MAX)


def solve(grid, case):
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(SIGMA_T, SCATTERING_RATIO)
    sigma_a = SIGMA_T * (1.0 - SCATTERING_RATIO)
    source_strength = sigma_a * PHI_INF

    if case == 0:
        sources = [VolumetricSource(block_ids=[0, 1], group_strength=[source_strength])]
        boundaries = [
            {"name": name, "type": "isotropic", "group_strength": [PHI_INF]}
            for name in ("xmin", "xmax", "ymin", "ymax")
        ]
    else:
        sources = [VolumetricSource(block_ids=[1], group_strength=[source_strength])]
        boundaries = []

    problem = DiscreteOrdinatesCurvilinearProblem(
        mesh=grid,
        sweep_type=globals().get("sweep_type", "AAH"),
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DRZ(
                    n_polar=4, n_azimuthal=16, scattering_order=0
                ),
                "angle_aggregation_type": "single",
                "allow_cycles": True,
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 500,
            }
        ],
        xs_map=[{"block_ids": [0, 1], "xs": xs}],
        volumetric_sources=sources,
        boundary_conditions=boundaries,
        options={"verbose_inner_iterations": True},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    lagged = run_logged(solver)
    if not solver.IsConverged():
        raise RuntimeError(f"Case {case} did not converge.")
    if lagged <= 0:
        raise RuntimeError(f"Case {case} has no lagged unknowns, so it does not test a cycle cut.")

    if case == 0:
        values = list(problem.GetPhiNewLocal())
        assert MPI.COMM_WORLD.allreduce(len(values), op=MPI.SUM) == 8
        errors = (abs(v - PHI_INF) if isfinite(v) else inf for v in values)
        local_error = max(errors, default=0.0) / PHI_INF
        error = MPI.COMM_WORLD.allreduce(local_error, op=MPI.MAX)
    else:
        table = solver.ComputeBalanceTable()
        production = table["production_rate"]
        error = abs(production - table["absorption_rate"] - table["outflow_rate"]) / production
    if rank == 0:
        Log(f"CASE{case}_LAGGED {lagged}")
        Log(f"CASE{case}_ERROR {error:.6e}")


if __name__ == "__main__":
    if size not in (1, 2):
        sys.exit(f"Incorrect number of processors. Expected 1 or 2 but got {size}.")

    partitioner = KBAGraphPartitioner(ny=2, ycuts=[0.6]) if size == 2 else KBAGraphPartitioner()
    grid = FromFileMeshGenerator(
        filename="transport_2d_cyl_notch_cycle.obj",
        partitioner=partitioner,
        coord_sys="cylindrical",
    ).Execute()
    # An unstructured RZ mesh names its boundaries xmin (r min), xmax, ymin (z min) and ymax.
    grid.SetOrthogonalBoundaries()
    # The cut at z = 0.6 separates the notched polygon and triangle centroids.
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(RPPLogicalVolume(ymin=0.6, infx=True, infz=True), 1, True)
    for case in (0, 1):
        solve(grid, case)
