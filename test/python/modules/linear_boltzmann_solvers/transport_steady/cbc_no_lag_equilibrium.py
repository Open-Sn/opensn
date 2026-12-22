#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check CBC transport on a tetrahedral cube with a cyclic rank graph.

The cell graph is acyclic in each direction. With matching incoming flux and
a unit total cross section, the absorber equilibrium is phi[g] = g + 1.
The 48-group set splits ordinary face messages at a 1024-byte limit.
The one-group set uses complete face messages.
"""

# The uniform unit absorber balances the source group by group. A 1e-9 limit on flux error allows
# for the 1e-12 iteration tolerance and roundoff across groups.

import sys

from mpi4py import MPI
rank, size = MPI.COMM_WORLD.rank, MPI.COMM_WORLD.size


def MPIAllReduce(value, op="max"):
    return MPI.COMM_WORLD.allreduce(value, op=MPI.MAX)


def MPIBarrier():
    MPI.COMM_WORLD.Barrier()


from pyopensn.context import Log
from pyopensn.mesh import FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.xs import MultiGroupXS
from pyopensn.source import VolumetricSource
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver

if __name__ == "__main__":
    allow_cycles = globals().get("allow_cycles", False)
    send_window = globals().get("max_mpi_outstanding_sends", 0)
    grid = FromFileMeshGenerator(
        filename="../../../../assets/mesh/cube3.2.msh",
        partitioner=KBAGraphPartitioner(nx=size, xcuts=[0.032 * p / size for p in range(1, size)]),
    ).Execute()
    grid.SetUniformBlockID(0)
    grid.SetOrthogonalBoundaries()
    path = "cbc_equilibrium.xs"
    if rank == 0:
        with open(path, "w") as output:
            output.write("NUM_GROUPS 49\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n")
            for g in range(49):
                output.write(f"{g} 1.0\n")
            output.write("SIGMA_T_END\n")
    MPIBarrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    quad = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=8, scattering_order=0)
    reflecting = globals().get("reflecting", False)
    boundaries = []
    for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"):
        if reflecting and name in ("xmin", "ymin"):
            boundaries.append({"name": name, "type": "reflecting"})
        else:
            boundaries.append({"name": name, "type": "isotropic",
                               "group_strength": [float(g) for g in range(1, 50)]})
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=49,
        groupsets=[{"groups_from_to": interval, "angular_quadrature": quad,
                    "allow_cycles": allow_cycles,
                    "inner_linear_method": "petsc_gmres", "l_abs_tol": 1e-12,
                    "l_max_its": 200} for interval in [(0, 47), (48, 48)]],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(
            block_ids=[0], group_strength=[float(g) for g in range(1, 50)])],
        boundary_conditions=boundaries,
        sweep_type="CBC",
        options={"verbose_inner_iterations": True, "deterministic_sweeps": True,
                 "max_mpi_message_size": 1024,
                 "max_mpi_outstanding_sends": send_window},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    values = list(problem.GetPhiNewLocal())
    expected_values = grid.GetGlobalNumberOfCells() * 4 * 49
    assert MPI.COMM_WORLD.allreduce(len(values), op=MPI.SUM) == expected_values
    # max() drops a NaN argument, so count a nonfinite flux error as infinite.
    errors = (abs(phi / (i % 49 + 1) - 1.0) for i, phi in enumerate(values))
    error = MPIAllReduce(max((e if e < float("inf") else float("inf") for e in errors),
                             default=0.0))
    balance = solver.ComputeBalanceTable()
    relative_balance = abs(balance["balance"]) / balance["production_rate"]
    if rank == 0:
        Log(f"CBC_EQUILIBRIUM_ERROR={error:.16e}")
        Log(f"CBC_EQUILIBRIUM_BALANCE={relative_balance:.16e}")
