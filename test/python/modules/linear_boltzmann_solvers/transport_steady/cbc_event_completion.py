#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check completion and particle balance across a reflecting, two-material slab.

In both materials the isotropic volume source is twice the absorption cross
section, so the exact scalar flux is 2. Matching isotropic inflow and reflection
preserve the constant angular flux, and production equals absorption plus net
leakage. The two MPI ranks meet at the material interface.

The flux metric is the maximum absolute error from 2 over both ranks.
The balance metric divides the absolute defect by the exact source rate, 3.
The scattering ratio is zero, so scattering adds no residual amplification.
The 1e-9 threshold allows 1e-10 for the 1e-12 solve tolerance and reflection.
It also allows 1e-10 for double-precision arithmetic and MPI reductions.
"""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The exact flux
# and particle balance give zero errors independent of completion order.

from math import isfinite

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size


def MPIAllReduce(value, op):
    return MPI.COMM_WORLD.allreduce(value, op=MPI.MAX)


from pyopensn.context import Log
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def make_problem(grid, use_gpus):
    xs_map = []
    sources = []
    for block, sigma in enumerate((1.0, 2.0)):
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma, 0.0)
        xs_map.append({"block_ids": [block], "xs": xs})
        sources.append(VolumetricSource(block_ids=[block], group_strength=[2.0 * sigma]))

    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{
            "groups_from_to": (0, 0),
            "angular_quadrature": GLProductQuadrature1DSlab(n_polar=16, scattering_order=0),
            "angle_aggregation_type": "single",
            "allow_cycles": False,
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.0e-12,
            "l_max_its": 30,
        }],
        xs_map=xs_map,
        volumetric_sources=sources,
        boundary_conditions=[
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "isotropic", "group_strength": [2.0]},
        ],
        sweep_type="CBC",
        use_gpus=use_gpus,
    )


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(
        node_sets=[[i / 8 for i in range(9)]],
        partitioner=KBAGraphPartitioner(nz=size, zcuts=[i / size for i in range(1, size)]),
    ).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=0.5, zmax=1.0), 1, True
    )

    problem = make_problem(grid, globals().get("use_device", False))

    solver = SteadyStateSourceSolver(problem=problem, compute_balance=True)
    solver.Initialize()
    flux_error = 0.0
    balance_error = 0.0
    for _ in range(2):
        problem.ZeroPhi()
        solver.Execute()
        values = problem.GetPhiNewLocal()
        local_error = max(abs(value - 2.0) if isfinite(value) else float("inf") for value in values)
        flux_error = max(flux_error, MPIAllReduce(local_error, op="max"))
        balance = solver.ComputeBalanceTable()
        # Integrated volumetric source over the unit slab is 3.0.
        defect = abs(balance["balance"]) / 3.0
        balance_error = max(balance_error, defect if isfinite(defect) else float("inf"))
    if rank == 0:
        Log(f"CBC_EVENT_FLUX_ERROR={flux_error:.16e}")
        Log(f"CBC_EVENT_BALANCE_ERROR={balance_error:.16e}")
