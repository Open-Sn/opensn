#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
3D adjacent reflecting and time-dependent arbitrary boundary-condition test.

Uses a small orthogonal mesh with:
  xmin/ymin: reflecting
  xmax/ymax: time-dependent arbitrary
  zmin/zmax: vacuum

The pulse is active for t <= 0.1. Boundary conditions are evaluated at
t^{n+theta}, which is t^{n+1} for backward Euler, so with dt = 0.1 only the
first step sees the pulse and the second step is source-free.
The option sweep_type selects "AAH" (default) or "CBC".
"""

# The gold 0.03623207187604 is a regression baseline from host AAH sweeps, not an independent
# reference. The inner solves converge to 1e-10, below the 1e-8 limit of the check.

import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank
size = comm.size

_mpi_ops = {"sum": MPI.SUM, "max": MPI.MAX, "min": MPI.MIN, "bor": MPI.BOR}


def MPIAllReduce(value, op="sum"):
    return comm.allreduce(value, op=_mpi_ops[op])


def MPIBarrier():
    comm.Barrier()


sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.math import AngularFluxTimeFunction
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver


if __name__ == "__main__":
    num_procs = 4
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} but got {size}.")

    nodes = [i / 4 for i in range(5)]
    meshgen = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes])
    grid = meshgen.Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.0, 1.0)

    quad = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=0)

    def xmax_inflow(group, angle, time):
        omega = quad.omegas[angle]
        return 0.20 if omega.x < 0.0 and time <= 0.1 else 0.0

    def ymax_inflow(group, angle, time):
        omega = quad.omegas[angle]
        return 0.15 if omega.y < 0.0 and time <= 0.1 else 0.0

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        time_dependent=True,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": quad,
                "inner_linear_method": "petsc_richardson",
                "l_abs_tol": 1.0e-10,
                "l_max_its": 300,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {
                "name": "xmax",
                "type": "arbitrary",
                "time_function": AngularFluxTimeFunction(xmax_inflow),
            },
            {"name": "ymin", "type": "reflecting"},
            {
                "name": "ymax",
                "type": "arbitrary",
                "time_function": AngularFluxTimeFunction(ymax_inflow),
            },
            {"name": "zmin", "type": "vacuum"},
            {"name": "zmax", "type": "vacuum"},
        ],
        options={
            "save_angular_flux": True,
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
        sweep_type=globals().get("sweep_type", "AAH"),
    )

    solver = TransientSolver(problem=problem, dt=0.1, theta=1.0, initial_state="zero")
    solver.Initialize()
    solver.SetTimeStep(0.1)
    solver.Advance()
    solver.Advance()

    phi = list(problem.GetPhiNewLocal())
    max_phi = MPIAllReduce(max([abs(v) for v in phi] + [0.0]), "max")

    if rank == 0:
        print(f"TD_ADJACENT_REFLECTING_ARBITRARY_3D_MAX_PHI {max_phi:.12e}")
