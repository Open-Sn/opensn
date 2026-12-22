#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D mixed time-dependent boundary-condition test.

Uses one boundary of each type on a small orthogonal mesh:
  xmin: reflecting
  xmax: time-dependent isotropic
  ymin: time-dependent arbitrary
  ymax: vacuum

The pulse is active for t <= 0.1. Boundary conditions are evaluated at
t^{n+theta}, which is t^{n+1} for backward Euler, so with dt = 0.1 only the
first step sees the pulse and the second step is source-free.
The option sweep_type selects "AAH" (default) or "CBC".
"""

# The gold 0.07427060471192 is a regression baseline from host AAH sweeps, not an independent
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
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver


if __name__ == "__main__":
    num_procs = 4
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} but got {size}.")

    nodes_x = [i / 8 for i in range(9)]
    nodes_y = [i / 8 for i in range(9)]
    meshgen = OrthogonalMeshGenerator(node_sets=[nodes_x, nodes_y])
    grid = meshgen.Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.0, 1.0)

    quad = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=8, scattering_order=0)

    def ymin_inflow(group, angle, time):
        omega = quad.omegas[angle]
        return 0.25 if omega.y > 0.0 and time <= 0.1 else 0.0

    arbitrary_bc = AngularFluxTimeFunction(ymin_inflow)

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
                "type": "isotropic",
                "group_strength": [0.5],
                "start_time": 0.0,
                "end_time": 0.1,
            },
            {"name": "ymin", "type": "arbitrary", "time_function": arbitrary_bc},
            {"name": "ymax", "type": "vacuum"},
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
        print(f"TD_MIXED_2D_MAX_PHI {max_phi:.12e}")
