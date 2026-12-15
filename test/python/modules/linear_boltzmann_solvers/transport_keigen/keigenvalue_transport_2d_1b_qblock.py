#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D 2G KEigenvalue::Solver test using NonLinearK
Test: Final k-eigenvalue: 0.5969127
The option sweep_type selects "AAH" (default) or "CBC".
"""

# The gold of 0.5969127 is an earlier OpenSn result, not an independent reference. Power iteration
# (keigenvalue_transport_2d_1a_qblock.py) has the same gold. The 1e-07 absolute limit allows for
# iteration and rounding error.

import os
import sys
import math

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.solver import DiscreteOrdinatesProblem, NonLinearKEigenSolver

if __name__ == "__main__":

    with open("utils/qblock_mesh.py") as f:
        exec(f.read(), globals())
    with open("utils/qblock_materials.py") as f:
        exec(f.read(), globals())

    # Setup Physics
    pquad = GLCProductQuadrature2DXY(n_polar=8, n_azimuthal=16, scattering_order=2)

    phys = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": (0, num_groups - 1),
                "angular_quadrature": pquad,
            },
        ],
        xs_map=xs_map,
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
        ],
        options={
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": True,
        },
        sweep_type=globals().get("sweep_type", "AAH"),
    )
    k_solver = NonLinearKEigenSolver(problem=phys)
    k_solver.Initialize()
    k_solver.Execute()
