#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D one-group k-eigenvalue problem whose CMFD coarse problem is never certified.

An 8 x 8 checkerboard of fissile, scattering (c = 0.99) and purely absorbing squares, 16 mean free
paths wide, is meshed with one linear discontinuous cell per square. On such thick cells the
discrete flux and partial currents of the absorbing squares are negative, also at convergence,
and with one CMFD coarse cell per square the coarse operator is not an M-matrix, so the coarse
problem is not certified to have a positive fundamental mode.

CMFD must skip every correction, so the power iteration runs unaccelerated. Converging at about
0.99 per update, it must reach max_iters = 1000 without converging, keep a positive, finite k, and
return normally instead of raising an error. keigenvalue_transport_1d_1g_pi_breakdown.py covers an
update whose k is not valid.
"""

import math
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (CMFDAcceleration, DiscreteOrdinatesProblem,
                             PowerIterationKEigenSolver)
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    width = 16.0
    num_squares = 8
    length = num_squares * width
    nodes = [width * i for i in range(num_squares + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetBlockIDFromFunction(lambda p, old: (int(p.x // width) + 2 * int(p.y // width)) % 3)

    fissile = MultiGroupXS()
    fissile.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")
    scatterer = MultiGroupXS()
    scatterer.CreateSimpleOneGroup(sigma_t=1.0, c=0.99)
    absorber = MultiGroupXS()
    absorber.CreateSimpleOneGroup(sigma_t=1.0, c=0.0)

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DXY(
                    n_polar=2, n_azimuthal=16, scattering_order=0
                ),
                "inner_linear_method": "classic_richardson",
                "l_max_its": 1,
            }
        ],
        xs_map=[
            {"block_ids": [0], "xs": fissile},
            {"block_ids": [1], "xs": scatterer},
            {"block_ids": [2], "xs": absorber},
        ],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
        ],
        options={
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )
    cmfd = CMFDAcceleration(
        problem=problem,
        coarse_mesh={"type": "cartesian", "x_edges": nodes, "y_edges": nodes},
    )
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=cmfd, max_iters=1000, k_tol=1.0e-10
    )
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()
    if rank == 0:
        print(f"Python CMFD converged: {int(solver.IsConverged())}")
        print(f"Python CMFD k valid: {int(math.isfinite(k) and k > 0.0)}")
        print(f"Python CMFD iterations: {solver.GetNumPowerIterations()}")
        print(f"Python CMFD applied corrections: {cmfd.GetNumAppliedCorrections()}")
        print(f"Python CMFD skipped corrections: {cmfd.GetNumSkippedCorrections()}")
