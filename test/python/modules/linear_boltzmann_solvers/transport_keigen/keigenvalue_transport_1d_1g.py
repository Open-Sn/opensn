#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
1D 1G keigenvalue test using power iteration
The problem sets use_precursors=False, so it computes the prompt eigenvalue k_p.
Test: Final k-eigenvalue: 0.9945456
The option sweep_type selects "AAH" (default) or "CBC".
"""

# The discrete S32 reference in keigenvalue_transport_1d_1g_cmfd.py gives k = 0.9945456, within
# 1e-5 of the 0.99454 gold.

import os
import sys

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.solver import DiscreteOrdinatesProblem, NonLinearKEigenSolver

if __name__ == "__main__":

    # Mesh variables
    L = 100.0      # Domain length
    n_cells = 50   # Number of cells
    dx = L / n_cells
    nodes = [i * dx for i in range(n_cells + 1)]
    meshgen = OrthogonalMeshGenerator(node_sets=[nodes])
    grid = meshgen.Execute()
    grid.SetUniformBlockID(0)

    # Load cross-section data for a 1-group fissile material
    num_groups = 1
    xs_simple_fissile = MultiGroupXS()
    xs_simple_fissile.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")

    # Angle information
    n_angles = 32  # Number of discrete angles
    scat_order = 0  # Scattering order

    # k-eigenvalue iteration parameters
    kes_max_iterations = 5000
    kes_tolerance = 1e-8

    # Create and configure the discrete ordinates solver
    phys = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": (0, num_groups - 1),
                "angular_quadrature": GLProductQuadrature1DSlab(
                    n_polar=n_angles,
                    scattering_order=scat_order
                ),
            }
        ],
        xs_map=[
            {
                "block_ids": [0],
                "xs": xs_simple_fissile,
            }
        ],
        options={
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": True,
        },
        sweep_type=globals().get("sweep_type", "AAH"),
    )
    k_solver = NonLinearKEigenSolver(
        problem=phys,
        nl_max_its=kes_max_iterations,
        nl_abs_tol=kes_tolerance,
    )
    k_solver.Initialize()
    k_solver.Execute()
