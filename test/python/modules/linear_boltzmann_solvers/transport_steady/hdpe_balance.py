#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Infinite 172-group problem

# The unit source in a 10 cm cube produces 1000 particles/s. Reflection gives equal inflow and
# outflow (12365.98 each) and absorption of 1000 particles/s, as in the gold. The 1e-06 limit
# allows for iteration and roundoff errors.

import os
import sys
import math

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.source import VolumetricSource
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver

if __name__ == "__main__":

    # Create Mesh
    nodes = []
    N = 2
    L = 10
    xmin = -L / 2
    dx = L / N
    for i in range(N + 1):
        nodes.append(xmin + i * dx)
    meshgen = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes])
    grid = meshgen.Execute()

    # Set block IDs
    grid.SetUniformBlockID(0)

    num_groups = 172

    # Add cross sections to materials
    xs_hdpe = MultiGroupXS()
    xs_hdpe.LoadFromOpenMC("../../../../assets/xs/HDPE.h5", "set1", 294.0)

    strength = [0.0 for _ in range(num_groups)]
    strength[0] = 1.0
    mg_src = VolumetricSource(block_ids=[0], group_strength=strength)

    # Angular Quadrature
    pquad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8, scattering_order=0)

    # LBS block option
    phys = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": (0, num_groups - 1),
                "angular_quadrature": pquad,
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-9,
                "l_max_its": 300,
                "gmres_restart_interval": 30,
            },
        ],
        xs_map=[
            {"block_ids": [0], "xs": xs_hdpe},
        ],
        volumetric_sources=[mg_src],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
            {"name": "ymax", "type": "reflecting"},
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
        ],
        options={
            "save_angular_flux": True,
        },
        sweep_type=globals().get("sweep_type", "AAH"),
    )

    # Initialize and execute solver
    ss_solver = SteadyStateSourceSolver(problem=phys, compute_balance=True)
    ss_solver.Initialize()
    ss_solver.Execute()

    balance = ss_solver.ComputeBalanceTable()
    if rank == 0:
        print(f"Absorption={balance['absorption_rate']:.6e}")
        print(f"Production={balance['production_rate']:.6e}")
        print(f"InFlow={balance['inflow_rate']:.6e}")
        print(f"OutFlow={balance['outflow_rate']:.6e}")
