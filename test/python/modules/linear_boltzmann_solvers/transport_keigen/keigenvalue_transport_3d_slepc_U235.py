#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
3D 172G k-eigenvalue test of the SLEPc Krylov-Schur solver with the OpenMC MGXS library.

The homogeneous fully reflecting problem has a spatially constant solution, so k is the
infinite-medium eigenvalue of the cross sections: the dominant eigenvalue of
inv(diag(total) - S0) chi nu-fission^T, 2.2800194, with S0 the P0 scattering matrix of
u235_172g.h5 and the groups without a total cross section left out. The power iteration and
nonlinear solvers in keigenvalue_transport_3d_openmcxs_U235.py give 2.2800213.
"""

import os
import sys

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.solver import DiscreteOrdinatesProblem, SLEPcKEigenSolver

if __name__ == "__main__":

    num_procs = 4
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} but got {size}.")

    # Mesh setup
    Nx = 5
    Lx = 2.0
    xmin = 0.0
    dx = Lx / Nx
    xmesh = [xmin + k * dx for k in range(Nx + 1)]

    Ny = 5
    Ly = 2.0
    ymin = 0.0
    dy = Ly / Ny
    ymesh = [ymin + k * dy for k in range(Ny + 1)]

    Nz = 5
    Lz = 2.0
    zmin = 0.0
    dz = Lz / Nz
    zmesh = [zmin + k * dz for k in range(Nz + 1)]

    meshgen = OrthogonalMeshGenerator(node_sets=[xmesh, ymesh, zmesh])
    grid = meshgen.Execute()
    grid.SetUniformBlockID(0)

    # Load cross section data using the OpenMC MGXS library
    num_groups = 172
    xs_u235 = MultiGroupXS()
    xs_u235.LoadFromOpenMC("../../../../assets/xs/u235_172g.h5", "u235", 294.0)

    # Solver Setup
    phys = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": (0, num_groups - 1),
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=2,
                    n_azimuthal=4,
                    scattering_order=1
                ),
            },
        ],
        xs_map=[
            {"block_ids": [0], "xs": xs_u235},
        ],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
            {"name": "ymax", "type": "reflecting"},
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
        ],
        options={
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": True,
        }
    )
    k_solver = SLEPcKEigenSolver(
        problem=phys,
        max_iters=100,
        eigen_tol=1.0e-8,
    )
    k_solver.Initialize()
    k_solver.Execute()

    k = k_solver.GetEigenvalue()
    if rank == 0:
        print(f"Python k-eigenvalue: {k}")
