#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
8-rank 3D 2G extruded-unstructured benchmark with CMFD on a Cartesian overlay.

The triangle mesh covers [-1, 1] x [-1, 1] and is extruded to z = 14 in 12 layers. Fuel fills
z < 10 and water the rest, with reflecting boundaries on every side.

The coarse cells are boxes of 0.25 cm in x and y, one per transport layer in z, so the coarse
mesh depends only on the geometry, not on the partition of the mesh. The fine triangles cross the
box faces, and each belongs to the box that contains its centroid. A box whose triangles form two
face-connected groups gives two coarse cells. Two boxes in each layer do, so the 8232 fine cells
form 792 coarse cells.

CMFD takes 80 sweeps with AAH and with CBC sweeps. The bound of 100 leaves room for the
partition, which still changes the sweep order, and the build stack.
"""

import os
import sys

if "opensn_console" not in globals():
    from mpi4py import MPI
    size = MPI.COMM_WORLD.size
    rank = MPI.COMM_WORLD.rank
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
    from pyopensn.solver import CMFDAcceleration
    from pyopensn.logvol import RPPLogicalVolume

if __name__ == "__main__":

    num_procs = 8
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} but got {size}.")

    base_mesh = "triangle_mesh2x2_cuts.obj"
    n_layers = 12
    n_polar = 6
    n_azimuthal = 12
    wgs_atol = 1.0e-8
    wgs_maxits = 100
    cmfd_verbose = bool(globals().get("cmfd_verbose", False))

    zmax = 14.0
    meshgen = ExtruderMeshGenerator(
        inputs=[
            FromFileMeshGenerator(
                filename=f"../../../../assets/mesh/{base_mesh}",
            )
        ],
        layers=[
            {"z": zmax, "n": n_layers},
        ],
        partitioner=KBAGraphPartitioner(
            nx=2,
            ny=2,
            nz=2,
            xcuts=[0.0],
            ycuts=[0.0],
            zcuts=[0.5 * zmax],
        ),
    )
    grid = meshgen.Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    fuel = RPPLogicalVolume(infx=True, infy=True, zmin=-1000.0, zmax=10.0)
    grid.SetBlockIDFromLogicalVolume(fuel, 1, True)

    xss = {}
    xss["0"] = MultiGroupXS()
    xss["0"].LoadFromOpenSn("../../../../assets/xs/xs_water_g2.xs")
    xss["1"] = MultiGroupXS()
    xss["1"].LoadFromOpenSn("../../../../assets/xs/xs_fuel_g2.xs")
    num_groups = xss["0"].num_groups

    phys = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": [0, num_groups - 1],
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=n_polar, n_azimuthal=n_azimuthal, scattering_order=1
                ),
                "angle_aggregation_type": "single",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": wgs_atol,
                "l_max_its": wgs_maxits,
                "gmres_restart_interval": 30,
            },
        ],
        xs_map=[
            {"block_ids": [0], "xs": xss["0"]},
            {"block_ids": [1], "xs": xss["1"]},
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
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
        sweep_type=globals().get("sweep_type", "AAH"),
    )

    k_tolerance = 1.0e-7

    cmfd = CMFDAcceleration(
        problem=phys,
        coarse_mesh={
            "type": "cartesian",
            "x_edges": [-1.0 + 0.25 * i for i in range(9)],
            "y_edges": [-1.0 + 0.25 * i for i in range(9)],
            "z_edges": [zmax * i / n_layers for i in range(n_layers + 1)],
        },
        verbose=cmfd_verbose,
    )
    k_solver = PowerIterationKEigenSolver(
        problem=phys,
        acceleration=cmfd,
        max_iters=400,
        k_tol=k_tolerance,
    )
    k_solver.Initialize()
    k_solver.Execute()

    k = k_solver.GetEigenvalue()
    sweeps = k_solver.GetNumSweeps()
    if rank == 0:
        print(f"Python k-eigenvalue: {k}")
        print(f"Python converged: {int(k_solver.IsConverged())}")
        print(f"Python CMFD skipped corrections: {cmfd.GetNumSkippedCorrections()}")
        print(f"Python sweeps: {sweeps}")

    expected_k = 1.0441134
    if abs(k - expected_k) > 5.0e-5:
        raise RuntimeError(f"Expected k near {expected_k}, got {k}")
    if sweeps > 100:
        raise RuntimeError(
            f"Expected CMFD benchmark to use no more than 100 sweeps, got {sweeps}"
        )
