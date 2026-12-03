#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D LinearBSolver Same as 4b but with two different quadratures for each groupset. DSA and TG
SDM: PWLD
Test: WGS groups [0-62] Iteration    76 Residual 7.14364e-07 CONVERGED
and   WGS groups [63-167] Iteration   177 Residual 9.73942e-07 CONVERGED
"""

import os
import sys

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLCProductQuadrature2DXY
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume

if __name__ == "__main__":

    num_procs = 4

    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} processors but got {size}.")

    # Setup mesh
    nodes = []
    N = 20
    L = 100
    xmin = -L / 2
    dx = L / N
    for i in range(N + 1):
        nodes.append(xmin + i * dx)
    meshgen = OrthogonalMeshGenerator(
        node_sets=[nodes, nodes],
        partitioner=KBAGraphPartitioner(nx=2, ny=2, nz=1, xcuts=[0.0], ycuts=[0.0]),
    )
    grid = meshgen.Execute()

    # Set block IDs
    grid.SetUniformBlockID(0)

    vol1 = RPPLogicalVolume(
        xmin=-10.0,
        xmax=10.0,
        ymin=-10.0,
        ymax=10.0,
        infz=True,
    )
    grid.SetBlockIDFromLogicalVolume(vol1, 1, True)

    num_groups = 168
    xs_graphite = MultiGroupXS()
    xs_graphite.LoadFromOpenSn("../../../../assets/xs/xs_graphite_pure.xs")
    xs_air = MultiGroupXS()
    xs_air.LoadFromOpenSn("../../../../assets/xs/xs_air50RH.xs")

    strength = [0.0 for _ in range(num_groups)]
    strength[0] = 1.0
    mg_src0 = VolumetricSource(block_ids=[0], group_strength=strength)
    strength[0] = 0.0
    mg_src1 = VolumetricSource(block_ids=[1], group_strength=strength)

    # Setup Physics
    pquad1 = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=8, scattering_order=1)
    pquad2 = GLCProductQuadrature2DXY(n_polar=8, n_azimuthal=8, scattering_order=1)

    phys = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": [0, 62],
                "angular_quadrature": pquad2,
                "angle_aggregation_type": "polar",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-6,
                "l_max_its": 1000,
                "gmres_restart_interval": 30,
                "apply_wgdsa": True,
                "wgdsa_l_abs_tol": 1.0e-2,
            },
            {
                "groups_from_to": [63, num_groups - 1],
                "angular_quadrature": pquad1,
                "angle_aggregation_type": "polar",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-6,
                "l_max_its": 1000,
                "gmres_restart_interval": 30,
                "apply_wgdsa": True,
                "apply_tgdsa": True,
                "wgdsa_l_abs_tol": 1.0e-2,
            },
        ],
        xs_map=[
            {"block_ids": [0], "xs": xs_graphite},
            {"block_ids": [1], "xs": xs_air},
        ],
        volumetric_sources=[mg_src0, mg_src1],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
        ],
        options={
            "max_ags_iterations": 1,
        },
    )

    # Initialize and Execute Solver
    ss_solver = SteadyStateSourceSolver(problem=phys)
    ss_solver.Initialize()
    ss_solver.Execute()

    vol2 = RPPLogicalVolume(infx=True, infy=True, infz=True)
    fflist = phys.GetScalarFluxFieldFunction()

    ffi1 = FieldFunctionInterpolationVolume()
    curffi = ffi1
    curffi.SetOperationType("max")
    curffi.SetLogicalVolume(vol2)
    curffi.SetFieldFunction(fflist[39])
    curffi.Execute()
    maxval = curffi.GetValue()
    if rank == 0:
        print(f"Max-value1={maxval:.5f}")

    curffi = ffi1
    curffi.SetOperationType("max")
    curffi.SetLogicalVolume(vol2)
    curffi.SetFieldFunction(fflist[120])
    curffi.Execute()
    maxval = curffi.GetValue()
    if rank == 0:
        print(f"Max-value2={maxval:.5f}")
