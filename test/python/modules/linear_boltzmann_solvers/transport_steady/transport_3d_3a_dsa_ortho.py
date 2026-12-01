#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
3D LinearBSolver test of a block of graphite with an air cavity. DSA and TG
SDM: PWLD
Test: WGS groups [0-62] Iteration    54 Residual 7.92062e-07 CONVERGED
and   WGS groups [63-167] Iteration    63 Residual 8.1975e-07 CONVERGED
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
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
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
    L = 100.0
    xmin = -L / 2
    dx = L / N
    for i in range(N + 1):
        nodes.append(xmin + i * dx)
    znodes = [0.0, 10.0, 20.0, 30.0, 40.0]
    meshgen = OrthogonalMeshGenerator(
        node_sets=[nodes, nodes, znodes],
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

    # Cross sections
    num_groups = 168
    xs_graphite = MultiGroupXS()
    xs_graphite.LoadFromOpenSn("../../../../assets/xs/xs_graphite_pure.xs")
    xs_air = MultiGroupXS()
    xs_air.LoadFromOpenSn("../../../../assets/xs/xs_air50RH.xs")

    # Source
    strength = [0.0 for _ in range(num_groups)]
    strength[0] = 1.0
    mg_src0 = VolumetricSource(block_ids=[0], group_strength=strength)
    strength[0] = 0.0
    mg_src1 = VolumetricSource(block_ids=[1], group_strength=strength)

    # Setup Physics
    pquad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8, scattering_order=1)

    # Optional DSA boundary closure and MIP penalty length, applied to WGDSA and TGDSA
    # (defaults "marshak" and "face_side")
    dsa_options = {}
    for name in ("boundary_closure", "h_perp_convention"):
        if name in globals():
            dsa_options["wgdsa_" + name] = globals()[name]
            dsa_options["tgdsa_" + name] = globals()[name]
    # Optional WGDSA energy coupling (default False)
    if "energy_coupling" in globals():
        dsa_options["wgdsa_energy_coupling"] = energy_coupling
    # Optional within-group iteration limit (default 1000)
    wgs_max_its = globals().get("wgs_max_its", 1000)

    # The default partition has rank-level sweep cycles, which are broken by lagging fluxes. The
    # lagged set depends on how directions are grouped into angle sets, so the iteration history
    # checked by this test (not the converged solution) depends on the angle aggregation.
    phys = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": [0, 62],
                "angular_quadrature": pquad,
                "angle_aggregation_type": "polar",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-6,
                "l_max_its": wgs_max_its,
                "gmres_restart_interval": 30,
                "apply_wgdsa": True,
                "wgdsa_l_abs_tol": 1.0e-2,
                **dsa_options,
            },
            {
                "groups_from_to": [63, num_groups - 1],
                "angular_quadrature": pquad,
                "angle_aggregation_type": "polar",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-6,
                "l_max_its": wgs_max_its,
                "gmres_restart_interval": 30,
                "apply_wgdsa": True,
                "apply_tgdsa": True,
                "wgdsa_l_abs_tol": 1.0e-2,
                **dsa_options,
            },
        ],
        xs_map=[
            {"block_ids": [0], "xs": xs_graphite},
            {"block_ids": [1], "xs": xs_air},
        ],
        volumetric_sources=[mg_src0, mg_src1],
        options={
            "max_ags_iterations": 1,
        },
    )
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
