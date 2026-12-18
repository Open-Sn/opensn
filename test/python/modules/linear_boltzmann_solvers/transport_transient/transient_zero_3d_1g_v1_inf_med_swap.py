#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# 1-group, infinite-medium, transient in a 3.2 cm cube (all reflecting).
# The cube is a pure absorber with sigma_t = 1.0 cm^-1, sigma_s = 0, v = 1.0 cm/s
# and a constant total Q_tot = 122.58 particles/s.
# At t = 0.5 s, cross sections are swapped to sigma_t = 2.0 cm^-1.
# V = 3.2^3 cm^3, so volumetric Q = Q_tot / V ~= 3.7408 cm^-3 s^-1.
#
# Backward Euler applies sigma_t=1 for ten steps through t=0.5 and sigma_t=2 for
# the ten remaining steps. Its independent scalar recurrence gives phi(1s)=1.706130.

# The backward Euler value of 1.706130 agrees with the gold to six decimal places. The 1e-06 limit
# covers rounding and iteration error.

import os
import sys

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import FromFileMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.source import VolumetricSource
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume

if __name__ == "__main__":

    meshgen = FromFileMeshGenerator(filename="../../../../assets/mesh/cube3.2.msh")
    grid = meshgen.Execute()
    grid.SetUniformBlockID(0)
    grid.SetOrthogonalBoundaries()

    num_groups = 1
    xs_diag = MultiGroupXS()
    xs_diag.CreateSimpleOneGroup(1.0, 0.0, 1.0)
    xs_diag_swap = MultiGroupXS()
    xs_diag_swap.CreateSimpleOneGroup(2.0, 0.0, 1.0)

    strength = [0.0 for _ in range(num_groups)]
    strength[0] = 122.58 / (3.2 * 3.2 * 3.2)
    mg_src = VolumetricSource(block_ids=[0],
                              group_strength=strength,
                              start_time=0.0,
                              end_time=1.0)

    pquad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=16, scattering_order=0)

    gs0 = [0, num_groups - 1]
    phys = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        time_dependent=True,
        groupsets=[
            {
                "groups_from_to": gs0,
                "angular_quadrature": pquad,
                "angle_aggregation_type": "single",
                "inner_linear_method": "petsc_richardson",
                "l_abs_tol": 1.0e-10,
                "l_max_its": 500,
            },
        ],
        xs_map=[
            {"block_ids": [0], "xs": xs_diag},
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
        options={"save_angular_flux": True},
        sweep_type=globals().get("sweep_type", "AAH"),
    )

    solver = TransientSolver(problem=phys, verbose=False, initial_state="zero")
    solver.Initialize()

    dt = 0.05
    theta = 1.0
    step = 0
    stop = 0
    stop_time = 1.0
    swap_time = 0.5
    current_time = 0.0
    swapped = False
    solver.SetTheta(theta)

    while current_time < stop_time:
        target_time = min(current_time + dt, stop_time)
        step_dt = target_time - current_time
        solver.SetTimeStep(step_dt)

        if rank == 0:
            print("")
            print(
                f"*************** Time step #{step:d}  t = {target_time:.6f} "
                f"(from {current_time:.6f}, dt = {step_dt:.6f}, theta = {theta:.3f}) "
                f"***************"
            )

        solver.Advance()

        if (not swapped) and target_time >= swap_time - 1.0e-12:
            phys.SetXSMap(xs_map=[{"block_ids": [0], "xs": xs_diag_swap}])
            swapped = True

        current_time = target_time
        step = step + 1

    fflist = phys.GetScalarFluxFieldFunction()
    monitor_volume = RPPLogicalVolume(infx=True, infy=True, infz=True)
    field_interp = FieldFunctionInterpolationVolume()
    field_interp.SetOperationType("max")
    field_interp.SetLogicalVolume(monitor_volume)
    field_interp.AddFieldFunction(fflist[0])
    field_interp.Execute()
    flux_max = field_interp.GetValue()

    if rank == 0:
        print(f"Max phi(1s) = {flux_max:.6f}")
