#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
transport_2d_cyl_unstructured_void.py: RZ void on a triangle mesh enclosed by isotropic boundaries.

The cross section is zero. The incoming angular flux on rmax, zmin, and zmax is isotropic with
value X, and rmin is the symmetry axis at r = 0. The exact solution is psi = X in every direction,
thus the scalar flux is phi = X everywhere (the quadrature weights sum to one). The discrete
equations have the same exact solution. Some triangles touch the axis with one edge and have no
other inflow face for the zero-weight final direction of a polar level. In such a void cell the
cell matrix of that direction is singular, thus the sweep must not solve for it.
The saved angular flux, which includes the zero-weight starting and final directions, must also
equal X in every direction.
Expected: PHI_MIN = PHI_MAX = 2.5, PSI_MAX_DEV = 0, and every flux moment and angular-flux value
is finite.
The option sweep_type selects "AAH" (default) or "CBC".
"""

import math
import os
import sys

import numpy as np

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import FromFileMeshGenerator
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLCProductQuadrature2DRZ
    from pyopensn.solver import DiscreteOrdinatesCurvilinearProblem, SteadyStateSourceSolver
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume

if __name__ == "__main__":
    boundary_flux = 2.5
    meshgen = FromFileMeshGenerator(
        filename="../../../../assets/mesh/rz_rect_unstructured.msh",
        coord_sys="cylindrical",
    )
    grid = meshgen.Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(0.0, 0.0)

    quad = GLCProductQuadrature2DRZ(n_polar=4, n_azimuthal=8, scattering_order=0)
    problem = DiscreteOrdinatesCurvilinearProblem(
        mesh=grid,
        sweep_type=globals().get("sweep_type", "AAH"),
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": quad,
                "angle_aggregation_type": "single",
                "inner_linear_method": "petsc_richardson",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 20,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        options={"save_angular_flux": True},
        boundary_conditions=[{"name": "rmin", "type": "reflecting"}]
        + [
            {"name": name, "type": "isotropic", "group_strength": [boundary_flux]}
            for name in ("rmax", "zmin", "zmax")
        ],
    )

    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    local_nonfinite = sum(1 for value in problem.GetPhiNewLocal() if not math.isfinite(value))
    nonfinite = MPI.COMM_WORLD.allreduce(local_nonfinite, op=MPI.SUM)

    # Count the non-finite angular-flux values on all ranks. A maximum across ranks can hide a NaN,
    # so the count is a sum. Then find the largest deviation of the angular flux from X over all
    # nodes and directions.
    psi_local = problem.GetPsi()
    local_nonfinite_psi = sum(int(np.count_nonzero(~np.isfinite(psi))) for psi in psi_local)
    nonfinite_psi = MPI.COMM_WORLD.allreduce(local_nonfinite_psi, op=MPI.SUM)
    local_psi_dev = max(float(np.max(np.abs(psi - boundary_flux))) for psi in psi_local)
    psi_dev = MPI.COMM_WORLD.allreduce(local_psi_dev, op=MPI.MAX)

    everywhere = RPPLogicalVolume(infx=True, infy=True, infz=True)
    values = {}
    for op in ("min", "max"):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType(op)
        ffi.SetLogicalVolume(everywhere)
        ffi.AddFieldFunction(problem.GetScalarFluxFieldFunction()[0])
        ffi.Execute()
        values[op] = ffi.GetValue()

    if rank == 0:
        print(f"NONFINITE_PHI={nonfinite}")
        print(f"PHI_MIN={values['min']:.12e}")
        print(f"PHI_MAX={values['max']:.12e}")
        print(f"NONFINITE_PSI={nonfinite_psi}")
        print(f"PSI_MAX_DEV={psi_dev:.6e}")
