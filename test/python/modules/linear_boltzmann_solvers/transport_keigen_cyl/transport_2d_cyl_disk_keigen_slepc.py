#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""RZ disk k-eigenvalue with the SLEPc solver (2 ranks).

The disk of transport_2d_cyl_disk_keigen_vacuum_bcs.py, r = 0.2 m and h = 0.1 m, axisymmetric
(rmin reflecting) with vacuum on rmax, zmin, and zmax, on a 50 x 25 mesh. OpenSn does not
support reflection at rmax in RZ, so no RZ problem has the flat flux of an infinite medium.

The SLEPc solver's eigenvalue is checked against the 3D disk solution, K_EIGEN = 0.0900968
(transport_3d_disk_keigen_vacuum_bcs.py), within the same 5e-3 as the power-iteration test.
Power iteration solves the same discrete problem here to a k change of 1e-13. The two solvers
share the RZ transport operator but not the eigenvalue update or the fission production that
gives k, which weights each cell by its curvilinear volume. With the EPS residual at 1e-12 and
the groupset solves at 1e-13, they agree to well below 1e-9 relative.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DRZ
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (
    DiscreteOrdinatesCurvilinearProblem,
    PowerIterationKEigenSolver,
    SLEPcKEigenSolver,
)
from pyopensn.xs import MultiGroupXS


def make_problem():
    r_nodes = [0.2 * i / 50 for i in range(51)]
    z_nodes = [0.1 * i / 25 for i in range(26)]
    grid = OrthogonalMeshGenerator(node_sets=[r_nodes, z_nodes], coord_sys="cylindrical").Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/simple_fissile_1g.xs")
    return DiscreteOrdinatesCurvilinearProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DRZ(
                    n_polar=8, n_azimuthal=8, scattering_order=0
                ),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 500,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "rmin", "type": "reflecting"},
            {"name": "rmax", "type": "vacuum"},
            {"name": "zmin", "type": "vacuum"},
            {"name": "zmax", "type": "vacuum"},
        ],
        options={
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


if __name__ == "__main__":
    slepc = SLEPcKEigenSolver(problem=make_problem(), eigen_tol=1.0e-12, max_iters=200)
    slepc.Initialize()
    slepc.Execute()
    k = slepc.GetEigenvalue()

    power = PowerIterationKEigenSolver(
        problem=make_problem(), k_tol=1.0e-13, fission_source_tol=1.0e-11, max_iters=5000
    )
    power.Initialize()
    power.Execute()
    difference = abs(k - power.GetEigenvalue()) / power.GetEigenvalue()

    if rank == 0:
        print(f"SLEPC_RZ_K_EIGEN {k:.12f}")
        print(f"SLEPC_RZ_CONVERGED {int(slepc.IsConverged())}")
        print(f"SLEPC_RZ_PI_REL_DIFF {difference:.6e}")
