#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
RZ 7-group cylinder with coarse-mesh SCDSA.

A C5G7 UO2 cylinder (r < 7 cm, z < 15 cm) sits in water out to r = 10 cm and z = 20 cm. The axis
is reflecting and the other faces are vacuum. The coarse mesh is a Cartesian overlay in (r, z) of
1 cm by 2 cm cells. OpenSn's RZ cell integrals carry the radial weight r while the coarse mesh
stores Cartesian volumes and face areas, so the coarse operator must weight them by r. Without
that weighting the iteration diverges on this problem.

The reference is the converged unaccelerated power iteration on the same discretization. Coarse
SCDSA changes only the iterative path, so the two eigenvalues must agree to within the tolerances
of the two solves.
"""

import os
import sys

if "opensn_console" not in globals():
    from mpi4py import MPI
    size = MPI.COMM_WORLD.size
    rank = MPI.COMM_WORLD.rank
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature2DRZ
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import CoarseSCDSAAcceleration, DiscreteOrdinatesCurvilinearProblem
    from pyopensn.solver import PowerIterationKEigenSolver
    from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    k_tolerance = 1.0e-10

    xs_water = MultiGroupXS()
    xs_water.LoadFromOpenSn("../../../../assets/xs/c5g7/XS_water.xs")
    xs_uo2 = MultiGroupXS()
    xs_uo2.LoadFromOpenSn("../../../../assets/xs/c5g7/XS_UO2.xs")

    def make_problem():
        r_nodes = [0.5 * i for i in range(21)]
        z_nodes = [1.0 * i for i in range(21)]
        grid = OrthogonalMeshGenerator(
            node_sets=[r_nodes, z_nodes], coord_sys="cylindrical"
        ).Execute()
        grid.SetUniformBlockID(0)
        grid.SetBlockIDFromLogicalVolume(
            RPPLogicalVolume(xmin=0.0, xmax=7.0, ymin=0.0, ymax=15.0, infz=True), 1, True
        )
        return DiscreteOrdinatesCurvilinearProblem(
            mesh=grid,
            num_groups=7,
            groupsets=[
                {
                    "groups_from_to": (0, 6),
                    "angular_quadrature": GLCProductQuadrature2DRZ(
                        n_polar=4, n_azimuthal=8, scattering_order=0
                    ),
                    "angle_aggregation_type": "azimuthal",
                    "inner_linear_method": "classic_richardson",
                    "l_max_its": 1,
                    "l_abs_tol": 1.0e-12,
                }
            ],
            xs_map=[{"block_ids": [0], "xs": xs_water}, {"block_ids": [1], "xs": xs_uo2}],
            boundary_conditions=[
                {"name": "rmin", "type": "reflecting"},
                {"name": "rmax", "type": "vacuum"},
                {"name": "zmin", "type": "vacuum"},
                {"name": "zmax", "type": "vacuum"},
            ],
            options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
        )

    reference = PowerIterationKEigenSolver(
        problem=make_problem(), max_iters=4000, k_tol=k_tolerance
    )
    reference.Initialize()
    reference.Execute()
    k_reference = reference.GetEigenvalue()

    problem = make_problem()
    acceleration = CoarseSCDSAAcceleration(
        problem=problem,
        coarse_mesh={
            "type": "cartesian",
            "x_edges": [1.0 * i for i in range(11)],
            "y_edges": [2.0 * i for i in range(11)],
        },
    )
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=acceleration, max_iters=1000, k_tol=k_tolerance
    )
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()

    if rank == 0:
        print(f"Python PI k-eigenvalue: {k_reference:.10f}")
        print(f"Python PI sweeps: {reference.GetNumSweeps()}")
        print(f"Python coarse SCDSA k-eigenvalue: {k:.10f}")
        print(f"Python coarse SCDSA sweeps: {solver.GetNumSweeps()}")
        print(f"Python coarse SCDSA-PI k-difference: {abs(k - k_reference):.3e}")
        print(f"Python coarse SCDSA converged: {int(solver.IsConverged())}")
        print(f"Python coarse SCDSA skipped corrections: {acceleration.GetNumSkippedCorrections()}")
        # A correction that does not accelerate fails this check even if it converges.
        accelerates = solver.GetNumSweeps() < 0.5 * reference.GetNumSweeps()
        print(f"Python coarse SCDSA accelerates: {int(accelerates)}")
