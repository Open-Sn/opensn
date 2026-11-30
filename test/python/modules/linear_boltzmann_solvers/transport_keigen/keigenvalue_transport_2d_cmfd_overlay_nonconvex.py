#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D one-group k-eigenvalue problem with CMFD on a nonconvex logical-volume overlay.

The mesh has 4 x 9 square cells of side 1 cm, with centroids at x = -1.5, -0.5, 0.5, 1.5 cm and
y = -4, -3, ..., 4 cm, and vacuum boundaries. Four single-cell logical volumes hold the cells
centered at (0.5, 0), (0.5, 3), (-0.5, -1) and (-0.5, -2). One Boolean logical volume holds the
other 32 cells, which are face connected. Its centroid is (0, 0), which is also the centroid of
its coarse face with normal +x toward the cell at (0.5, 0). The half transmissibility of that face
has no distance to divide by, so the interface coupling is the neighbor's half.

The reference is the converged unaccelerated power iteration on the same discretization. CMFD
changes only the iterative path, so its eigenvalue must agree with the reference to within the
eigenvalue tolerances of the two solves.
"""

import os
import sys

if "opensn_console" not in globals():
    from mpi4py import MPI
    size = MPI.COMM_WORLD.size
    rank = MPI.COMM_WORLD.rank
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.logvol import BooleanLogicalVolume, RPPLogicalVolume
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLCProductQuadrature2DXY
    from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
    from pyopensn.solver import CMFDAcceleration


if __name__ == "__main__":

    side = 1.0
    k_tolerance = 1.0e-10
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")

    x_nodes = [side * (i - 2) for i in range(5)]
    y_nodes = [side * (j - 4.5) for j in range(10)]
    single_cells = [(0.5, 0.0), (0.5, 3.0), (-0.5, -1.0), (-0.5, -2.0)]

    def make_problem():
        grid = OrthogonalMeshGenerator(node_sets=[x_nodes, y_nodes]).Execute()
        grid.SetUniformBlockID(0)
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[
                {
                    "groups_from_to": (0, 0),
                    "angular_quadrature": GLCProductQuadrature2DXY(
                        n_polar=2, n_azimuthal=4, scattering_order=0
                    ),
                    "inner_linear_method": "petsc_gmres",
                    "l_max_its": 50,
                    "l_abs_tol": 1.0e-12,
                }
            ],
            xs_map=[{"block_ids": [0], "xs": xs}],
            options={
                "use_precursors": False,
                "verbose_inner_iterations": False,
                "verbose_outer_iterations": False,
            },
        )

    def cell_box(x, y):
        half = 0.5 * side
        return RPPLogicalVolume(
            xmin=x - half, xmax=x + half, ymin=y - half, ymax=y + half, infz=True
        )

    def overlay():
        domain = RPPLogicalVolume(
            xmin=x_nodes[0], xmax=x_nodes[-1], ymin=y_nodes[0], ymax=y_nodes[-1], infz=True
        )
        rest = BooleanLogicalVolume(
            parts=[{"op": True, "lv": domain}]
            + [{"op": False, "lv": cell_box(x, y)} for x, y in single_cells]
        )
        return {
            "type": "logical_volumes",
            "volumes": [cell_box(x, y) for x, y in single_cells] + [rest],
        }

    pi_solver = PowerIterationKEigenSolver(
        problem=make_problem(), max_iters=2000, k_tol=k_tolerance
    )
    pi_solver.Initialize()
    pi_solver.Execute()
    pi_k = pi_solver.GetEigenvalue()

    problem = make_problem()
    cmfd = CMFDAcceleration(problem=problem, coarse_mesh=overlay())
    cmfd_solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=cmfd, max_iters=500, k_tol=k_tolerance
    )
    cmfd_solver.Initialize()
    cmfd_solver.Execute()
    cmfd_k = cmfd_solver.GetEigenvalue()

    if rank == 0:
        print(f"Python PI k-eigenvalue: {pi_k:.10f}")
        print(f"Python CMFD k-eigenvalue: {cmfd_k:.10f}")
        print(f"Python CMFD-PI k-difference: {abs(cmfd_k - pi_k):.3e}")
        print(f"Python CMFD converged: {int(cmfd_solver.IsConverged())}")
        print(f"Python CMFD skipped corrections: {cmfd.GetNumSkippedCorrections()}")
        print(f"Python CMFD coarse cells: {cmfd.GetNumCoarseCells()}")
