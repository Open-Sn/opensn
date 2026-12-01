#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""
2D one-group k-eigenvalue problems with coarse SCDSA on nonconvex logical-volume overlays.

Both meshes have 4 x 9 square cells and vacuum boundaries. The cross sections have no scattering
(sigma_t = 1/cm, nu sigma_f = 0.7/cm). Single-cell logical volumes hold some cells, and one
Boolean logical volume holds the others, which are face connected. The input argument case selects
one of two problems:

on_face: cells of side 0.25 cm and 2 x 8 directions. Three pairs of adjacent cells are single-cell
regions: those centered at (0.5, 0) and (1.5, 0), (-1.5, 4) and (-0.5, 4), and (0.5, -4) and
(-0.5, -4), in units of the cell side. Their centroids sum to zero, so the centroid of the
remaining region is (0, 0). That is also the centroid of its coarse face with normal +x toward the
cell at (0.5, 0). Each single cell has a neighbor of its own size, so none is merged as a sliver,
and the regions are thinner than 3 mean free paths, so none is split. The half transmissibility of
that face has no distance to divide by, so the interface coupling is the neighbor's half.

overshoot: cells of side 1 cm and 4 directions, with single cells centered at (0.5, 0), (0.5, 3),
(-0.5, -1) and (-0.5, -2). After the sliver merge and the split of the remaining region, which is
4 x 9 mean free paths, there are 8 coarse cells, all next to vacuum. On these coarse cells the
correction overshoots the first harmonic in y by more than a factor of two, and coarse SCDSA alone
diverges. Anderson mixing of depth 5 removes that mode and converges.

The reference is the converged unaccelerated power iteration on the same discretization. Coarse
SCDSA and Anderson mixing change only the iterative path, so the eigenvalue must agree with the
reference to within the eigenvalue tolerances of the two solves (1e-10 each). The acceptance
tolerance is 1e-8.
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
    from pyopensn.solver import CoarseSCDSAAcceleration


if __name__ == "__main__":

    case = globals().get("case", "on_face")
    if case == "on_face":
        side, n_azimuthal, anderson_depth = 0.25, 8, 0
        single_cells = [(0.5, 0.0), (1.5, 0.0), (-1.5, 4.0), (-0.5, 4.0), (0.5, -4.0),
                        (-0.5, -4.0)]
    elif case == "overshoot":
        side, n_azimuthal, anderson_depth = 1.0, 4, 5
        single_cells = [(0.5, 0.0), (0.5, 3.0), (-0.5, -1.0), (-0.5, -2.0)]
    else:
        raise ValueError(f"Unknown case {case}")

    k_tolerance = 1.0e-10
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")

    x_nodes = [side * (i - 2) for i in range(5)]
    y_nodes = [side * (j - 4.5) for j in range(10)]

    def make_problem(method, max_its):
        grid = OrthogonalMeshGenerator(node_sets=[x_nodes, y_nodes]).Execute()
        grid.SetUniformBlockID(0)
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[
                {
                    "groups_from_to": (0, 0),
                    "angular_quadrature": GLCProductQuadrature2DXY(
                        n_polar=2, n_azimuthal=n_azimuthal, scattering_order=0
                    ),
                    "inner_linear_method": method,
                    "l_max_its": max_its,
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
            xmin=side * x - half, xmax=side * x + half, ymin=side * y - half,
            ymax=side * y + half, infz=True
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
        problem=make_problem("petsc_gmres", 50), max_iters=2000, k_tol=k_tolerance
    )
    pi_solver.Initialize()
    pi_solver.Execute()
    pi_k = pi_solver.GetEigenvalue()

    problem = make_problem("classic_richardson", 1)
    accel = CoarseSCDSAAcceleration(problem=problem, coarse_mesh=overlay())
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=accel, max_iters=500, k_tol=k_tolerance,
        anderson_depth=anderson_depth
    )
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()

    if rank == 0:
        print(f"Python PI k-eigenvalue: {pi_k:.10f}")
        print(f"Python CSCDSA k-eigenvalue: {k:.10f}")
        print(f"Python CSCDSA-PI k-difference: {abs(k - pi_k):.3e}")
        print(f"Python CSCDSA converged: {int(solver.IsConverged())}")
        print(f"Python CSCDSA skipped corrections: {accel.GetNumSkippedCorrections()}")
        print(f"Python CSCDSA coarse cells: {accel.GetNumCoarseCells()}")
        print(f"Python CSCDSA updates: {solver.GetNumPowerIterations()}")
