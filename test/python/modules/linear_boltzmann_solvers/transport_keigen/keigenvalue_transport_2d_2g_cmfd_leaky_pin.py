#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D two-group k-eigenvalue problem with CMFD on a single pin cell with vacuum on every side.

A fuel square of six of the eight mesh cells across, 0.945 cm, sits in a 1.26 cm water cell, with
anisotropic scattering (P1 in the fuel, P2 in the water). Almost every neutron leaks, so k is about
0.019, and the thermal flux of the converged solution is far below that of the flat initial guess.
The first CMFD correction therefore lowers the thermal flux many times over. Scaling only the
scalar flux would leave the higher flux moments of the transport iterate unchanged, so that they
dominate the anisotropic scattering source of the next sweep and turn the flux and k negative.
CMFD scales every moment of a coarse cell and group by the same ratio.

CMFD must converge without skipping a correction, to the k of an unaccelerated power iteration with
converged inner solves, and its eigenpair must conserve particles: the fission production over k
equals absorption plus leakage, which the discontinuous discretization satisfies exactly.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (CMFDAcceleration, DiscreteOrdinatesProblem,
                             PowerIterationKEigenSolver)
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    pitch = 1.26
    n_cells = 8
    # The fuel is the central six cells in each direction, so its bounds lie on mesh planes.
    fuel_width = 6 * pitch / n_cells

    xs_water = MultiGroupXS()
    xs_water.LoadFromOpenSn("../../../../assets/xs/xs_water_g2.xs")
    xs_fuel = MultiGroupXS()
    xs_fuel.LoadFromOpenSn("../../../../assets/xs/xs_fuel_g2.xs")

    def make_problem(accelerated):
        nodes = [pitch * i / n_cells for i in range(n_cells + 1)]
        grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
        grid.SetUniformBlockID(0)
        lower, upper = 0.5 * (pitch - fuel_width), 0.5 * (pitch + fuel_width)
        grid.SetBlockIDFromLogicalVolume(
            RPPLogicalVolume(xmin=lower, xmax=upper, ymin=lower, ymax=upper, infz=True), 1, True
        )
        groupset = {
            "groups_from_to": (0, 1),
            "angular_quadrature": GLCProductQuadrature2DXY(
                n_polar=4, n_azimuthal=16, scattering_order=2
            ),
        }
        if accelerated:
            groupset.update({"inner_linear_method": "classic_richardson", "l_max_its": 1})
        else:
            groupset.update(
                {"inner_linear_method": "petsc_gmres", "l_max_its": 200, "l_abs_tol": 1.0e-12}
            )
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=2,
            groupsets=[groupset],
            xs_map=[{"block_ids": [0], "xs": xs_water}, {"block_ids": [1], "xs": xs_fuel}],
            options={
                "use_precursors": False,
                "verbose_inner_iterations": False,
                "verbose_outer_iterations": False,
            },
        )

    reference_problem = make_problem(False)
    reference_solver = PowerIterationKEigenSolver(
        problem=reference_problem, max_iters=1000, k_tol=1.0e-12
    )
    reference_solver.Initialize()
    reference_solver.Execute()
    if not reference_solver.IsConverged():
        raise RuntimeError("The reference power iteration did not converge")
    k_reference = reference_solver.GetEigenvalue()

    problem = make_problem(True)
    # One coarse cell for the whole pin cell.
    cmfd = CMFDAcceleration(
        problem=problem,
        coarse_mesh={"type": "cartesian", "x_edges": [0.0, pitch], "y_edges": [0.0, pitch]},
    )
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=cmfd, max_iters=200, k_tol=1.0e-10, compute_balance=True
    )
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()
    balance = solver.ComputeBalanceTable()
    relative_balance = balance["balance"] / balance["production_rate"]
    if rank == 0:
        print(f"Python PI k-eigenvalue: {k_reference:.10f}")
        print(f"Python CMFD-PI k-difference: {abs(k - k_reference):.3e}")
        print(f"Python CMFD relative balance: {relative_balance:.3e}")
        print(f"Python CMFD converged: {int(solver.IsConverged())}")
        print(f"Python CMFD skipped corrections: {cmfd.GetNumSkippedCorrections()}")
        print(f"Python CMFD iterations: {solver.GetNumPowerIterations()}")
