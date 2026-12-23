#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SCDSA in curvilinear geometry: a 1D sphere and an RZ cylinder.

Each problem has a two-group fuel core in a water reflector with vacuum outside: a sphere of
20 cm fuel radius in 10 cm of water, and a cylinder of 12 cm fuel radius and 24 cm height in
8 cm of radial water, reflecting at the axis. The diffusion correction is assembled with the
problem's own cell matrices, which carry the curvilinear volume weight. SCDSA with one sweep per
power iteration must reproduce the eigenvalue of the unaccelerated power iteration, solved to a
tighter tolerance, apply every correction, and converge with a rate below 0.7. The unaccelerated
rates are about 0.99 (sphere) and 0.98 (cylinder). The SCDSA solution must also satisfy the global
neutron balance: production divided by k equals absorption plus leakage.

Checks:
  SCDSA_<GEOMETRY>_K_DIFF: |k_scdsa - k_reference| / k_reference for GEOMETRY in SPHERE and RZ.
  SCDSA_<GEOMETRY>_CONVERGED: 1 when both power iterations converged.
  SCDSA_<GEOMETRY>_BALANCE: |balance| / production of the SCDSA solution.
  SCDSA_<GEOMETRY>_SKIPPED: skipped corrections (0).
  SCDSA_<GEOMETRY>_ACCELERATED: 1 when the SCDSA convergence rate is below 0.7.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DRZ, GLProductQuadrature1DSpherical
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (DiscreteOrdinatesCurvilinearProblem,
                             PowerIterationKEigenSolver, SCDSAAcceleration)
from pyopensn.xs import MultiGroupXS


def make_problem(geometry, fuel, water):
    if geometry == "SPHERE":
        grid = OrthogonalMeshGenerator(node_sets=[[0.5 * i for i in range(61)]],
                                       coord_sys="spherical").Execute()
        quadrature = GLProductQuadrature1DSpherical(n_polar=8, scattering_order=0)
        fuel_region = RPPLogicalVolume(zmin=-1.0, zmax=20.0, infx=True, infy=True)
        boundary_conditions = []
    else:
        r_nodes = [1.0 * i for i in range(21)]
        z_nodes = [1.0 * i for i in range(25)]
        grid = OrthogonalMeshGenerator(node_sets=[r_nodes, z_nodes],
                                       coord_sys="cylindrical").Execute()
        quadrature = GLCProductQuadrature2DRZ(n_polar=4, n_azimuthal=8, scattering_order=0)
        fuel_region = RPPLogicalVolume(xmin=-1.0, xmax=12.0, ymin=-1.0, ymax=25.0, infz=True)
        boundary_conditions = [{"name": "rmin", "type": "reflecting"}]
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(fuel_region, 1, True)
    return DiscreteOrdinatesCurvilinearProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": quadrature,
                "angle_aggregation_type": "azimuthal",
                "inner_linear_method": "classic_richardson",
                "l_max_its": 1,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": water}, {"block_ids": [1], "xs": fuel}],
        boundary_conditions=boundary_conditions,
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
    )


if __name__ == "__main__":
    fuel = MultiGroupXS()
    fuel.LoadFromOpenSn("../../../../assets/xs/xs_fuel_g2.xs")
    water = MultiGroupXS()
    water.LoadFromOpenSn("../../../../assets/xs/xs_water_g2.xs")

    for geometry in ("SPHERE", "RZ"):
        problem = make_problem(geometry, fuel, water)
        reference = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-11, max_iters=20000)
        reference.Initialize()
        reference.Execute()
        k_reference = reference.GetEigenvalue()

        problem = make_problem(geometry, fuel, water)
        scdsa = SCDSAAcceleration(problem=problem)
        solver = PowerIterationKEigenSolver(problem=problem, acceleration=scdsa, k_tol=1.0e-10,
                                            max_iters=200)
        solver.Initialize()
        solver.Execute()
        k = solver.GetEigenvalue()
        converged = int(reference.IsConverged() and solver.IsConverged())
        balance = solver.ComputeBalanceTable()
        relative_balance = abs(balance["balance"]) / balance["production_rate"]
        if rank == 0:
            print(f"SCDSA_{geometry}_REFERENCE_RATE {reference.GetConvergenceRate():.4f}")
            print(f"SCDSA_{geometry}_K_DIFF {abs(k - k_reference) / k_reference:.3e}")
            print(f"SCDSA_{geometry}_CONVERGED {converged}")
            print(f"SCDSA_{geometry}_BALANCE {relative_balance:.3e}")
            print(f"SCDSA_{geometry}_SKIPPED {scdsa.GetNumSkippedCorrections()}")
            print(f"SCDSA_{geometry}_ACCELERATED {int(solver.GetConvergenceRate() < 0.7)}")
            print(f"SCDSA_{geometry}_ITERATIONS {solver.GetNumPowerIterations()}")
