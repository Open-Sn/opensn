#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SCDSA must not change the k-eigenvalue of a heterogeneous problem, with or without an energy
collapse.

A 2D two-group quarter core (fuel in [0, 20]^2 cm, water out to 30 cm, reflecting xmin/ymin,
vacuum xmax/ymax) is solved three times to tight tolerances: without acceleration, with SCDSA in
both groups, and with SCDSA collapsed to one coarse group by each material's infinite-medium
spectrum. Acceleration only changes how the power iteration converges, so all three eigenvalues
must agree to the iteration tolerance. The unaccelerated solve is the reference. SCDSA must apply
its corrections, so that the comparison tests the corrected iteration.

Checks:
  SCDSA_K_DIFF_PCM, SCDSA_COLLAPSED_K_DIFF_PCM: (k_scdsa - k_reference) / k_reference * 1e5.
  SCDSA_CONVERGED, SCDSA_COLLAPSED_CONVERGED: 1 when the reference and the SCDSA solve converged.
  SCDSA_SKIPPED, SCDSA_COLLAPSED_SKIPPED: corrections that SCDSA skipped (0).
  SCDSA_APPLIED_POSITIVE, SCDSA_COLLAPSED_APPLIED_POSITIVE: 1 when SCDSA applied a correction.
  SCDSA_ACCELERATED, SCDSA_COLLAPSED_ACCELERATED: 1 when the power iteration's convergence rate is
    below 0.7. Without acceleration it is about 0.99. SCDSA gives about 0.34 in two groups and 0.46
    collapsed.
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.solver import (DiscreteOrdinatesProblem, PowerIterationKEigenSolver,
                             SCDSAAcceleration)
from pyopensn.logvol import RPPLogicalVolume


def solve(coarse_groups):
    nodes = [30.0 * i / 24 for i in range(25)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=-1.0, xmax=20.0, ymin=-1.0, ymax=20.0, infz=True), 1, True)
    water = MultiGroupXS()
    water.LoadFromOpenSn("../../../../assets/xs/xs_water_g2.xs")
    fuel = MultiGroupXS()
    fuel.LoadFromOpenSn("../../../../assets/xs/xs_fuel_g2.xs")
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=16,
                                                               scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-10,
                "l_max_its": 500,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": water}, {"block_ids": [1], "xs": fuel}],
        boundary_conditions=[{"name": "xmin", "type": "reflecting"},
                             {"name": "ymin", "type": "reflecting"}],
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
    )
    acceleration = None
    kwargs = {}
    if coarse_groups is not None:
        acceleration = SCDSAAcceleration(problem=problem, coarse_groups=coarse_groups)
        kwargs["acceleration"] = acceleration
    solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-11, max_iters=1000, **kwargs)
    solver.Initialize()
    solver.Execute()
    if acceleration is None:
        return solver.GetEigenvalue(), solver.IsConverged(), 0, 0, solver.GetConvergenceRate()
    return (solver.GetEigenvalue(), solver.IsConverged(), acceleration.GetNumAppliedCorrections(),
            acceleration.GetNumSkippedCorrections(), solver.GetConvergenceRate())


if __name__ == "__main__":
    k_reference, reference_converged, _, _, _ = solve(None)
    if rank == 0:
        print(f"SCDSA_REFERENCE_K {k_reference:.10f}")
    for label, coarse_groups in (("SCDSA", 0), ("SCDSA_COLLAPSED", 1)):
        k, converged, applied, skipped, rate = solve(coarse_groups)
        if rank == 0:
            print(f"{label}_K_DIFF_PCM {(k - k_reference) / k_reference * 1.0e5:.6e}")
            print(f"{label}_CONVERGED {int(reference_converged and converged)}")
            print(f"{label}_SKIPPED {skipped}")
            print(f"{label}_APPLIED_POSITIVE {int(applied > 0)}")
            print(f"{label}_ACCELERATED {int(rate < 0.7)}")
