#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SCDSA on a 3x3 C5G7 pin lattice with seven groups, with one sweep per power iteration.

The lattice has UO2 pins, one MOX pin, and a water center, with reflecting boundaries on all
sides. With the AAH sweep, opposing reflecting boundaries make the sweep read lagged angular
fluxes, which SCDSA corrects together with the scalar flux. SCDSA must reproduce the eigenvalue of
the unaccelerated power iteration, solved with converged within-group iterations to a tighter
tolerance, in four configurations: one groupset, seven one-group groupsets solved in ascending and
in descending order, and one groupset with the energy groups collapsed into two coarse groups.
Every correction must be applied. With one and with seven groupsets SCDSA converges in 20 power
iterations. Without the correction of the lagged angular fluxes it takes 23. When the scattering
residual assumes the ascending order, the descending solve takes 30 and skips a correction.

The lattice has no leakage, so a converged eigenpair satisfies the neutron balance: production
divided by k equals absorption. The balance of the SCDSA solution is checked relative to its
production.

Checks:
  SCDSA_LATTICE_<CASE>_K_DIFF: |k - k_reference| for CASE in ONE_GROUPSET, SEVEN_GROUPSETS,
    DESCENDING, and COLLAPSED.
  SCDSA_LATTICE_<CASE>_SKIPPED: skipped corrections (0).
  SCDSA_LATTICE_<CASE>_CONVERGED: 1 when the reference and the SCDSA solve converged.
  SCDSA_LATTICE_<CASE>_ITERATIONS: power iterations, checked for all cases but COLLAPSED.
  SCDSA_LATTICE_ONE_GROUPSET_BALANCE: |balance| / production of the one-groupset solution.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (DiscreteOrdinatesProblem, PowerIterationKEigenSolver,
                             SCDSAAcceleration)
from pyopensn.xs import MultiGroupXS

PITCH = 1.26
NUM_PINS = 3
CELLS_PER_PIN = 6
FUEL_CELLS = 4
NUM_GROUPS = 7


def load_xs():
    xs = {}
    for block, name in ((0, "XS_water"), (1, "XS_UO2"), (2, "XS_8_7pMOX")):
        xs[block] = MultiGroupXS()
        xs[block].LoadFromOpenSn(f"../../../../assets/xs/c5g7/{name}.xs")
    return xs


def make_problem(xs, num_groupsets, reference):
    dx = PITCH / CELLS_PER_PIN
    nodes = [i * dx for i in range(NUM_PINS * CELLS_PER_PIN + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    margin = 0.5 * (CELLS_PER_PIN - FUEL_CELLS) * dx
    for i in range(NUM_PINS):
        for j in range(NUM_PINS):
            if (i, j) == (1, 1):
                continue
            grid.SetBlockIDFromLogicalVolume(
                RPPLogicalVolume(xmin=i * PITCH + margin, xmax=(i + 1) * PITCH - margin,
                                 ymin=j * PITCH + margin, ymax=(j + 1) * PITCH - margin,
                                 infz=True),
                2 if (i, j) == (2, 2) else 1, True)
    ranges = [(0, NUM_GROUPS - 1)] if num_groupsets == 1 else [(g, g) for g in range(NUM_GROUPS)]
    groupsets = [
        {
            "groups_from_to": group_range,
            "angular_quadrature": GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8,
                                                           scattering_order=0),
            "inner_linear_method": "petsc_gmres" if reference else "classic_richardson",
            "l_max_its": 50 if reference else 1,
            "l_abs_tol": 1.0e-11,
        }
        for group_range in ranges
    ]
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=NUM_GROUPS,
        groupsets=groupsets,
        xs_map=[{"block_ids": [block], "xs": xs[block]} for block in range(3)],
        boundary_conditions=[{"name": name, "type": "reflecting"}
                             for name in ("xmin", "xmax", "ymin", "ymax")],
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
        sweep_type="AAH",
    )


if __name__ == "__main__":
    xs = load_xs()

    problem = make_problem(xs, 1, True)
    reference = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-11, max_iters=2000)
    reference.Initialize()
    reference.Execute()
    k_reference = reference.GetEigenvalue()
    if rank == 0:
        print(f"SCDSA_LATTICE_REFERENCE_K {k_reference:.10f}")

    for label, num_groupsets, coarse_groups, order in (
            ("ONE_GROUPSET", 1, 0, "ascending"), ("SEVEN_GROUPSETS", 7, 0, "ascending"),
            ("DESCENDING", 7, 0, "descending"), ("COLLAPSED", 1, 2, "ascending")):
        problem = make_problem(xs, num_groupsets, False)
        scdsa = SCDSAAcceleration(problem=problem, coarse_groups=coarse_groups)
        solver = PowerIterationKEigenSolver(problem=problem, acceleration=scdsa, k_tol=1.0e-10,
                                            max_iters=200, ags_groupset_order=order)
        solver.Initialize()
        solver.Execute()
        k = solver.GetEigenvalue()
        converged = int(reference.IsConverged() and solver.IsConverged())
        balance = solver.ComputeBalanceTable() if label == "ONE_GROUPSET" else None
        if rank == 0:
            print(f"SCDSA_LATTICE_{label}_K_DIFF {abs(k - k_reference):.3e}")
            print(f"SCDSA_LATTICE_{label}_SKIPPED {scdsa.GetNumSkippedCorrections()}")
            print(f"SCDSA_LATTICE_{label}_CONVERGED {converged}")
            print(f"SCDSA_LATTICE_{label}_ITERATIONS {solver.GetNumPowerIterations()}")
            if balance is not None:
                relative = abs(balance["balance"]) / balance["production_rate"]
                print(f"SCDSA_LATTICE_ONE_GROUPSET_BALANCE {relative:.3e}")
