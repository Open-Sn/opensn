#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""A power iteration whose first update gives an invalid k must stop without an error.

The one-group medium has nu * sigma_f = 1e300 and sigma_t = 1. The flat starting flux has a
finite fission production, 1e300 times the slab length, but the first transport update has a
flux of order 1e300 and an infinite production, so its k is not finite. Without and with CMFD
the power iteration must stop at that update and return normally. It reports that it did not
converge, keeps the starting iterate and its k = 1 after no completed power iteration, and
reports no convergence rate, because no change was measured, as it does before the first
Execute. The update overwrote the saved angular flux, so the solver must set it to zero, which
means that none is stored, and the surface angular flux writer, which needs the angular flux of
a completed solve, must refuse it.

With flux_overflow the first sweep itself overflows. The single cell has
unit volume and finite initial production 1e308. The failed sweep must
restore both copies of the scalar flux before returning.

The cross section is written into the working directory.
"""
import math
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem
from pyopensn.solver import PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

FLUX_OVERFLOW = globals().get("flux_overflow", False)
XS_FILE = "pi_breakdown_overflow.xs"


def write_cross_section():
    """Write the overflowing fissile cross section on rank 0."""
    if rank == 0:
        with open(XS_FILE, "w") as f:
            f.write(f"""NUM_GROUPS 1
NUM_MOMENTS 1
SIGMA_T_BEGIN
0 {0.001 if FLUX_OVERFLOW else 1.0}
SIGMA_T_END
SIGMA_F_BEGIN
0 {5.e307 if FLUX_OVERFLOW else 0.5e300}
SIGMA_F_END
NU_BEGIN
0 2.0
NU_END
CHI_BEGIN
0 1.0
CHI_END
TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 {0.0005 if FLUX_OVERFLOW else 0.5}
TRANSFER_MOMENTS_END
""")
    MPI.COMM_WORLD.Barrier()


def solve(cmfd):
    """Return the results that the checks need for one solve."""
    nodes = [0., 1.] if FLUX_OVERFLOW else [0.5 * i for i in range(21)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(XS_FILE)
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=1,
        groupsets=[dict(
            groups_from_to=(0, 0),
            angular_quadrature=GLProductQuadrature1DSlab(n_polar=8, scattering_order=0),
            inner_linear_method="classic_richardson", l_max_its=1)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        options=dict(save_angular_flux=True, verbose_inner_iterations=False,
                     verbose_outer_iterations=False))
    options = dict(problem=problem, max_iters=100, k_tol=1.0e-8)
    if cmfd:
        options["acceleration"] = CMFDAcceleration(problem=problem)
    solver = PowerIterationKEigenSolver(**options)
    solver.Initialize()
    rate_unavailable_before = math.isnan(solver.GetConvergenceRate())
    solver.Execute()

    if not all(value == 1.0 for flux in (problem.GetPhiNewLocal(), problem.GetPhiOldLocal())
               for value in flux):
        raise RuntimeError("The failed power iteration did not restore the flat starting flux")
    local_psi_max = max((float(abs(psi).max()) for psi in problem.GetPsi() if psi.size > 0),
                        default=0.0)
    psi_max = MPI.COMM_WORLD.allreduce(local_psi_max, op=MPI.MAX)
    refused = 0
    try:
        problem.WriteSurfaceAngularFluxes("pi_breakdown_surface_psi", boundary_surfaces=["zmax"])
    except Exception:  # The writer requires the angular flux of a completed solve.
        refused = 1
    return {
        "CONVERGED": int(solver.IsConverged()),
        "K": solver.GetEigenvalue(),
        "ITERATIONS": solver.GetNumPowerIterations(),
        "NO_RATE_BEFORE_EXECUTE": int(rate_unavailable_before),
        "RATE_UNAVAILABLE": int(math.isnan(solver.GetConvergenceRate())),
        "PSI_DISCARDED": int(psi_max == 0.0),
        "SURFACE_WRITE_REFUSED": refused,
    }


if __name__ == "__main__":
    write_cross_section()
    for label, cmfd in (("PLAIN", False), ("CMFD", True)):
        results = solve(cmfd)
        if rank == 0:
            for key, value in results.items():
                Log(f"PI_BREAKDOWN_{label}_{key} {value}")
