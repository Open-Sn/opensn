#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Anderson mixing of coarse SCDSA on thick cells against an independent DG-Sn eigenpair.

The slab has 40 cells of 0.5 cm, which are 5 and 10 transport mean free paths thick in the two
groups, with scattering ratios 0.99 and 0.9825 and upscattering. It reflects at z=0, so the
lagged angular flux of the reflecting boundary is part of the Anderson state, and has vacuum at
z=20. Coarse SCDSA uses one coarse cell per fine cell and one coarse group per fine group. On
cells this thick it converges slowly. The input argument groupsets selects one groupset of both
groups or one groupset per group.

The reference eigenpair comes from test/assets/xs/cmfd_dg_slab_reference.py, which assembles
the same linear DG-S4 system without OpenSn and checks its residual and neutron balance.
Anderson mixing changes the path of the iteration, not its fixed point, so coarse SCDSA with
and without Anderson mixing must both reproduce that eigenpair. Both use 4 sweeps per update, and
mixing starts after 10 plain updates (anderson_start=10).

The tolerances follow from the iteration tolerances. The power iteration stops when the
estimated relative k error is below 1e-10 and the estimated RMS fission-source error is below
1e-8. The k error must then be below 1e-9 and the largest relative error of the normalized
cell-mean flux below 1e-6, each with a wide margin.

Coarse SCDSA takes about 69 updates without mixing and about 31 with it, a ratio of about 2.25.
A mixer whose history is reset after every update whose correction has not yet vanished mixes
only the last few updates. It takes 37 updates, a ratio of 1.86. The check lets each update count
move by 2: the ratio must be between 2.03 and 2.45 with one groupset (69 and 31 updates) and
between 2.06 and 2.50 with two (68 and 30). That defect fails, as does a mixer that does nothing.
A solver that ignores anderson_start mixes after the default 3 updates instead. The ratio is then
2.46 with one groupset and 2.72 with two, and both fail.
"""
import os
import sys

import numpy as np

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import CoarseSCDSAAcceleration, DiscreteOrdinatesProblem
    from pyopensn.solver import PowerIterationKEigenSolver
    from pyopensn.xs import MultiGroupXS


ASSETS = "../../../../assets/xs/"
NUM_CELLS = 40
WIDTH = 0.5


def cell_means(problem):
    """Return the cell-average scalar flux, indexed [cell, group]."""
    field_functions = problem.GetScalarFluxFieldFunction()
    means = np.zeros((NUM_CELLS, 2))
    for c in range(NUM_CELLS):
        volume = RPPLogicalVolume(infx=True, infy=True, zmin=c * WIDTH, zmax=(c + 1) * WIDTH)
        for g in range(2):
            interpolation = FieldFunctionInterpolationVolume()
            interpolation.SetOperationType("avg")
            interpolation.SetLogicalVolume(volume)
            interpolation.AddFieldFunction(field_functions[g])
            interpolation.Execute()
            means[c, g] = interpolation.GetValue()
    return means


def solve(anderson_depth, num_groupsets):
    grid = OrthogonalMeshGenerator(
        node_sets=[[WIDTH * i for i in range(NUM_CELLS + 1)]]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(ASSETS + "cmfd_thick_fuel_2g.xs")
    quadrature = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
    group_ranges = [(0, 1)] if num_groupsets == 1 else [(0, 0), (1, 1)]
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[dict(groups_from_to=group_range, angular_quadrature=quadrature,
                        inner_linear_method="classic_richardson", l_max_its=1,
                        l_abs_tol=1.0e-14)
                   for group_range in group_ranges],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[dict(name="zmin", type="reflecting")],
        options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False))
    accel = CoarseSCDSAAcceleration(problem=problem, coarse_mesh="identity",
                                    coarse_groups=2)
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=accel, k_tol=1.0e-10, fission_source_tol=1.0e-8,
        max_iters=400, sweeps_per_update=4, anderson_depth=anderson_depth, anderson_start=10)
    solver.Initialize()
    solver.Execute()
    means = cell_means(problem)
    # The reference flux is normalized to unit nu-fission production.
    production = WIDTH * np.sum(means @ np.array(xs.nu_sigma_f))
    return (solver.GetEigenvalue(), means / production, solver.GetNumPowerIterations(),
            solver.IsConverged())


if __name__ == "__main__":
    num_groupsets = int(globals().get("groupsets", 1))
    reference = np.loadtxt(ASSETS + "cmfd_thick_slab_dg_reference.txt")
    k_reference = reference[0]
    phi_reference = reference[3:].reshape(NUM_CELLS, 2, 2).mean(axis=1)

    k_plain, phi_plain, updates_plain, converged_plain = solve(0, num_groupsets)
    k_anderson, phi_anderson, updates_anderson, converged_anderson = solve(8, num_groupsets)

    if rank == 0:
        def phi_error(phi):
            return np.max(np.abs(phi / phi_reference - 1.0))
        print(f"CSCDSA_ANDERSON_CONVERGED {int(converged_plain and converged_anderson)}")
        print(f"CSCDSA_ANDERSON_PLAIN_K_ERR {abs(k_plain - k_reference):.6e}")
        print(f"CSCDSA_ANDERSON_K_ERR {abs(k_anderson - k_reference):.6e}")
        print(f"CSCDSA_ANDERSON_PLAIN_PHI_ERR {phi_error(phi_plain):.6e}")
        print(f"CSCDSA_ANDERSON_PHI_ERR {phi_error(phi_anderson):.6e}")
        print(f"CSCDSA_ANDERSON_PLAIN_UPDATES {updates_plain}")
        print(f"CSCDSA_ANDERSON_UPDATES {updates_anderson}")
        print(f"CSCDSA_ANDERSON_SPEEDUP {updates_plain / updates_anderson:.4f}")
