#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Adjoint TGDSA with a collapsed absorption that is negative (1 rank).

One cell of 4 cm in vacuum has four groups with a total cross section of 1. Group 0 scatters into
groups 1 and 2, and each of these feeds group 3 with a multiplicity of 2.5. No transfer forms a
cycle, so the two-grid spectrum is flat, and the collapsed absorption is -0.5. The adjoint flux of
group 3 is zero. If classic Richardson iteration left it uncorrected, the correction would cancel
the change of the sweep in the other groups, and a wrong flux would repeat from the second iteration
on. All groups are therefore corrected. The iteration then diverges, as in forward mode, and the
solver must not report convergence.

The case also runs with two more groups in a second groupset, coupled both ways to the first one,
and with each convergence check of the across-groupset iteration. The k-eigenvalue problem has
fission neutrons in group 0 only. The references are the solutions without TGDSA, in forward mode
for k.

A second k-eigenvalue problem has self-scattering and a collapsed absorption that is positive. With
WGDSA and TGDSA, its adjoint solve must converge to the forward k, in about a quarter of the sweeps
that it needs without the correction of TGDSA.
  ADJ_TGDSA_FALSE_CONVERGENCE: the number of solves that report convergence with a wrong result.
  ADJ_TGDSA_REFERENCE_UNCONVERGED: the number of reference solves that do not converge to a finite
    result.
  ADJ_TGDSA_ZERO_SOURCE_UNCONVERGED: 1 if a solve without a source does not converge.
  ADJ_TGDSA_ZERO_SOURCE_MAX: the largest magnitude of its flux.
  ADJ_TGDSA_POSITIVE_UNCONVERGED: the number of solves of the second k-eigenvalue problem that do
    not converge (the forward reference and the adjoint solve).
  ADJ_TGDSA_POSITIVE_K_REL_DIFF: |k_adjoint / k_forward - 1|.
  ADJ_TGDSA_POSITIVE_SWEEPS: the number of sweeps of the adjoint solve.
"""

import os
import sys

import numpy as np

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.solver import SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

# (from, to)
TRANSFER = {(0, 1): 0.5, (0, 2): 0.5, (1, 3): 2.5, (2, 3): 2.5}
TRANSFER_SECOND = {(4, 5): 0.3, (5, 4): 0.2, (0, 4): 0.1, (5, 2): 0.1}
TRANSFER_POSITIVE = {
    (0, 0): 0.4, (1, 1): 0.4, (2, 2): 0.4, (3, 3): 0.4,
    (0, 1): 0.2, (1, 2): 0.2, (2, 3): 0.55, (3, 2): 0.55,
}
NU_SIGMA_F = [0.4, 0.1, 0.3, 0.0]
NU_SIGMA_F_POSITIVE = [0.9, 0.4, 0.45, 0.45]


def make_xs(num_groups, transfer, nu_sigma_f):
    lines = [f"NUM_GROUPS {num_groups}", "NUM_MOMENTS 1", "SIGMA_T_BEGIN"]
    lines += [f"{group} 1.0" for group in range(num_groups)]
    lines += ["SIGMA_T_END"]
    if nu_sigma_f:
        for key, values in (
            ("SIGMA_F", [value / 2.5 for value in nu_sigma_f]),
            ("NU", [2.5] * 4),
            ("CHI", [1.0, 0.0, 0.0, 0.0]),
        ):
            lines += [f"{key}_BEGIN"]
            lines += [f"{group} {value}" for group, value in enumerate(values)]
            lines += [f"{key}_END"]
    lines += ["TRANSFER_MOMENTS_BEGIN"]
    lines += [f"M_GFROM_GTO_VAL 0 {g} {gp} {value}" for (g, gp), value in transfer.items()]
    lines += ["TRANSFER_MOMENTS_END"]
    name = "adjoint_tgdsa_negative_absorption.xs"
    with open(name, "w") as f:
        f.write("\n".join(lines) + "\n")
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(name)
    os.remove(name)
    return xs


def make_problem(grid, xs, num_groups, adjoint, tgdsa, wgdsa=False, source=None):
    groupsets = [
        {
            "groups_from_to": groups,
            "angular_quadrature": GLProductQuadrature1DSlab(n_polar=2, scattering_order=0),
            "inner_linear_method": "classic_richardson",
            "l_abs_tol": 1.0e-8,
            "l_max_its": 10,
            "apply_wgdsa": wgdsa,
            "wgdsa_boundary_closure": "marshak",
            "apply_tgdsa": tgdsa and groups[0] == 0,
            "tgdsa_boundary_closure": "marshak",
        }
        for groups in [(0, 3), (4, 5)][: num_groups // 2 - 1]
    ]
    sources = [VolumetricSource(block_ids=[0], group_strength=source)] if source else []
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=groupsets,
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=sources,
        options={
            "adjoint": adjoint,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


def solve(grid, source, tgdsa, check="residual"):
    """Return whether an adjoint solve reports convergence, and its flux."""
    transfer = TRANSFER if len(source) == 4 else {**TRANSFER, **TRANSFER_SECOND}
    xs = make_xs(len(source), transfer, None)
    problem = make_problem(grid, xs, len(source), True, tgdsa, source=source)
    solver = SteadyStateSourceSolver(
        problem=problem, ags_convergence_check=check, max_ags_iterations=20
    )
    solver.Initialize()
    solver.Execute()
    return solver.IsConverged(), np.array(problem.GetPhiNewLocal())


def solve_k(grid, xs, adjoint, tgdsa, wgdsa=False):
    """Return whether a k-eigenvalue solve reports convergence, k, and the number of sweeps."""
    problem = make_problem(grid, xs, 4, adjoint, tgdsa, wgdsa)
    solver = PowerIterationKEigenSolver(problem=problem, max_iters=20, k_tol=1.0e-8)
    solver.Initialize()
    solver.Execute()
    return solver.IsConverged(), solver.GetEigenvalue(), solver.GetNumSweeps()


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 4.0]]).Execute()
    grid.SetUniformBlockID(0)

    false_convergence = 0
    reference_unconverged = 0
    for source, checks in (
        ([4.0, 1.0, 3.0, 0.0], ["residual"]),
        ([4.0, 1.0, 3.0, 0.0, 1.0, 1.0], ["residual", "pointwise", "l2"]),
    ):
        converged, reference = solve(grid, source, False)
        reference_unconverged += not (converged and np.isfinite(reference).all())
        for check in checks:
            converged, phi = solve(grid, source, True, check)
            # Written with "not", so that a NaN counts as wrong.
            wrong = not (np.abs(phi - reference).max() <= 1.0e-6 * np.abs(reference).max())
            false_convergence += int(converged and wrong)

    xs = make_xs(4, TRANSFER, NU_SIGMA_F)
    converged, reference, _ = solve_k(grid, xs, False, False)
    reference_unconverged += not (converged and np.isfinite(reference))
    converged, k_eff, _ = solve_k(grid, xs, True, True)
    false_convergence += int(converged and not (abs(k_eff / reference - 1.0) <= 1.0e-6))
    converged, phi = solve(grid, [0.0] * 4, True)

    xs = make_xs(4, TRANSFER_POSITIVE, NU_SIGMA_F_POSITIVE)
    forward_converged, k_forward, _ = solve_k(grid, xs, False, False, True)
    adjoint_converged, k_adjoint, sweeps = solve_k(grid, xs, True, True, True)

    print(f"ADJ_TGDSA_FALSE_CONVERGENCE={false_convergence}")
    print(f"ADJ_TGDSA_REFERENCE_UNCONVERGED={reference_unconverged}")
    print(f"ADJ_TGDSA_ZERO_SOURCE_UNCONVERGED={int(not converged)}")
    print(f"ADJ_TGDSA_ZERO_SOURCE_MAX={np.abs(phi).max():.3e}")
    print(f"ADJ_TGDSA_POSITIVE_UNCONVERGED={2 - forward_converged - adjoint_converged}")
    print(f"ADJ_TGDSA_POSITIVE_K_REL_DIFF={abs(k_adjoint / k_forward - 1.0):.6e}")
    print(f"ADJ_TGDSA_POSITIVE_SWEEPS={sweeps}")
