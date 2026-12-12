#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
3D 5G infinite-medium k-eigenvalue test of the SLEPc solver with five groupsets and upscatter.

The homogeneous fully reflecting problem has a spatially constant solution.
The reference k is the dominant eigenvalue of inv(T - S) F for the XS data in
simple_5g_upscatter_fissile.xs. The SLEPc solver runs with Krylov-Schur, with the power
method, and with Krylov-Schur after a CMFD-accelerated power-iteration warm start.

A restart case writes restart data after a Krylov-Schur solve. Power iteration and the SLEPc
power method then continue from it. Both give the reference k, and both need fewer
than half the sweeps of the same solvers started from a flat flux.
"""

import os
import sys

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.solver import (
    CMFDAcceleration,
    DiscreteOrdinatesProblem,
    PowerIterationKEigenSolver,
    SLEPcKEigenSolver,
)


SIGMA_T = [1.0, 1.0, 1.0, 1.0, 1.0]
SCATTER = [
    [0.20, 0.02, 0.03, 0.01, 0.02],
    [0.04, 0.25, 0.02, 0.03, 0.01],
    [0.06, 0.05, 0.22, 0.04, 0.02],
    [0.02, 0.06, 0.07, 0.24, 0.03],
    [0.01, 0.03, 0.04, 0.05, 0.21],
]
PRODUCTION = [
    [0.275, 0.330, 0.110, 0.055, 0.044],
    [0.125, 0.150, 0.050, 0.025, 0.020],
    [0.060, 0.072, 0.024, 0.012, 0.010],
    [0.030, 0.036, 0.012, 0.006, 0.005],
    [0.010, 0.012, 0.004, 0.002, 0.002],
]
EXPECTED_K = 0.647082071109


def solve_dense(matrix, rhs):
    """Small dense Gaussian solve with partial pivoting."""
    matrix = [row[:] for row in matrix]
    rhs = rhs[:]
    n = len(rhs)
    for i in range(n):
        pivot = max(range(i, n), key=lambda r: abs(matrix[r][i]))
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        rhs[i], rhs[pivot] = rhs[pivot], rhs[i]
        scale = matrix[i][i]
        if abs(scale) < 1.0e-14:
            raise RuntimeError("Singular reference matrix.")
        for j in range(i, n):
            matrix[i][j] /= scale
        rhs[i] /= scale
        for r in range(n):
            if r == i:
                continue
            factor = matrix[r][i]
            for j in range(i, n):
                matrix[r][j] -= factor * matrix[i][j]
            rhs[r] -= factor * rhs[i]
    return rhs


def apply_reference_operator(phi):
    loss = [
        [(SIGMA_T[g] if g == gp else 0.0) - SCATTER[gp][g] for gp in range(5)]
        for g in range(5)
    ]
    fission_source = [
        sum(PRODUCTION[g][gp] * phi[gp] for gp in range(5))
        for g in range(5)
    ]
    return solve_dense(loss, fission_source)


def compute_reference_k():
    phi = [1.0, 1.0, 1.0, 1.0, 1.0]
    k = 1.0
    for _ in range(200):
        new_phi = apply_reference_operator(phi)
        k = sum(new_phi) / sum(phi)
        norm = sum(new_phi)
        phi = [x / norm for x in new_phi]
    return k


def make_problem(extra_options=None):
    nodes = [0.0, 1.0, 2.0]
    meshgen = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes])
    grid = meshgen.Execute()
    grid.SetUniformBlockID(0)
    grid.SetOrthogonalBoundaries()

    xs = MultiGroupXS()
    xs.LoadFromOpenSn("simple_5g_upscatter_fissile.xs")

    quad = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=0)
    groupsets = []
    for group in range(5):
        groupsets.append(
            {
                "groups_from_to": [group, group],
                "angular_quadrature": quad,
                "angle_aggregation_type": "single",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-10,
                "l_max_its": 200,
                "gmres_restart_interval": 30,
            }
        )

    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=5,
        groupsets=groupsets,
        xs_map=[
            {"block_ids": [0], "xs": xs},
        ],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
            {"name": "ymax", "type": "reflecting"},
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
        ],
        options={
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": True,
            **(extra_options or {}),
        },
        sweep_type=globals().get("sweep_type", "AAH"),
    )


AGS_SETTINGS = {"max_ags_iterations": 200, "ags_tolerance": 1.0e-10}
RESTART_STEM = "slepc_5g_restart/k5g"


def run_solver(name):
    problem = make_problem()
    eigen_tolerance = 1.0e-9
    ags_settings = AGS_SETTINGS
    if name == "SLEPcKrylovSchur":
        solver = SLEPcKEigenSolver(
            problem=problem,
            eps_type="krylovschur",
            max_iters=100,
            eigen_tol=eigen_tolerance,
            **ags_settings,
        )
    elif name == "SLEPcPower":
        solver = SLEPcKEigenSolver(
            problem=problem,
            eps_type="power",
            max_iters=200,
            eigen_tol=eigen_tolerance,
            **ags_settings,
        )
    elif name == "SLEPcWarmStartCMFD":
        cmfd = CMFDAcceleration(
            problem=problem,
            coarse_mesh={"type": "local_aggregation", "size": 2},
        )
        solver = SLEPcKEigenSolver(
            problem=problem,
            eps_type="krylovschur",
            max_iters=100,
            eigen_tol=eigen_tolerance,
            acceleration=cmfd,
            warm_start_tol=1.0e-4,
            **ags_settings,
        )
    else:
        raise ValueError(f"Unknown solver {name}.")

    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()
    error = abs(k - EXPECTED_K)
    if rank == 0:
        print(f"{name} k-eigenvalue: {k:.12f}")
        print(f"{name} k-error: {error:.6e}")
        print(f"{name} converged: {int(solver.IsConverged())}")
        if name == "SLEPcWarmStartCMFD":
            print(f"{name} warm-start iterations: {solver.GetNumWarmStartIterations()}")
    return name, k, error


def run_power_iteration(problem):
    solver = PowerIterationKEigenSolver(
        problem=problem, k_tol=1.0e-10, fission_source_tol=1.0e-8, max_iters=1000, **AGS_SETTINGS
    )
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), solver.GetNumSweeps()


def run_slepc_power(problem):
    solver = SLEPcKEigenSolver(
        problem=problem, eps_type="power", max_iters=200, eigen_tol=1.0e-9, **AGS_SETTINGS
    )
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), solver.GetNumSweeps()


def run_restart_case():
    writer = SLEPcKEigenSolver(
        problem=make_problem(
            {"restart_writes_enabled": True, "write_restart_path": RESTART_STEM}
        ),
        eps_type="krylovschur",
        max_iters=100,
        eigen_tol=1.0e-9,
        **AGS_SETTINGS,
    )
    writer.Initialize()
    writer.Execute()

    restart = {"read_restart_path": RESTART_STEM}
    _, pi_cold_sweeps = run_power_iteration(make_problem())
    pi_k, pi_sweeps = run_power_iteration(make_problem(restart))
    _, slepc_cold_sweeps = run_slepc_power(make_problem())
    slepc_k, slepc_sweeps = run_slepc_power(make_problem(restart))
    fewer = pi_sweeps * 2 <= pi_cold_sweeps and slepc_sweeps * 2 <= slepc_cold_sweeps
    if rank == 0:
        print(f"SLEPcRestart PI k-eigenvalue: {pi_k:.12f}")
        print(f"SLEPcRestart SLEPc k-eigenvalue: {slepc_k:.12f}")
        print(f"SLEPcRestart PI sweeps: {pi_sweeps} (flat start {pi_cold_sweeps})")
        print(f"SLEPcRestart SLEPc sweeps: {slepc_sweeps} (flat start {slepc_cold_sweeps})")
        print(f"SLEPcRestart fewer sweeps: {int(fewer)}")
    return [("SLEPcRestartPI", pi_k), ("SLEPcRestartSLEPc", slepc_k)]


if __name__ == "__main__":
    num_procs = 4
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} but got {size}.")

    reference_k = compute_reference_k()
    if abs(reference_k - EXPECTED_K) > 1.0e-12:
        raise RuntimeError(
            f"Internal reference mismatch: computed {reference_k:.16e}, expected {EXPECTED_K:.16e}."
        )

    if rank == 0:
        print(f"Expected k-eigenvalue: {EXPECTED_K:.12f}")

    failures = []
    for solver_name in ("SLEPcKrylovSchur", "SLEPcPower", "SLEPcWarmStartCMFD"):
        name, k, error = run_solver(solver_name)
        if error > 5.0e-6:
            failures.append(f"{name} k={k:.12f} differs from expected {EXPECTED_K:.12f}.")
    for name, k in run_restart_case():
        if abs(k - EXPECTED_K) > 5.0e-6:
            failures.append(f"{name} k={k:.12f} differs from expected {EXPECTED_K:.12f}.")

    if failures:
        raise RuntimeError(" ; ".join(failures))
