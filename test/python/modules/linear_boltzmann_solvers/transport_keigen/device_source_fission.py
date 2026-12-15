#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Dense references for forward fission on a represented group prefix.

A constant isotropic field in the reflecting box has zero streaming.
With A = diag(sigma_t) - S0, solve (A - F) phi = q and A^-1 F phi = k phi.
The library has one omitted group. Simulated groups scatter and emit fission neutrons into it,
but it scatters and produces nothing into the simulated groups, so omitting it is exact.
"""

import os
import tempfile

import numpy as np

from mpi4py import MPI

from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (DiscreteOrdinatesProblem, NonLinearKEigenSolver,
                             PowerIterationKEigenSolver, SteadyStateSourceSolver)
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


rank = MPI.COMM_WORLD.rank

_mpi_ops = {"sum": MPI.SUM, "max": MPI.MAX, "min": MPI.MIN}


def MPIAllReduce(value, op="sum"):
    return MPI.COMM_WORLD.allreduce(value, op=_mpi_ops[op])


def material():
    total = np.array([1.2, 1.1, 1.0, 1.3])
    # scatter[to, from]. Group 3 is omitted and must not feed groups 0 to 2.
    scatter = np.array([[0.17, 0.06, 0.04, 0.00],
                        [0.12, 0.15, 0.05, 0.00],
                        [0.02, 0.11, 0.14, 0.00],
                        [0.05, 0.04, 0.03, 0.20]])
    sigma_f = np.array([0.15, 0.20, 0.25, 0.00])
    nu_prompt = np.array([2.0, 2.2, 2.4, 2.1])
    nu_delayed = np.array([0.4, 0.5, 0.6, 0.7])
    chi_prompt = np.array([0.6, 0.2, 0.1, 0.1])
    chi_delayed = np.array([[0.1, 0.3, 0.5, 0.1],
                            [0.3, 0.4, 0.2, 0.1]])
    yields = np.array([0.25, 0.75])

    with tempfile.TemporaryDirectory(dir=".") as directory:
        filename = os.path.join(directory, "material.xs")
        with open(filename, "w") as out:
            out.write("NUM_GROUPS 4\nNUM_MOMENTS 1\nNUM_PRECURSORS 2\n")
            for name, values in (
                ("SIGMA_T", total), ("SIGMA_F", sigma_f), ("NU_PROMPT", nu_prompt),
                ("NU_DELAYED", nu_delayed), ("CHI_PROMPT", chi_prompt),
                ("PRECURSOR_DECAY_CONSTANTS", [0.125, 0.5]),
                ("PRECURSOR_FRACTIONAL_YIELDS", yields),
            ):
                out.write(f"{name}_BEGIN\n")
                for i, value in enumerate(values):
                    out.write(f"{i} {value:.17g}\n")
                out.write(f"{name}_END\n")
            out.write("CHI_DELAYED_BEGIN\n")
            for family, spectrum in enumerate(chi_delayed):
                for g, value in enumerate(spectrum):
                    out.write(f"G_PRECURSOR_VAL {g} {family} {value:.17g}\n")
            out.write("CHI_DELAYED_END\nTRANSFER_MOMENTS_BEGIN\n")
            for g in range(4):
                for gp in range(4):
                    out.write(f"M_GFROM_GTO_VAL 0 {gp} {g} {scatter[g, gp]:.17g}\n")
            out.write("TRANSFER_MOMENTS_END\n")
        xs = MultiGroupXS()
        xs.LoadFromOpenSn(filename)

    removal = np.diag(total[:3]) - scatter[:3, :3]
    prompt = np.outer(chi_prompt[:3], (nu_prompt * sigma_f)[:3])
    delayed = np.outer((yields @ chi_delayed)[:3], (nu_delayed * sigma_f)[:3])
    return xs, removal, prompt, delayed


def make_problem(xs, delayed, gpu, strength=None, heterogeneous=False):
    nodes = [0.0, 0.5, 1.0]
    grid = OrthogonalMeshGenerator(node_sets=[nodes] * 3).Execute()
    grid.SetUniformBlockID(0)
    boundaries = [{"name": face, "type": "reflecting"}
                  for face in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")]
    if heterogeneous:
        grid.SetBlockIDFromLogicalVolume(
            RPPLogicalVolume(xmax=0.5, infy=True, infz=True), 1, True)
        boundaries = []

    quadrature = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=0)
    xs_map = [{"block_ids": [0], "xs": xs[0]}]
    if heterogeneous:
        xs_map.append({"block_ids": [1], "xs": xs[1]})
    sources = [] if strength is None else [VolumetricSource(
        block_ids=[0, 1] if heterogeneous else [0], group_strength=strength.tolist())]
    return DiscreteOrdinatesProblem(
        mesh=grid, num_groups=3, xs_map=xs_map, volumetric_sources=sources,
        groupsets=[{"groups_from_to": span, "angular_quadrature": quadrature,
                    "inner_linear_method": "petsc_gmres",
                    "l_abs_tol": 1e-13, "l_max_its": 200}
                   for span in ((0, 1), (2, 2))],
        boundary_conditions=boundaries,
        options={"use_precursors": delayed, "fused_aao_sweep": globals().get("fused", False),
                 "verbose_inner_iterations": False, "verbose_outer_iterations": False},
        sweep_type=globals().get("sweep", "AAH"), use_gpus=gpu)


def execute(solver, problem):
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("Device fission fixture did not converge")
    flux = np.asarray(problem.GetPhiNewLocal()).reshape((-1, 3))
    if not np.all(np.isfinite(flux)) or np.any(flux <= 0.0):
        raise RuntimeError("Expected positive finite scalar flux")
    return flux


def max_error(*errors):
    # A NaN after a finite value can escape Python's max and the MPI maximum.
    return max(errors) if np.all(np.isfinite(errors)) else np.inf


def fixed_source(xs, removal, production, delayed, gpu):
    strength = np.array([0.2, 0.1, 0.05])
    problem = make_problem([xs], delayed, gpu, strength)
    solver = SteadyStateSourceSolver(problem=problem, max_ags_iterations=150, ags_tolerance=1e-12)
    flux = execute(solver, problem)
    # Reflecting boundaries leave the dense removal and fission balance on the group prefix.
    expected = np.linalg.solve(removal - production, strength)
    table = solver.ComputeBalanceTable()
    return max_error(float(np.max(np.abs(flux - expected), initial=0.0)),
                     abs(table["balance"]) / strength.sum())


def eigenvalue(xs, removal, production, delayed, gpu, nonlinear):
    problem = make_problem([xs], delayed, gpu)
    if nonlinear:
        solver = NonLinearKEigenSolver(problem=problem, num_initial_power_iterations=3,
                                       nl_abs_tol=1e-12, nl_rel_tol=1e-12,
                                       max_ags_iterations=150, ags_tolerance=1e-12,
                                       l_abs_tol=1e-13, l_rel_tol=1e-13)
    else:
        solver = PowerIterationKEigenSolver(
            problem=problem, k_tol=1e-12, max_iters=100,
            max_ags_iterations=150, ags_tolerance=1e-12)
    flux = execute(solver, problem)
    if not nonlinear and solver.GetNumPowerIterations() < 2:
        raise RuntimeError("The lagged base check needs multiple outer iterations")
    values, vectors = np.linalg.eig(np.linalg.solve(removal, production))
    dominant = int(np.argmax(values.real))
    k = values[dominant].real
    expected = vectors[:, dominant].real.copy()
    expected /= expected.sum()
    # Normalize once for the entire domain so the reference also checks spatial uniformity.
    flux_sum = MPIAllReduce(float(flux.sum()), "sum")
    node_count = MPIAllReduce(float(flux.shape[0]), "sum")
    flux = flux / (flux_sum / node_count)
    return max_error(abs(solver.GetEigenvalue() - k),
                     float(np.max(np.abs(flux - expected), initial=0.0)))


def heterogeneous_balance():
    first, _, _, _ = material()
    second, _, _, _ = material()
    second.Scale(1.75)
    strength = np.array([0.2, 0.1, 0.05])
    results = []
    error = 0.0
    for gpu in (False, True):
        problem = make_problem([first, second], True, gpu, strength, heterogeneous=True)
        solver = SteadyStateSourceSolver(problem=problem, max_ags_iterations=150,
                                         ags_tolerance=1e-12)
        flux = execute(solver, problem)
        table = solver.ComputeBalanceTable()
        if not np.isfinite(table["outflow_rate"]) or table["outflow_rate"] <= 0.0:
            error = np.inf
        error = max_error(error, abs(table["balance"]) / strength.sum())
        # The Python array borrows problem storage. Retain values across the next solve.
        results.append((flux.copy(), table["outflow_rate"]))
    return max_error(error, abs(results[0][1] - results[1][1]),
                     float(np.max(np.abs(results[0][0] - results[1][0]), initial=0.0)))


if __name__ == "__main__":
    mode = globals().get("case", "all")
    gpu = globals().get("use_gpu", False)
    if mode == "balance":
        error = heterogeneous_balance()
    else:
        xs, removal, prompt, delayed = material()
        error = 0.0
        if mode in ("fixed", "all"):
            error = max_error(error, fixed_source(xs, removal, prompt, False, gpu),
                              fixed_source(xs, removal, prompt + delayed, True, gpu))
        if mode in ("pi", "all"):
            error = max_error(error, eigenvalue(xs, removal, prompt, False, gpu, False),
                              eigenvalue(xs, removal, prompt + delayed, True, gpu, False))
        if mode in ("nl", "all"):
            error = max_error(error, eigenvalue(xs, removal, prompt + delayed, True, gpu, True))
    error = MPIAllReduce(float(error), "max")
    if rank == 0:
        Log(f"DEVICE_FISSION_REFERENCE_ERROR={error:.17e}")
    # The reflecting problem has no spatial truncation error. Allow accumulation of the
    # inner/outer iteration tolerances and delayed reflecting trace errors.
    if not np.isfinite(error) or error > 2.0e-8:
        raise RuntimeError(f"Device fission reference discrepancy: {error:.17e}")
