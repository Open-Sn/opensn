#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Null transients from SLEPc k-eigenstates with delayed neutrons (2 ranks).

A k-eigenvalue solve leaves the eigenvector phi and the precursors C_j = gamma_j nu_d sigma_f phi /
(k lambda_j). With nu_p and nu_d divided by k, phi is a critical eigenstate and the precursors
are at equilibrium, so a transient from it stays stationary. A precursor field that does not
belong to phi, or a flux that is not the eigenvector, makes the flux drift in the first step.

The problem is the 2D quarter core of transient_null_transient_from_keigen.py: fuel with two
groups, upscatter, and two precursor families whose delayed spectra differ, in [0, 1.5]^2, and a
reflector to 3, reflecting on xmin and ymin and vacuum on xmax and ymax.

Cases:
  memory: the transient continues in the problem that the SLEPc solver leaves.
  restart: the SLEPc solver writes restart data, and the transient of a new problem with the
    critical cross sections starts from it through read_initial_condition_path. The solver has
    a CMFD warm start of one power iteration, which writes restart data of its own first. The
    SLEPc solver must replace that data with the EPS eigenvector and its precursors.

The k-eigenvalue solve is converged to an EPS residual of 1e-12 and the groupset solves to
1e-13, so the drift is below 1e-9.

Check:
  SLEPC_NULL_TRANSIENT_MAX_REL_DRIFT: max over cases, steps, and nodes of
    |phi^n - phi^0| / max phi^0.
"""

import os
import sys

import numpy as np

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (
    CMFDAcceleration,
    DiscreteOrdinatesProblem,
    SLEPcKEigenSolver,
    TransientSolver,
)
from pyopensn.xs import MultiGroupXS

FUEL = {
    "sigma_t": [1.0, 2.0],
    # (from-group, to-group, value), with upscatter
    "transfers": [(0, 0, 0.6), (0, 1, 0.25), (1, 1, 1.5), (1, 0, 0.02)],
    "sigma_f": [0.05, 0.25],
    "nu_prompt": [2.5, 2.4],
    "nu_delayed": [0.05, 0.04],
    "chi_prompt": [0.9, 0.1],
    "inv_velocity": [0.1, 1.0],
    # (emission spectrum, fractional yield, decay constant)
    "families": [([0.5, 0.5], 0.4, 0.0124), ([0.1, 0.9], 0.6, 0.305)],
}
REFLECTOR = {
    "sigma_t": [0.8, 2.5],
    "transfers": [(0, 0, 0.6), (0, 1, 0.18), (1, 1, 2.45), (1, 0, 0.001)],
    "inv_velocity": [0.1, 1.0],
}
NUM_STEPS = 4
RESTART_STEM = "slepc_null_transient_restart/core"


def load_xs(medium, tag, nu_factor=1.0):
    """Writes the medium, with nu_p and nu_d times nu_factor, as an OpenSn file and loads it."""
    families = medium.get("families", [])
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1", f"NUM_PRECURSORS {len(families)}"]

    def block(name, values):
        lines.append(f"{name}_BEGIN")
        lines.extend(f"{g} {v!r}" for g, v in enumerate(values))
        lines.append(f"{name}_END")

    absorption = list(medium["sigma_t"])
    for gf, _, v in medium["transfers"]:
        absorption[gf] -= v
    block("SIGMA_T", medium["sigma_t"])
    block("SIGMA_A", absorption)
    block("INV_VELOCITY", medium["inv_velocity"])
    if families:
        block("SIGMA_F", medium["sigma_f"])
        block("NU_PROMPT", [nu_factor * v for v in medium["nu_prompt"]])
        block("NU_DELAYED", [nu_factor * v for v in medium["nu_delayed"]])
        block("CHI_PROMPT", medium["chi_prompt"])
        lines.append("CHI_DELAYED_BEGIN")
        for j, (spectrum, _, _) in enumerate(families):
            lines.extend(f"G_PRECURSOR_VAL {g} {j} {v!r}" for g, v in enumerate(spectrum))
        lines.append("CHI_DELAYED_END")
        block("PRECURSOR_DECAY_CONSTANTS", [decay for _, _, decay in families])
        block("PRECURSOR_FRACTIONAL_YIELDS", [yld for _, yld, _ in families])
    lines.append("TRANSFER_MOMENTS_BEGIN")
    lines.extend(f"M_GFROM_GTO_VAL 0 {gf} {gt} {v!r}" for gf, gt, v in medium["transfers"])
    lines.append("TRANSFER_MOMENTS_END")

    path = f"slepc_null_transient_{tag}_r{rank}.xs"
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    os.remove(path)
    return xs


def make_problem(fuel, reflector, extra_options):
    nodes = [0.25 * i for i in range(13)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(1)
    fuel_region = RPPLogicalVolume(xmin=0.0, xmax=1.5, ymin=0.0, ymax=1.5, infz=True)
    grid.SetBlockIDFromLogicalVolume(fuel_region, 0, True)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLCProductQuadrature2DXY(
                    n_polar=2, n_azimuthal=8, scattering_order=0
                ),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 500,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": fuel}, {"block_ids": [1], "xs": reflector}],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
            {"name": "xmax", "type": "vacuum"},
            {"name": "ymax", "type": "vacuum"},
        ],
        options={
            "save_angular_flux": True,
            "use_precursors": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
            **extra_options,
        },
    )


def max_drift(problem, solver, phi0):
    """Advances NUM_STEPS steps; returns max |phi^n - phi^0| / max phi^0."""
    scale = comm.allreduce(float(np.max(np.abs(phi0))) if phi0.size else 0.0, op=MPI.MAX)
    drift = 0.0
    for _ in range(NUM_STEPS):
        solver.Advance()
        phi = np.array(problem.GetPhiNewLocal())
        local = float(np.max(np.abs(phi - phi0))) if phi.size else 0.0
        # MPI.MAX can drop a NaN of one rank, so a NaN is reduced as infinity.
        local = local if np.isfinite(local) else np.inf
        drift = max(drift, comm.allreduce(local, op=MPI.MAX) / scale)
    return drift


def transient(problem):
    solver = TransientSolver(
        problem=problem, dt=0.05, stop_time=1.0e9, theta=1.0, initial_state="existing",
        verbose=False,
    )
    solver.Initialize()
    return solver


def memory_drift():
    reflector = load_xs(REFLECTOR, "memory_reflector")
    problem = make_problem(load_xs(FUEL, "memory_fuel"), reflector, {})
    solver = SLEPcKEigenSolver(problem=problem, eigen_tol=1.0e-12, max_iters=200)
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()
    phi0 = np.array(problem.GetPhiNewLocal(), copy=True)

    problem.SetTimeDependentMode()
    stepper = transient(problem)
    critical_fuel = load_xs(FUEL, "memory_critical", nu_factor=1.0 / k)
    problem.SetXSMap(
        xs_map=[{"block_ids": [0], "xs": critical_fuel}, {"block_ids": [1], "xs": reflector}]
    )
    return k, max_drift(problem, stepper, phi0)


def restart_drift():
    reflector = load_xs(REFLECTOR, "restart_reflector")
    writer = make_problem(
        load_xs(FUEL, "restart_fuel"),
        reflector,
        {"restart_writes_enabled": True, "write_restart_path": RESTART_STEM},
    )
    solver = SLEPcKEigenSolver(
        problem=writer,
        eigen_tol=1.0e-12,
        max_iters=200,
        acceleration=CMFDAcceleration(problem=writer),
        warm_start_max_iters=1,
        ncv=4,
    )
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()
    phi0 = np.array(writer.GetPhiNewLocal(), copy=True)

    reader = make_problem(
        load_xs(FUEL, "restart_critical", nu_factor=1.0 / k),
        reflector,
        {"read_initial_condition_path": RESTART_STEM},
    )
    stepper = transient(reader)
    return k, max_drift(reader, stepper, phi0)


if __name__ == "__main__":
    k_memory, drift_memory = memory_drift()
    k_restart, drift_restart = restart_drift()
    if rank == 0:
        print(f"SLEPC_NULL_TRANSIENT memory k={k_memory:.12f} drift={drift_memory:.6e}")
        print(f"SLEPC_NULL_TRANSIENT restart k={k_restart:.12f} drift={drift_restart:.6e}")
        print(f"SLEPC_NULL_TRANSIENT_MAX_REL_DRIFT {np.maximum(drift_memory, drift_restart):.6e}")
