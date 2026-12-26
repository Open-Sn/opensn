#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A solve after SetXSMap uses the new cross sections in every place that holds a copy of them.

A square with reflecting faces and one material is an infinite medium, so its flux is flat and
isotropic. Let L = diag(sigma_t) - S^T, with S[g][g'] the scattering from group g to g', and let F_p
and F_d,j be the prompt fission matrix and the delayed fission matrix of precursor family j. The
flux solves L phi = q, and the eigenvalue is the largest one of L^-1 (F_p + sum_j F_d,j). The
discretization represents both exactly, so each error is an iteration error.

Every problem is solved with material A, then with B, then with A again. The materials differ in all
of their data, and B has two precursor families while A has one. A sweep, a scattering source, a
fission source or an acceleration method that keeps old data therefore gives a large error.

The time-dependent problems swap the material in the middle of a transient. They start from the zero
flux and take two backward Euler steps with each material. A step with the current material solves
  (V^-1/dt + L - F_p - sum_j a_j dt F_d,j) phi^{n+1} = q + V^-1/dt phi^n + sum_j a_j chi_j C_j^n,
  C_j^{n+1} = (C_j^n + dt gamma_j nu_d sigma_f . phi^{n+1}) / (1 + lambda_j dt),
with a_j = lambda_j / (1 + lambda_j dt). A swap keeps the flux and the precursors, matched by family
index. The swap from B to A discards the second family. One case has no fission, and the other has
prompt and delayed fission.
Using the old value of any one quantity after a swap changes the flux of a later step by more than 1
percent.

Arguments: use_gpus (default False). With it, the AAH sweep uses fused_aao_sweep.

Checks:
  XSMAP_FLUX_ERROR     largest relative flux error over AAH and CBC sweeps, each without
                       acceleration, with WGDSA and with TGDSA
  XSMAP_STEP_ERROR     largest relative flux error over all time steps without fission, with AAH and
                       CBC sweeps
  XSMAP_DELAYED_ERROR  the same with prompt and delayed fission
  XSMAP_K_ERROR        largest error of k_eff over power iteration without acceleration and with
                       CMFD
  XSMAP_CHANGE         smallest relative change of the reference flux and eigenvalue between A and B
"""

import os
import sys

import numpy as np
from mpi4py import MPI

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem
from pyopensn.solver import PowerIterationKEigenSolver, SteadyStateSourceSolver, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
use_gpus = globals().get("use_gpus", False)

SOURCE = np.array([1.0, 0.5])
TIME_STEP = 2.0
MATERIALS = {
    "A": {
        "sigma_t": [1.0, 1.5],
        "scatter": [[0.5, 0.2], [0.1, 1.0]],
        "sigma_f": [0.05, 0.25],
        "nu_prompt": [1.5, 1.4],
        "nu_delayed": [0.5, 0.6],
        "chi_prompt": [1.0, 0.0],
        "inv_velocity": [1.0, 2.0],
        # (emission spectrum, fractional yield, decay constant)
        "families": [([0.2, 0.8], 1.0, 0.5)],
    },
    "B": {
        "sigma_t": [2.0, 1.2],
        "scatter": [[0.9, 0.1], [0.3, 0.7]],
        "sigma_f": [0.2, 0.1],
        "nu_prompt": [1.2, 1.6],
        "nu_delayed": [0.8, 0.4],
        "chi_prompt": [0.8, 0.2],
        "inv_velocity": [0.5, 1.0],
        "families": [([0.6, 0.4], 0.3, 0.2), ([0.1, 0.9], 0.7, 1.0)],
    },
}


def balance(data):
    return np.diag(data["sigma_t"]) - np.array(data["scatter"]).T


def exact_flux(material):
    return np.linalg.solve(balance(MATERIALS[material]), SOURCE)


def prompt_fission(data):
    return np.outer(data["chi_prompt"], np.multiply(data["nu_prompt"], data["sigma_f"]))


def exact_k(material):
    data = MATERIALS[material]
    nu_delayed_sigma_f = np.multiply(data["nu_delayed"], data["sigma_f"])
    fission = prompt_fission(data)
    for spectrum, fraction, _ in data["families"]:
        fission += fraction * np.outer(spectrum, nu_delayed_sigma_f)
    return float(np.max(np.linalg.eigvals(np.linalg.solve(balance(data), fission)).real))


def exact_step(material, fission, phi, precursors):
    """The flux and precursors after one step with the material, from those at its start."""
    data = MATERIALS[material]
    inv_velocity_dt = np.array(data["inv_velocity"]) / TIME_STEP
    matrix = np.diag(inv_velocity_dt) + balance(data)
    rhs = SOURCE + inv_velocity_dt * phi
    if not fission:
        return np.linalg.solve(matrix, rhs), precursors

    families = data["families"]
    # A swap matches the families by index. New families start empty.
    old = (list(precursors) + [0.0] * len(families))[:len(families)]
    nu_delayed_sigma_f = np.multiply(data["nu_delayed"], data["sigma_f"])
    matrix -= prompt_fission(data)
    for (spectrum, fraction, decay), concentration in zip(families, old):
        emission = decay / (1.0 + decay * TIME_STEP) * np.array(spectrum)
        matrix -= TIME_STEP * fraction * np.outer(emission, nu_delayed_sigma_f)
        rhs = rhs + emission * concentration
    phi = np.linalg.solve(matrix, rhs)
    production = float(np.dot(nu_delayed_sigma_f, phi))
    return phi, [(concentration + TIME_STEP * fraction * production) / (1.0 + decay * TIME_STEP)
                 for (_, fraction, decay), concentration in zip(families, old)]


def load_xs(material, fission):
    data = MATERIALS[material]
    families = data["families"]
    path = f"set_xs_map_exact_r{comm.rank}.xs"

    def block(name, values):
        rows = "".join(f"{i} {value}\n" for i, value in enumerate(values))
        return f"{name}_BEGIN\n{rows}{name}_END\n"

    with open(path, "w") as f:
        f.write("NUM_GROUPS 2\nNUM_MOMENTS 1\n")
        if fission:
            f.write(f"NUM_PRECURSORS {len(families)}\n")
        f.write(block("SIGMA_T", data["sigma_t"]))
        f.write(block("INV_VELOCITY", data["inv_velocity"]))
        if fission:
            f.write(block("SIGMA_F", data["sigma_f"]))
            f.write(block("NU_PROMPT", data["nu_prompt"]))
            f.write(block("NU_DELAYED", data["nu_delayed"]))
            f.write(block("CHI_PROMPT", data["chi_prompt"]))
            f.write("CHI_DELAYED_BEGIN\n")
            for j, (spectrum, _, _) in enumerate(families):
                for g, value in enumerate(spectrum):
                    f.write(f"G_PRECURSOR_VAL {g} {j} {value}\n")
            f.write("CHI_DELAYED_END\n")
            f.write(block("PRECURSOR_DECAY_CONSTANTS", [decay for _, _, decay in families]))
            f.write(block("PRECURSOR_FRACTIONAL_YIELDS", [part for _, part, _ in families]))
        f.write("TRANSFER_MOMENTS_BEGIN\n")
        for g in range(2):
            for gp in range(2):
                f.write(f"M_GFROM_GTO_VAL 0 {g} {gp} {data['scatter'][g][gp]}\n")
        f.write("TRANSFER_MOMENTS_END\n")
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    os.remove(path)
    return xs


def xs_map(material, fission=False):
    return [{"block_ids": [0], "xs": load_xs(material, fission)}]


def make_problem(grid, sweep_type, fission=False, source=True, time_dependent=False,
                 **acceleration):
    options = {"verbose_inner_iterations": False, "verbose_outer_iterations": False,
               "save_angular_flux": time_dependent}
    if use_gpus and sweep_type == "AAH":
        options["fused_aao_sweep"] = True
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        use_gpus=use_gpus,
        sweep_type=sweep_type,
        time_dependent=time_dependent,
        groupsets=[{
            "groups_from_to": (0, 1),
            "angular_quadrature": GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=4,
                                                           scattering_order=0),
            # The diffusion solves of DSA are iterative, so the preconditioner is not fixed.
            "inner_linear_method": "petsc_fgmres",
            "l_abs_tol": 1.0e-11,
            "l_max_its": 500,
            **acceleration,
        }],
        xs_map=xs_map("A", fission),
        volumetric_sources=[
            VolumetricSource(block_ids=[0], group_strength=SOURCE.tolist())
        ] if source else [],
        boundary_conditions=[{"name": name, "type": "reflecting"}
                             for name in ("xmin", "xmax", "ymin", "ymax")],
        options=options,
    )


def flux_error(problem, exact):
    phi = np.asarray(problem.GetPhiNewLocal()).reshape(-1, 2)
    return comm.allreduce(float(np.max(np.abs(phi / exact - 1.0))), op=MPI.MAX)


def steady_error(grid, sweep_type, **acceleration):
    problem = make_problem(grid, sweep_type, **acceleration)
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    error = flux_error(problem, exact_flux("A"))
    for material in ("B", "A"):
        problem.SetXSMap(xs_map=xs_map(material))
        solver.Execute()
        error = max(error, flux_error(problem, exact_flux(material)))
    return error


def step_error(grid, sweep_type, fission):
    problem = make_problem(grid, sweep_type, fission=fission, time_dependent=True)
    solver = TransientSolver(problem=problem, dt=TIME_STEP, theta=1.0, initial_state="zero",
                             verbose=False)
    solver.Initialize()
    exact, precursors = np.zeros(2), []
    error = 0.0
    for material in ("A", "B", "A"):
        problem.SetXSMap(xs_map=xs_map(material, fission))
        for _ in range(2):
            solver.Advance()
            exact, precursors = exact_step(material, fission, exact, precursors)
            error = max(error, flux_error(problem, exact))
    return error


def k_error(grid, cmfd):
    problem = make_problem(grid, "AAH", fission=True, source=False)
    options = {"acceleration": CMFDAcceleration(problem=problem)} if cmfd else {}
    solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-11, max_iters=500, **options)
    error = 0.0
    for material in ("A", "B", "A"):
        problem.SetXSMap(xs_map=xs_map(material, fission=True))
        solver.Initialize()
        solver.Execute()
        error = max(error, abs(solver.GetEigenvalue() - exact_k(material)))
    return error


if __name__ == "__main__":
    nodes = [0.5 * i for i in range(5)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)

    flux = max(steady_error(grid, sweep_type, **acceleration)
               for sweep_type in ("AAH", "CBC")
               for acceleration in ({}, {"apply_wgdsa": True}, {"apply_tgdsa": True}))
    step, delayed = (max(step_error(grid, sweep_type, fission) for sweep_type in ("AAH", "CBC"))
                     for fission in (False, True))
    k = max(k_error(grid, cmfd) for cmfd in (False, True))
    change = min(np.min(np.abs(exact_flux("B") / exact_flux("A") - 1.0)),
                 abs(exact_k("B") / exact_k("A") - 1.0))

    if comm.rank == 0:
        print(f"XSMAP_FLUX_ERROR={flux:.6e}")
        print(f"XSMAP_STEP_ERROR={step:.6e}")
        print(f"XSMAP_DELAYED_ERROR={delayed:.6e}")
        print(f"XSMAP_K_ERROR={k:.6e}")
        print(f"XSMAP_CHANGE={change:.6e}")
