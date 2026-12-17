#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
BDF2 time steps in an infinite medium.

A 1D slab with reflecting faces is an infinite medium: the flux is flat for any quadrature and mesh,
so the transport equation reduces to the ODE system

  V^-1 dphi/dt = -(L - F_p) phi + sum_j chi_j lambda_j C_j + q(t),
  dC_j/dt = gamma_j (nu_d sigma_f)^T phi - lambda_j C_j,

with L = diag(sigma_t) - S. Two groups with upscatter and two precursor families, as in
transient_delayed_production_infinite_medium.py, with sigma_f scaled to a subcritical medium.

  recurrence: numpy marches the system with the textbook variable-step BDF2 formula,
    (1 + 2 w)/(1 + w) x^{n+1} - (1 + w) x^n + w^2/(1 + w) x^{n-1} = dt M^-1 f(x^{n+1}, t^{n+1}),
    w = dt_n / dt_{n-1}, and backward Euler for the first step. The source is on for
    t in [0, 0.32]. With the steps below, the third step ends at t = 0.35, and t^n + theta_n dt =
    0.294 lies in the window, so a source evaluated anywhere but at t^{n+1} fails the check. The
    steps are taken with Advance and SetTimeStep, step ratios 1, 1.5, 1/3, 2.4 and 5/3, and with
    Execute, whose last step is shortened to reach stop_time.
  balance: after each Advance, the balance table must close (inventory_residual = 0) and its
    initial inventory must be the final inventory of the previous step.
  order: a one-group pure absorber started from zero with a constant source has
    phi(t) = q/sigma (1 - exp(-v sigma t)). The errors at t = 1 for dt = 0.2, 0.1, 0.05 give the
    observed order of accuracy, which must be 2.
  failed step: after steps 0.1 and 0.1, a step of 1e-10 raises an error from the source strength
    function. The solver must keep the state at t = 0.2, and, since the previous level is lost, the
    retried step of 0.1 is a backward-Euler step, followed by a BDF2 step of 0.1. Recovering
    psi^{n-1} from the starting state of the failed step, (1 + w) psi^n - w psi^{n-1} with
    w = 1e-18, would give psi^{n-1} = 0.
  errors: theta given with time_scheme="bdf2", SetTheta on a BDF2 solver, and a step that grows by
    a factor of 1 + sqrt(2) or more must be rejected.

The input variables use_gpus (default False) and sweep_type (default "AAH") select the sweeps.

Checks:
  BDF2_INF_RECURRENCE_MAX_REL_ERR: max over steps, nodes and groups of
    |phi - phi_ref| / max phi_ref.
  BDF2_INF_EXECUTE_MAX_REL_ERR: the same for the Execute steps.
  BDF2_INF_FAILED_STEP_MAX_REL_ERR: the same for the steps after the failed step, and the change of
    the flux by the failed step.
  BDF2_INF_FAILED_STEP_RAISED: 1 if the failed step raised an error.
  BDF2_INF_BALANCE_MAX_REL_RESIDUAL: max |inventory_residual| / final_inventory.
  BDF2_INF_BALANCE_MAX_INITIAL_MISMATCH: max |initial_inventory / previous final_inventory - 1|.
  BDF2_INF_ORDER_MIN: the smaller of the two observed orders.
  BDF2_INF_REJECTED: 1 if all three errors were raised.
"""

import math
import os
import sys
import numpy as np

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank
size = comm.size

_mpi_ops = {"sum": MPI.SUM, "max": MPI.MAX, "min": MPI.MIN}


def MPIAllReduce(value, op="sum"):
    return comm.allreduce(value, op=_mpi_ops[op])


if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.source import VolumetricSource
    from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver

NUM_GROUPS = 2
# (from-group, to-group, value), with upscatter
TRANSFERS = [(0, 0, 0.6), (0, 1, 0.25), (1, 1, 1.5), (1, 0, 0.02)]
MEDIUM = {
    "sigma_t": [1.0, 2.0],
    "sigma_f": [0.03, 0.15],
    "nu_prompt": [2.5, 2.4],
    "nu_delayed": [0.05, 0.04],
    "chi_prompt": [0.9, 0.1],
    "inv_velocity": [0.1, 1.0],
    # (emission spectrum, fractional yield, decay constant)
    "families": [([0.5, 0.5], 0.4, 0.5), ([0.1, 0.9], 0.6, 3.0)],
}
SOURCE = [1.0, 0.5]
SOURCE_END = 0.32


def load_xs(tag):
    """Writes the medium as an OpenSn cross-section file and loads it."""
    families = MEDIUM["families"]
    lines = [f"NUM_GROUPS {NUM_GROUPS}", "NUM_MOMENTS 1", f"NUM_PRECURSORS {len(families)}"]

    def block(name, values):
        lines.append(f"{name}_BEGIN")
        lines.extend(f"{g} {v!r}" for g, v in enumerate(values))
        lines.append(f"{name}_END")

    absorption = list(MEDIUM["sigma_t"])
    for gf, _, v in TRANSFERS:
        absorption[gf] -= v
    block("SIGMA_T", MEDIUM["sigma_t"])
    block("SIGMA_A", absorption)
    block("SIGMA_F", MEDIUM["sigma_f"])
    block("NU_PROMPT", MEDIUM["nu_prompt"])
    block("NU_DELAYED", MEDIUM["nu_delayed"])
    block("CHI_PROMPT", MEDIUM["chi_prompt"])
    block("INV_VELOCITY", MEDIUM["inv_velocity"])
    lines.append("CHI_DELAYED_BEGIN")
    for j, (spectrum, _, _) in enumerate(families):
        lines.extend(f"G_PRECURSOR_VAL {g} {j} {v!r}" for g, v in enumerate(spectrum))
    lines.append("CHI_DELAYED_END")
    block("PRECURSOR_DECAY_CONSTANTS", [decay for _, _, decay in families])
    block("PRECURSOR_FRACTIONAL_YIELDS", [yld for _, yld, _ in families])
    lines.append("TRANSFER_MOMENTS_BEGIN")
    lines.extend(f"M_GFROM_GTO_VAL 0 {gf} {gt} {v!r}" for gf, gt, v in TRANSFERS)
    lines.append("TRANSFER_MOMENTS_END")

    path = f"transient_bdf2_infinite_medium_{tag}_r{rank}.xs"
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    os.remove(path)
    return xs


def build_problem(xs, num_groups, source, source_end, strength_function=None):
    nodes = [0.25 * i for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        use_gpus=globals().get("use_gpus", False),
        sweep_type=globals().get("sweep_type", "AAH"),
        num_groups=num_groups,
        time_dependent=True,
        groupsets=[
            {
                "groups_from_to": [0, num_groups - 1],
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 200,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[
            VolumetricSource(
                block_ids=[0], group_strength=source, start_time=0.0, end_time=source_end
            )
            if strength_function is None
            else VolumetricSource(block_ids=[0], strength_function=strength_function)
        ],
        boundary_conditions=[
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
        ],
        options={
            "save_angular_flux": True,
            "use_precursors": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


def group_flux(problem, num_groups):
    """The scalar flux by node and group."""
    return np.array(problem.GetPhiNewLocal()).reshape(-1, num_groups)


def max_rel_err(phi, phi_ref):
    """max |phi - phi_ref| / max phi_ref over all ranks, nodes and groups."""
    local = float(np.max(np.abs(phi - phi_ref))) if phi.size else 0.0
    return MPIAllReduce(local, "max") / float(np.max(np.abs(phi_ref)))


def reference_steps(dts, backward_euler_steps=(0,)):
    """
    The fluxes after each step of the textbook variable-step BDF2 method, from zero. The steps with
    the indices in backward_euler_steps are backward-Euler steps.
    """
    families = MEDIUM["families"]
    num_families = len(families)
    S = np.zeros((NUM_GROUPS, NUM_GROUPS))
    for gf, gt, v in TRANSFERS:
        S[gt, gf] = v
    sigma_f = np.array(MEDIUM["sigma_f"])
    F_p = np.outer(MEDIUM["chi_prompt"], np.array(MEDIUM["nu_prompt"]) * sigma_f)
    nusf_d = np.array(MEDIUM["nu_delayed"]) * sigma_f
    L = np.diag(MEDIUM["sigma_t"]) - S

    # M x' = -A x + b(t) for x = (phi, C)
    n = NUM_GROUPS + num_families
    M = np.diag(list(MEDIUM["inv_velocity"]) + [1.0] * num_families)
    A = np.zeros((n, n))
    A[:NUM_GROUPS, :NUM_GROUPS] = L - F_p
    for j, (spectrum, yld, decay) in enumerate(families):
        A[:NUM_GROUPS, NUM_GROUPS + j] = -decay * np.array(spectrum)
        A[NUM_GROUPS + j, :NUM_GROUPS] = -yld * nusf_d
        A[NUM_GROUPS + j, NUM_GROUPS + j] = decay

    x_prev = np.zeros(n)
    x = np.zeros(n)
    t = 0.0
    dt_prev = 0.0
    fluxes = []
    for dt in dts:
        t += dt
        b = np.zeros(n)
        if t <= SOURCE_END:
            b[:NUM_GROUPS] = SOURCE
        if len(fluxes) in backward_euler_steps:
            a0, a1, a2 = 1.0, -1.0, 0.0
        else:
            w = dt / dt_prev
            a0, a1, a2 = (1.0 + 2.0 * w) / (1.0 + w), -(1.0 + w), w * w / (1.0 + w)
        x_next = np.linalg.solve(a0 * M + dt * A, M @ (-a1 * x - a2 * x_prev) + dt * b)
        x_prev, x = x, x_next
        dt_prev = dt
        fluxes.append(x[:NUM_GROUPS].copy())
    return fluxes


def rejected(action):
    try:
        action()
    except Exception:
        return True
    return False


if __name__ == "__main__":
    results = {}

    # Recurrence and balance, with Advance and variable steps
    dts = [0.1, 0.1, 0.15, 0.05, 0.12, 0.2]
    problem = build_problem(load_xs("advance"), NUM_GROUPS, SOURCE, SOURCE_END)
    transient = TransientSolver(
        problem=problem, dt=dts[0], stop_time=10.0, time_scheme="bdf2", initial_state="zero",
        verbose=False,
    )
    transient.Initialize()
    err = 0.0
    residual = 0.0
    mismatch = 0.0
    previous_final = None
    for dt, phi_ref in zip(dts, reference_steps(dts)):
        transient.SetTimeStep(dt)
        transient.Advance()
        phi = group_flux(problem, NUM_GROUPS)
        err = max(err, max_rel_err(phi, np.broadcast_to(phi_ref, phi.shape)))
        table = transient.ComputeBalanceTable()
        residual = max(residual, abs(table["inventory_residual"]) / table["final_inventory"])
        if previous_final is not None:
            mismatch = max(mismatch, abs(table["initial_inventory"] / previous_final - 1.0))
        previous_final = table["final_inventory"]
    results["RECURRENCE_MAX_REL_ERR"] = err
    results["BALANCE_MAX_REL_RESIDUAL"] = residual
    results["BALANCE_MAX_INITIAL_MISMATCH"] = mismatch

    # Execute: steps 0.2, 0.2, then 0.05 to reach stop_time
    problem = build_problem(load_xs("execute"), NUM_GROUPS, SOURCE, SOURCE_END)
    transient = TransientSolver(
        problem=problem, dt=0.2, stop_time=0.45, time_scheme="bdf2", initial_state="zero",
        verbose=False,
    )
    transient.Initialize()
    transient.Execute()
    phi = group_flux(problem, NUM_GROUPS)
    phi_ref = reference_steps([0.2, 0.2, 0.05])[-1]
    results["EXECUTE_MAX_REL_ERR"] = max_rel_err(phi, np.broadcast_to(phi_ref, phi.shape))

    # A failed step keeps the state, and the retried step is a backward-Euler step
    fail = {"now": False}

    def strength(group, time):
        if fail["now"]:
            raise RuntimeError("Planned failure of a time step")
        return SOURCE[group] if time <= SOURCE_END else 0.0

    problem = build_problem(load_xs("failed"), NUM_GROUPS, SOURCE, SOURCE_END, strength)
    transient = TransientSolver(
        problem=problem, dt=0.1, stop_time=10.0, time_scheme="bdf2", initial_state="zero",
        verbose=False,
    )
    transient.Initialize()
    transient.Advance()
    transient.Advance()
    phi_before = group_flux(problem, NUM_GROUPS)
    fail["now"] = True
    transient.SetTimeStep(1.0e-10)
    raised = rejected(transient.Advance)
    fail["now"] = False
    err = max_rel_err(group_flux(problem, NUM_GROUPS), phi_before)
    transient.SetTimeStep(0.1)
    reference = reference_steps([0.1] * 4, backward_euler_steps=(0, 2))
    for phi_ref in reference[2:]:
        transient.Advance()
        phi = group_flux(problem, NUM_GROUPS)
        err = max(err, max_rel_err(phi, np.broadcast_to(phi_ref, phi.shape)))
    results["FAILED_STEP_MAX_REL_ERR"] = err
    results["FAILED_STEP_RAISED"] = int(raised)

    # Order of accuracy against the exact solution of a pure absorber
    sigma_t, velocity, q, end_time = 1.0, 1.0, 1.0, 1.0
    phi_exact = q / sigma_t * (1.0 - math.exp(-velocity * sigma_t * end_time))
    errors = []
    for dt in (0.2, 0.1, 0.05):
        absorber = MultiGroupXS()
        absorber.CreateSimpleOneGroup(sigma_t, 0.0, velocity)
        problem = build_problem(absorber, 1, [q], 1.0e9)
        transient = TransientSolver(
            problem=problem, dt=dt, stop_time=end_time, time_scheme="bdf2",
            initial_state="zero", verbose=False,
        )
        transient.Initialize()
        transient.Execute()
        phi = group_flux(problem, 1)
        errors.append(max_rel_err(phi, np.full(phi.shape, phi_exact)))
    results["ORDER_MIN"] = min(
        math.log2(errors[0] / errors[1]), math.log2(errors[1] / errors[2])
    )

    # Rejected uses
    problem = build_problem(load_xs("errors"), NUM_GROUPS, SOURCE, SOURCE_END)
    with_theta = TransientSolver(
        problem=problem, dt=0.1, time_scheme="bdf2", theta=0.5, initial_state="zero"
    )
    transient = TransientSolver(
        problem=problem, dt=0.1, stop_time=10.0, time_scheme="bdf2", initial_state="zero",
        verbose=False,
    )
    transient.Initialize()
    transient.Advance()
    transient.SetTimeStep(0.1 * (1.0 + math.sqrt(2.0)))
    all_rejected = (
        rejected(with_theta.Initialize)
        and rejected(lambda: transient.SetTheta(0.5))
        and rejected(transient.Advance)
    )
    results["REJECTED"] = int(all_rejected)

    if rank == 0:
        for key, value in results.items():
            print(f"BDF2_INF_{key}={value:.10e}")
