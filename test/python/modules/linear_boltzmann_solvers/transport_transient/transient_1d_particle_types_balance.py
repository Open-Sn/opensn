#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Timestep inventories per particle species.

Data H2: group 0 a neutron group (sigma_t = 1, self-scatter 0.5, SIGMA_A 0.5), group 1 a photon
group (sigma_t = 0.1, self-scatter 0.02, SIGMA_A 0.08), fed by the neutron-to-photon transfer
0 -> 1 of 0.3, declared in PARTICLE_TYPES, with INV_VELOCITY (0.25, 2.0). A slab [0, 10] cm with
10 cells and reflecting faces is an infinite medium: the flux is uniform, and the theta scheme
with the operator L = diag(sigma_t) - S and V = diag(1 / INV_VELOCITY) gives, per step,
  (V^-1 / (theta dt) + L) phi^{n+theta} = q + V^-1 phi^n / (theta dt),
  phi^{n+1} = (phi^{n+theta} - (1 - theta) phi^n) / theta,
which this input solves by hand (2 x 2). The species tables of a step hold the inventories
sum_{g in s} INV_VELOCITY_g Phi_g at the step's start and end, and the rates at phi^{n+theta}.

Cases:
  H2_T1, H2_T05: zero initial state, a unit source in group 0 switched on at t = 0, three steps
    of dt = 0.5 with theta = 1 and 1/2.
  STEP0: the steady state of the same source, phi = (2, 7.5), continued by a transient
    (initial_state "existing"): the table before the first step, which takes its inventories from
    the stored angular fluxes, has initial and final inventories (5, 150) per unit area; one step
    of theta = 1 follows, which stays stationary.
  STEP0_GS2: STEP0 with each group in its own groupset, (0, 0) and (1, 1), so that the photon
    group is group 0 of the second groupset.
  PREC_T1, PREC_T05: H2 with fission in the neutron group (SIGMA_F 0.08, NU_PROMPT 2.0,
    NU_DELAYED 0.5, CHI_PROMPT and the delayed spectrum (1, 0), one precursor family with decay
    constant 0.5), the H2_T* source and steps. No closed form is used: the inventories and rates
    are judged against the field-function flux integrals of the same run.

Checks (each the largest over the steps of the case):
  TPB_<case>_RESIDUAL_MAX: per species |inventory_residual_s| / max(|initial_s|, |final_s|,
    dt (production_s + inflow_s + |transfer_s|)).
  TPB_<case>_TOTAL_RESIDUAL_MAX: the same for the total table (without the transfer).
  TPB_<case>_TERMS_MAX: per species |predicted_s - dt balance_s| and |actual_s - (final_s -
    initial_s)|, over the scale of RESIDUAL_MAX.
  TPB_<case>_HAND_MAX_ERR (H2_*, STEP0*): the largest relative error (absolute where the value is 0)
    of the species' initial and final inventories, absorption, production and cross-species
    transfer against the hand values.
  TPB_<case>_INTEGRAL_MAX_ERR (PREC_*, STEP0*): the same quantities against the run's flux
    integrals: the inventories sum_g INV_VELOCITY_g Phi_g at the step's start and end, the
    absorption sum_g SIGMA_A_g Phi_g and the photon transfer 0.3 Phi_0 at phi^{n+theta}.
  TPB_<case>_IDENTITY_MAX: the sums over species of the initial and final inventories against
    the totals (relative), of the predicted and actual changes and the residual against the totals
    over the total's scale of RESIDUAL_MAX, and the identities of the rates: the sums of the
    species' production, inflow and outflow against the totals, their absorption less their
    transfers against the total absorption.
  TPB_DICT_LAYOUT: 1 when every typed timestep table has the species (neutron, photon), each with
    exactly the rate keys and the five inventory keys.
The H2_T1 transient logs its tables (compute_balance=True); the log checks read the inventory
lines of the species blocks of its first step.
"""

import math
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver, TransientSolver
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
    from pyopensn.logvol import RPPLogicalVolume

SPECIES = ("neutron", "photon")
RATE_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
             "cross_species_transfer_rate", "balance"}
INVENTORY_KEYS = {"initial_inventory", "final_inventory", "predicted_inventory_change",
                  "actual_inventory_change", "inventory_residual"}
SIGMA_T = (1.0, 0.1)
SIGMA_A = (0.5, 0.08)
SELF = (0.5, 0.02)
TRANSFER = 0.3
INV_VEL = (0.25, 2.0)
SOURCE = (1.0, 0.0)
LENGTH = 10.0
DT = 0.5
NUM_STEPS = 3


def xs_text(fission):
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1"]
    if fission:
        lines.append("NUM_PRECURSORS 1")
    lines += ["PARTICLE_TYPES_BEGIN", "0 neutron", "1 photon", "PARTICLE_TYPES_END"]

    def block(name, values):
        lines.append(f"{name}_BEGIN")
        lines.extend(f"{g} {v!r}" for g, v in enumerate(values))
        lines.append(f"{name}_END")

    block("SIGMA_T", SIGMA_T)
    block("SIGMA_A", SIGMA_A)
    block("INV_VELOCITY", INV_VEL)
    if fission:
        block("SIGMA_F", (0.08, 0.0))
        block("NU_PROMPT", (2.0, 0.0))
        block("NU_DELAYED", (0.5, 0.0))
        block("CHI_PROMPT", (1.0, 0.0))
        lines += ["CHI_DELAYED_BEGIN", "G_PRECURSOR_VAL 0 0 1.0", "G_PRECURSOR_VAL 1 0 0.0",
                  "CHI_DELAYED_END"]
        block("PRECURSOR_DECAY_CONSTANTS", (0.5,))
        block("PRECURSOR_FRACTIONAL_YIELDS", (1.0,))
    lines += ["TRANSFER_MOMENTS_BEGIN",
              f"M_GFROM_GTO_VAL 0 0 0 {SELF[0]!r}",
              f"M_GFROM_GTO_VAL 0 0 1 {TRANSFER!r}",
              f"M_GFROM_GTO_VAL 0 1 1 {SELF[1]!r}",
              "TRANSFER_MOMENTS_END"]
    return "\n".join(lines) + "\n"


def load_xs(tag, fission):
    # Each rank reads its own copy of the file.
    path = f"transient_1d_particle_types_balance_{tag}_r{rank}.xs"
    with open(path, "w") as f:
        f.write(xs_text(fission))
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def slab_problem(xs, fission, time_dependent, split_groupsets=False):
    nodes = [LENGTH * i / 10 for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    options = {
        "save_angular_flux": True,
        "verbose_inner_iterations": False,
        "verbose_outer_iterations": False,
    }
    if fission:
        options["use_precursors"] = True
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        time_dependent=time_dependent,
        groupsets=[
            {
                "groups_from_to": groups,
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=8, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 1000,
                "gmres_restart_interval": 30,
            }
            for groups in ([(0, 0), (1, 1)] if split_groupsets else [(0, 1)])
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=list(SOURCE))],
        boundary_conditions=[
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
        ],
        options=options,
    )


def flux_integrals(problem):
    """Integral of each group's scalar flux over the whole slab."""
    phi = problem.GetScalarFluxFieldFunction(only_scalar_flux=True)
    values = []
    for g in range(2):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("sum")
        ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
        ffi.AddFieldFunction(phi[g])
        ffi.Execute()
        values.append(ffi.GetValue())
    return values


def hand_step(phi, theta):
    """One theta step of the uniform H2 flux (per unit volume): phi^{n+theta}, phi^{n+1}."""
    a0 = INV_VEL[0] / (theta * DT)
    a1 = INV_VEL[1] / (theta * DT)
    p0 = (SOURCE[0] + a0 * phi[0]) / (a0 + SIGMA_T[0] - SELF[0])
    p1 = (SOURCE[1] + a1 * phi[1] + TRANSFER * p0) / (a1 + SIGMA_T[1] - SELF[1])
    end = tuple((p - (1.0 - theta) * f) / theta for p, f in zip((p0, p1), phi))
    return (p0, p1), end


def expected(phi_start, phi_theta, phi_end):
    """Species values from group flux integrals at the step's start, theta point and end."""
    return {
        "neutron": {
            "initial_inventory": INV_VEL[0] * phi_start[0],
            "final_inventory": INV_VEL[0] * phi_end[0],
            "absorption_rate": SIGMA_A[0] * phi_theta[0],
            "cross_species_transfer_rate": 0.0,
        },
        "photon": {
            "initial_inventory": INV_VEL[1] * phi_start[1],
            "final_inventory": INV_VEL[1] * phi_end[1],
            "absorption_rate": SIGMA_A[1] * phi_theta[1],
            "cross_species_transfer_rate": TRANSFER * phi_theta[0],
        },
    }


def err(value, ref):
    """Relative error where ref is nonzero, absolute error where it is zero; NaN gives inf."""
    d = abs(value - ref) / abs(ref) if ref != 0.0 else abs(value)
    return d if math.isfinite(d) else math.inf


def finite_max(values):
    return max(v if math.isfinite(v) else math.inf for v in values)


def compare(table, ref):
    species = table.get("species", {})
    errors = []
    for name, values in ref.items():
        if name not in species:
            return math.inf
        for key, value in values.items():
            errors.append(err(species[name][key], value))
    return finite_max(errors)


def scale(t, transfer=True):
    gain = t["production_rate"] + t["inflow_rate"]
    if transfer:
        gain += abs(t["cross_species_transfer_rate"])
    return max(abs(t["initial_inventory"]), abs(t["final_inventory"]), DT * gain)


def residual_max(table):
    species = table.get("species", {})
    if not species:
        return math.inf
    return finite_max([abs(t["inventory_residual"]) / scale(t) for t in species.values()])


def terms_max(table):
    values = []
    for t in table.get("species", {}).values():
        values.append(abs(t["predicted_inventory_change"] - DT * t["balance"]) / scale(t))
        values.append(abs(t["actual_inventory_change"]
                          - (t["final_inventory"] - t["initial_inventory"])) / scale(t))
    return finite_max(values) if values else math.inf


def identity_max(table):
    rows = list(table.get("species", {}).values())
    if not rows:
        return math.inf
    values = [err(sum(t[k] for t in rows), table[k])
              for k in ("initial_inventory", "final_inventory", "production_rate",
                        "inflow_rate", "outflow_rate")]
    # The changes and the residual can vanish: judged on the scale of the total's residual.
    for k in ("predicted_inventory_change", "actual_inventory_change", "inventory_residual"):
        values.append(abs(sum(t[k] for t in rows) - table[k]) / scale(table, transfer=False))
    values.append(err(sum(t["absorption_rate"] for t in rows)
                      - sum(t["cross_species_transfer_rate"] for t in rows),
                      table["absorption_rate"]))
    return finite_max(values)


def layout(table):
    species = table.get("species", {})
    return list(species) == list(SPECIES) and all(
        set(t) == RATE_KEYS | INVENTORY_KEYS for t in species.values())


def judge(case, tables, out, hand=None, integral=None):
    out.append(f"TPB_{case}_RESIDUAL_MAX={finite_max([residual_max(t) for t in tables]):.6e}")
    total = finite_max([abs(t["inventory_residual"]) / scale(t, transfer=False) for t in tables])
    out.append(f"TPB_{case}_TOTAL_RESIDUAL_MAX={total:.6e}")
    out.append(f"TPB_{case}_TERMS_MAX={finite_max([terms_max(t) for t in tables]):.6e}")
    if hand is not None:
        out.append(f"TPB_{case}_HAND_MAX_ERR={hand:.6e}")
    if integral is not None:
        out.append(f"TPB_{case}_INTEGRAL_MAX_ERR={integral:.6e}")
    out.append(f"TPB_{case}_IDENTITY_MAX={finite_max([identity_max(t) for t in tables]):.6e}")


def h2_case(theta, log_balance):
    problem = slab_problem(load_xs(f"h2_{theta}", False), False, True)
    solver = TransientSolver(problem=problem, initial_state="zero", dt=DT, theta=theta,
                             stop_time=NUM_STEPS * DT, verbose=False,
                             compute_balance=log_balance)
    solver.Initialize()
    tables = []
    errors = []
    phi = (0.0, 0.0)
    for _ in range(NUM_STEPS):
        solver.Advance()
        table = solver.ComputeBalanceTable()
        tables.append(table)
        phi_theta, phi_end = hand_step(phi, theta)
        ref = expected(*[tuple(LENGTH * v for v in p) for p in (phi, phi_theta, phi_end)])
        ref["neutron"]["production_rate"] = LENGTH * SOURCE[0]
        ref["photon"]["production_rate"] = 0.0
        errors.append(compare(table, ref))
        phi = phi_end
    return tables, finite_max(errors)


def step0_case(split_groupsets):
    problem = slab_problem(load_xs(f"step0_{int(split_groupsets)}", False), False, False,
                           split_groupsets)
    steady = SteadyStateSourceSolver(problem=problem)
    steady.Initialize()
    steady.Execute()
    problem.SetTimeDependentMode()
    solver = TransientSolver(problem=problem, initial_state="existing", dt=DT, theta=1.0,
                             stop_time=1.0e9, verbose=False)
    solver.Initialize()
    phi_int = flux_integrals(problem)
    # The table before the first step: inventories from the stored angular fluxes.
    first = solver.ComputeBalanceTable()
    hand = {
        "neutron": {"initial_inventory": 5.0, "final_inventory": 5.0, "absorption_rate": 10.0,
                    "production_rate": 10.0, "cross_species_transfer_rate": 0.0},
        "photon": {"initial_inventory": 150.0, "final_inventory": 150.0, "absorption_rate": 6.0,
                   "production_rate": 0.0, "cross_species_transfer_rate": 6.0},
    }
    hand_err = compare(first, hand)
    integral_err = compare(first, expected(phi_int, phi_int, phi_int))
    solver.Advance()
    phi_end = flux_integrals(problem)
    second = solver.ComputeBalanceTable()
    hand_err = max(hand_err, compare(second, hand))
    integral_err = max(integral_err, compare(second, expected(phi_int, phi_end, phi_end)))
    return [first, second], hand_err, integral_err


def prec_case(theta):
    problem = slab_problem(load_xs(f"prec_{theta}", True), True, True)
    solver = TransientSolver(problem=problem, initial_state="zero", dt=DT, theta=theta,
                             stop_time=NUM_STEPS * DT, verbose=False)
    solver.Initialize()
    tables = []
    errors = []
    phi = flux_integrals(problem)
    for _ in range(NUM_STEPS):
        solver.Advance()
        phi_end = flux_integrals(problem)
        phi_theta = [theta * e + (1.0 - theta) * s for s, e in zip(phi, phi_end)]
        table = solver.ComputeBalanceTable()
        tables.append(table)
        errors.append(compare(table, expected(phi, phi_theta, phi_end)))
        phi = phi_end
    return tables, finite_max(errors)


if __name__ == "__main__":
    out = []
    every = []
    for case, theta in (("H2_T1", 1.0), ("H2_T05", 0.5)):
        tables, hand = h2_case(theta, log_balance=(case == "H2_T1"))
        every += tables
        judge(case, tables, out, hand=hand)
    for case, split in (("STEP0", False), ("STEP0_GS2", True)):
        tables, hand, integral = step0_case(split)
        every += tables
        judge(case, tables, out, hand=hand, integral=integral)
    for case, theta in (("PREC_T1", 1.0), ("PREC_T05", 0.5)):
        tables, integral = prec_case(theta)
        every += tables
        judge(case, tables, out, integral=integral)
    out.append(f"TPB_DICT_LAYOUT={int(all(layout(t) for t in every))}")

    if rank == 0:
        for table in every:
            print(f"TPB_TABLE {table!r}")
        for line in out:
            print(line)
