#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
BDF2 timestep inventories per particle species.

A BDF2 step of size dt after a step of size dt_prev, with omega = dt / dt_prev,
theta_n = (1 + omega) / (1 + 2 omega) and w = omega^2 / (1 + 2 omega), is a backward-Euler solve of
size theta_n dt from the starting state N_hat = (1 + w) N^n - w N^{n-1}. Its balance table reports
the change from N^n: the predicted change is theta_n dt balance + w (N^n - N^{n-1}). Each species
table must do the same from the inventory of its own groups, so that, under BDF2 as under the theta
scheme, the species' initial inventories, predicted changes, actual changes and residuals sum to
the total's. The first step of a BDF2 transient is a backward-Euler step (w = 0).

Cases:
  INF_CONST, INF_VAR: data H2 (group 0 a neutron group, sigma_t = 1, self-scatter 0.5, SIGMA_A 0.5;
    group 1 a photon group, sigma_t = 0.1, self-scatter 0.02, SIGMA_A 0.08; the transfer 0 -> 1 of
    0.3; INV_VELOCITY (0.25, 2.0)) on a slab [0, 10] cm of 10 cells with reflecting faces, an
    infinite medium. A unit source in group 0 is switched on at t = 0 from a zero state. The
    uniform flux follows the BDF2 recurrence, which this input solves by hand (2 x 2): four steps
    of dt = 0.5 (INF_CONST), and the steps 0.5, 0.25, 0.5, 0.8, 0.3 (INF_VAR, ratios 1/2, 2, 1.6,
    3/8).
  VAC_VAR: three groups, 0 and 1 neutron groups (0 -> 1 within the species), 2 a photon group fed
    by both, no SIGMA_A (absorption from the same-species rule), INV_VELOCITY (0.25, 1.0, 2.0), in
    the groupsets (0, 0) and (1, 2), so that the neutron species spans both groupsets. A slab
    [0, 10] cm of 20 cells with vacuum faces is brought to the steady state of a source in groups
    0 and 1, the source is removed and the flux decays over the steps 0.2, 0.3, 0.1, 0.24, 0.4
    (ratios 1.5, 1/3, 2.4, 5/3). No closed form: the inventories are judged against the
    field-function flux integrals of the same run.
  BE: the first step of VAC_VAR (dt = 0.2, from the steady state) taken by a second problem with the
    theta scheme at theta = 1, backward Euler. The two tables must be equal bit for bit.

Checks (each the largest over the steps of the case; scale = max(|initial_s|, |final_s|,
dt (production_s + inflow_s + |transfer_s|))):
  TPBDF_<case>_RESIDUAL_MAX: per species |inventory_residual_s| / scale.
  TPBDF_<case>_TOTAL_RESIDUAL_MAX: the same for the total table (without the transfer).
  TPBDF_<case>_TERMS_MAX: per species |actual_s - (final_s - initial_s)| and
    |inventory_residual_s - (actual_s - predicted_s)| over the scale.
  TPBDF_<case>_HISTORY_MAX_ERR: per species |predicted_s - theta_n dt balance_s
    - w (N^n_s - N^{n-1}_s)| over the scale, with N^n_s and N^{n-1}_s from the hand recurrence (INF)
    or the flux integrals (VAC).
  TPBDF_<case>_HAND_MAX_ERR (INF): the largest relative error of the species' initial and final
    inventories, absorption, production and cross-species transfer against the hand values.
  TPBDF_<case>_INTEGRAL_MAX_ERR (VAC): the species' initial and final inventories against
    sum_{g in s} INV_VELOCITY_g Phi_g of the flux integrals at the step's start and end.
  TPBDF_<case>_IDENTITY_MAX: the sums over species of the initial and final inventories against the
    totals (relative), of the predicted and actual changes and the residual against the totals over
    the total's scale, and the identities of the rates.
  TPBDF_NONTRIVIAL: 1 when in every case some step has a history term |w (N^n_s - N^{n-1}_s)| above
    1e-2 of its scale, so the checks above see the history term.
  TPBDF_BE_EQUAL: 1 when the BDF2 table of the first step equals the theta = 1 table bit for bit.
  TPBDF_DICT_LAYOUT: 1 when every table has the species in group order, each with exactly the rate
    keys and the five inventory keys.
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
LENGTH = 10.0
AGS = {"ags_tolerance": 1.0e-12, "max_ags_iterations": 100}

# H2, the infinite-medium data
H2_SIGMA_T = (1.0, 0.1)
H2_SIGMA_A = (0.5, 0.08)
H2_SELF = (0.5, 0.02)
H2_TRANSFER = 0.3
H2_INV_VEL = (0.25, 2.0)
H2_SOURCE = (1.0, 0.0)
INF_CONST_STEPS = (0.5, 0.5, 0.5, 0.5)
INF_VAR_STEPS = (0.5, 0.25, 0.5, 0.8, 0.3)

# The three-group decay data
V3_SIGMA_T = (1.0, 0.8, 0.1)
V3_TRANSFERS = ((0, 0, 0.3), (0, 1, 0.4), (0, 2, 0.1), (1, 1, 0.5), (1, 2, 0.05), (2, 2, 0.02))
V3_SPECIES = ("neutron", "neutron", "photon")
V3_INV_VEL = (0.25, 1.0, 2.0)
V3_SOURCE = (1.0, 0.5, 0.0)
VAC_STEPS = (0.2, 0.3, 0.1, 0.24, 0.4)


def block(lines, name, values):
    lines.append(f"{name}_BEGIN")
    lines.extend(f"{g} {v!r}" for g, v in enumerate(values))
    lines.append(f"{name}_END")


def h2_text():
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1",
             "PARTICLE_TYPES_BEGIN", "0 neutron", "1 photon", "PARTICLE_TYPES_END"]
    block(lines, "SIGMA_T", H2_SIGMA_T)
    block(lines, "SIGMA_A", H2_SIGMA_A)
    block(lines, "INV_VELOCITY", H2_INV_VEL)
    lines += ["TRANSFER_MOMENTS_BEGIN",
              f"M_GFROM_GTO_VAL 0 0 0 {H2_SELF[0]!r}",
              f"M_GFROM_GTO_VAL 0 0 1 {H2_TRANSFER!r}",
              f"M_GFROM_GTO_VAL 0 1 1 {H2_SELF[1]!r}",
              "TRANSFER_MOMENTS_END"]
    return "\n".join(lines) + "\n"


def v3_text():
    lines = ["NUM_GROUPS 3", "NUM_MOMENTS 1", "PARTICLE_TYPES_BEGIN"]
    lines += [f"{g} {s}" for g, s in enumerate(V3_SPECIES)]
    lines.append("PARTICLE_TYPES_END")
    block(lines, "SIGMA_T", V3_SIGMA_T)
    block(lines, "INV_VELOCITY", V3_INV_VEL)
    lines.append("TRANSFER_MOMENTS_BEGIN")
    lines += [f"M_GFROM_GTO_VAL 0 {f} {t} {v!r}" for f, t, v in V3_TRANSFERS]
    lines.append("TRANSFER_MOMENTS_END")
    return "\n".join(lines) + "\n"


def load_xs(tag, text):
    # Each rank reads its own copy of the file.
    path = f"transient_1d_particle_types_bdf2_balance_{tag}_r{rank}.xs"
    with open(path, "w") as f:
        f.write(text)
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def slab_problem(xs, num_groups, num_cells, groupsets, source, faces, time_dependent):
    nodes = [LENGTH * i / num_cells for i in range(num_cells + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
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
            for groups in groupsets
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=list(source))],
        boundary_conditions=[
            {"name": "zmin", "type": faces},
            {"name": "zmax", "type": faces},
        ],
        options={
            "save_angular_flux": True,
            "deterministic_sweeps": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


def flux_integrals(problem, num_groups):
    """Integral of each group's scalar flux over the whole slab."""
    phi = problem.GetScalarFluxFieldFunction(only_scalar_flux=True)
    values = []
    for g in range(num_groups):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("sum")
        ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
        ffi.AddFieldFunction(phi[g])
        ffi.Execute()
        values.append(ffi.GetValue())
    return values


def bdf2_coefficients(dt, dt_prev):
    """theta_n and w of a BDF2 step; the first step (dt_prev None) is backward Euler."""
    if dt_prev is None:
        return 1.0, 0.0
    omega = dt / dt_prev
    return (1.0 + omega) / (1.0 + 2.0 * omega), omega * omega / (1.0 + 2.0 * omega)


def h2_hand_step(start, theta_dt):
    """Backward-Euler solve of size theta_dt of the uniform H2 flux from the starting state."""
    a0 = H2_INV_VEL[0] / theta_dt
    a1 = H2_INV_VEL[1] / theta_dt
    p0 = (H2_SOURCE[0] + a0 * start[0]) / (a0 + H2_SIGMA_T[0] - H2_SELF[0])
    p1 = (H2_SOURCE[1] + a1 * start[1] + H2_TRANSFER * p0) / (a1 + H2_SIGMA_T[1] - H2_SELF[1])
    return (p0, p1)


def h2_inventory(phi):
    """Inventory per species of the uniform H2 flux phi (per unit volume) over the slab."""
    return {s: LENGTH * H2_INV_VEL[g] * phi[g] for g, s in enumerate(SPECIES)}


def err(value, ref):
    """Relative error where ref is nonzero, absolute error where it is zero; NaN gives inf."""
    d = abs(value - ref) / abs(ref) if ref != 0.0 else abs(value)
    return d if math.isfinite(d) else math.inf


def finite_max(values):
    return max(v if math.isfinite(v) else math.inf for v in values) if values else math.inf


def scale(t, dt, transfer=True):
    gain = t["production_rate"] + t["inflow_rate"]
    if transfer:
        gain += abs(t["cross_species_transfer_rate"])
    return max(abs(t["initial_inventory"]), abs(t["final_inventory"]), dt * gain)


def species_of(table):
    return table.get("species", {})


class Step:
    """A step's table with its size, its BDF2 coefficients and the inventories N^{n-1}_s, N^n_s,
    N^{n+1}_s per species (hand or flux integrals)."""

    def __init__(self, table, dt, dt_prev, previous, initial, final):
        self.table = table
        self.dt = dt
        self.theta_n, self.w = bdf2_coefficients(dt, dt_prev)
        self.previous = previous
        self.initial = initial
        self.final = final


def residual_max(steps):
    values = []
    for st in steps:
        species = species_of(st.table)
        if not species:
            return math.inf
        values += [abs(t["inventory_residual"]) / scale(t, st.dt) for t in species.values()]
    return finite_max(values)


def total_residual_max(steps):
    return finite_max([abs(st.table["inventory_residual"]) / scale(st.table, st.dt, False)
                       for st in steps])


def terms_max(steps):
    values = []
    for st in steps:
        species = species_of(st.table)
        if not species:
            return math.inf
        for t in species.values():
            s = scale(t, st.dt)
            values.append(abs(t["actual_inventory_change"]
                              - (t["final_inventory"] - t["initial_inventory"])) / s)
            values.append(abs(t["inventory_residual"]
                              - (t["actual_inventory_change"] - t["predicted_inventory_change"]))
                          / s)
    return finite_max(values)


def history_max_err(steps):
    values = []
    for st in steps:
        species = species_of(st.table)
        if set(species) != set(SPECIES):
            return math.inf
        for name, t in species.items():
            history = st.w * (st.initial[name] - st.previous[name])
            expected = st.theta_n * st.dt * t["balance"] + history
            values.append(abs(t["predicted_inventory_change"] - expected) / scale(t, st.dt))
    return finite_max(values)


def history_term_max(steps):
    """The largest history term over the species' scales: the history the checks see."""
    values = [0.0]
    for st in steps:
        for name, t in species_of(st.table).items():
            values.append(abs(st.w * (st.initial[name] - st.previous[name])) / scale(t, st.dt))
    return finite_max(values)


def inventory_max_err(steps):
    values = []
    for st in steps:
        species = species_of(st.table)
        if set(species) != set(SPECIES):
            return math.inf
        for name, t in species.items():
            values.append(err(t["initial_inventory"], st.initial[name]))
            values.append(err(t["final_inventory"], st.final[name]))
    return finite_max(values)


def identity_max(steps):
    values = []
    for st in steps:
        table = st.table
        rows = list(species_of(table).values())
        if not rows:
            return math.inf
        values += [err(sum(t[k] for t in rows), table[k])
                   for k in ("initial_inventory", "final_inventory", "production_rate",
                             "inflow_rate", "outflow_rate")]
        # The changes and the residual can vanish: judged on the scale of the total.
        for k in ("predicted_inventory_change", "actual_inventory_change", "inventory_residual"):
            values.append(abs(sum(t[k] for t in rows) - table[k])
                          / scale(table, st.dt, transfer=False))
        values.append(err(sum(t["absorption_rate"] for t in rows)
                          - sum(t["cross_species_transfer_rate"] for t in rows),
                          table["absorption_rate"]))
    return finite_max(values)


def layout(table):
    species = species_of(table)
    return list(species) == list(SPECIES) and all(
        set(t) == RATE_KEYS | INVENTORY_KEYS for t in species.values())


def judge(case, steps, out):
    out.append(f"TPBDF_{case}_RESIDUAL_MAX={residual_max(steps):.6e}")
    out.append(f"TPBDF_{case}_TOTAL_RESIDUAL_MAX={total_residual_max(steps):.6e}")
    out.append(f"TPBDF_{case}_TERMS_MAX={terms_max(steps):.6e}")
    out.append(f"TPBDF_{case}_HISTORY_MAX_ERR={history_max_err(steps):.6e}")
    out.append(f"TPBDF_{case}_IDENTITY_MAX={identity_max(steps):.6e}")


def inf_case(tag, dts):
    problem = slab_problem(load_xs(tag, h2_text()), 2, 10, [(0, 1)], H2_SOURCE, "reflecting",
                           True)
    solver = TransientSolver(problem=problem, initial_state="zero", dt=dts[0], stop_time=1.0e9,
                             time_scheme="bdf2", verbose=False, **AGS)
    solver.Initialize()
    steps = []
    hand_errors = []
    phi_prev, phi = (0.0, 0.0), (0.0, 0.0)
    dt_prev = None
    for dt in dts:
        solver.SetTimeStep(dt)
        solver.Advance()
        table = solver.ComputeBalanceTable()
        theta_n, w = bdf2_coefficients(dt, dt_prev)
        start = tuple((1.0 + w) * a - w * b for a, b in zip(phi, phi_prev))
        phi_end = h2_hand_step(start, theta_n * dt)
        step = Step(table, dt, dt_prev, h2_inventory(phi_prev), h2_inventory(phi),
                    h2_inventory(phi_end))
        steps.append(step)
        hand = {
            "neutron": {"absorption_rate": LENGTH * H2_SIGMA_A[0] * phi_end[0],
                        "production_rate": LENGTH * H2_SOURCE[0],
                        "cross_species_transfer_rate": 0.0},
            "photon": {"absorption_rate": LENGTH * H2_SIGMA_A[1] * phi_end[1],
                       "production_rate": 0.0,
                       "cross_species_transfer_rate": LENGTH * H2_TRANSFER * phi_end[0]},
        }
        species = species_of(table)
        if set(species) != set(SPECIES):
            hand_errors.append(math.inf)
        else:
            for name, values in hand.items():
                hand_errors += [err(species[name][k], v) for k, v in values.items()]
        phi_prev, phi = phi, phi_end
        dt_prev = dt
    hand_errors.append(inventory_max_err(steps))
    return steps, finite_max(hand_errors)


def vac_problem(tag):
    problem = slab_problem(load_xs(tag, v3_text()), 3, 20, [(0, 0), (1, 2)], V3_SOURCE, "vacuum",
                           False)
    steady = SteadyStateSourceSolver(problem=problem, **AGS)
    steady.Initialize()
    steady.Execute()
    problem.SetTimeDependentMode()
    problem.SetVolumetricSources(clear_volumetric_sources=True)
    return problem


def v3_inventory(phi_int):
    result = {s: 0.0 for s in SPECIES}
    for g, s in enumerate(V3_SPECIES):
        result[s] += V3_INV_VEL[g] * phi_int[g]
    return result


def vac_case():
    problem = vac_problem("vac")
    solver = TransientSolver(problem=problem, initial_state="existing", dt=VAC_STEPS[0],
                             stop_time=1.0e9, time_scheme="bdf2", verbose=False, **AGS)
    solver.Initialize()
    steps = []
    phi_prev = phi = v3_inventory(flux_integrals(problem, 3))
    dt_prev = None
    for dt in VAC_STEPS:
        solver.SetTimeStep(dt)
        solver.Advance()
        table = solver.ComputeBalanceTable()
        phi_end = v3_inventory(flux_integrals(problem, 3))
        steps.append(Step(table, dt, dt_prev, phi_prev, phi, phi_end))
        phi_prev, phi = phi, phi_end
        dt_prev = dt
    return steps, inventory_max_err(steps)


def be_equal(first_bdf2_table):
    problem = vac_problem("be")
    solver = TransientSolver(problem=problem, initial_state="existing", dt=VAC_STEPS[0],
                             theta=1.0, stop_time=1.0e9, verbose=False, **AGS)
    solver.Initialize()
    solver.Advance()
    return int(repr(solver.ComputeBalanceTable()) == repr(first_bdf2_table))


if __name__ == "__main__":
    out = []
    every = []
    nontrivial = True
    for case, dts in (("INF_CONST", INF_CONST_STEPS), ("INF_VAR", INF_VAR_STEPS)):
        steps, hand = inf_case(case.lower(), dts)
        every += steps
        judge(case, steps, out)
        out.append(f"TPBDF_{case}_HAND_MAX_ERR={hand:.6e}")
        nontrivial = nontrivial and history_term_max(steps) > 1.0e-2
    steps, integral = vac_case()
    every += steps
    judge("VAC_VAR", steps, out)
    out.append(f"TPBDF_VAC_VAR_INTEGRAL_MAX_ERR={integral:.6e}")
    nontrivial = nontrivial and history_term_max(steps) > 1.0e-2
    out.append(f"TPBDF_NONTRIVIAL={int(nontrivial)}")
    out.append(f"TPBDF_BE_EQUAL={be_equal(steps[0].table)}")
    out.append(f"TPBDF_DICT_LAYOUT={int(all(layout(st.table) for st in every))}")

    if rank == 0:
        for st in every:
            print(f"TPBDF_TABLE dt={st.dt!r} w={st.w!r} {st.table!r}")
        for line in out:
            print(line)
