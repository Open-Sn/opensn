#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Timestep inventories per particle species, with the theta scheme and with BDF2.

A species' inventory is the sum of INV_VELOCITY times the flux over its groups. A step from N^n to
N^{n+1} predicts the change a balance + w (N^n - N^{n-1}). The theta scheme has a = dt and w = 0,
with the rates at theta phi^{n+1} + (1 - theta) phi^n. BDF2 has, with r = dt / dt_prev,
a = dt (1 + r) / (1 + 2 r) and w = r^2 / (1 + 2 r), with the rates at phi^{n+1}; its first step is
backward Euler. The species must follow the same rule as the total, so that they sum to it.

Cases, slabs [0, 10] cm:
  THETA: three steps of 0.5 from a zero flux, the last with theta = 1 and the others with
    theta = 1/2, reflecting faces, a neutron group that feeds a photon group, a neutron source of 1,
    and fission with one precursor family.
  INF: the same without fission, BDF2 with the steps 0.5, 0.25, 0.5, 0.8, 0.3, and 0.3. The flux is
    uniform and follows the 2 x 2 recurrence, solved by hand.
  VAC: two neutron groups and a photon group in the groupsets (0, 0) and (1, 2), vacuum faces, BDF2.
    The steady state of a neutron source decays without it over the steps 0.2, 0.3, 0.1, 0.24, and
    0.4. The table before the first step takes its inventories from the stored angular flux.
  LOG: THETA without fission and with theta = 1, one step, the only one that logs its table
    (compute_balance=True). By hand, the final inventories are 2.5 and 25/17. The log checks read
    them and the residual of the photons, the last block of the log: a check passes on any later
    line that has its value.

The references are the field-function flux integrals of the same run, and the hand values for INF.

Checks (each the largest over the steps; scale = max(|initial_s|, |final_s|,
dt (|production_s| + |inflow_s| + |transfer_s|))):
  TPB_<case>_RESIDUAL_MAX: |inventory_residual_s| / scale.
  TPB_<case>_CHANGE_MAX_ERR: over the scale, the predicted change against
    a balance_s + w (N^n_s - N^{n-1}_s), the actual change against final - initial, and the residual
    against actual - predicted.
  TPB_<case>_RATES_MAX_ERR: the largest relative error of the initial and final inventories, the
    absorption, the production (except THETA), and the cross-species transfer.
  TPB_<case>_SUM_MAX: the sums over the species against the table of all groups.
  TPB_<case>_HISTORY_TERM (INF, VAC): the largest w (N^n_s - N^{n-1}_s) / scale, which the checks
    above must see.
  TPB_<case>_LAYOUT: 1 when every table has the species neutron and photon in this order, each with
    the rates and the five inventory terms.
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

LENGTH = 10.0
KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
        "cross_species_transfer_rate", "balance", "initial_inventory", "final_inventory",
        "predicted_inventory_change", "actual_inventory_change", "inventory_residual"}
AGS = {"ags_tolerance": 1.0e-12, "max_ags_iterations": 100}

# The data of the cases: species, cross sections, transfers (from, to, value), and source by group.
TWO_GROUPS = {
    "species": ("neutron", "photon"),
    "sigma_t": (1.0, 0.1),
    "sigma_a": (0.5, 0.08),
    "inv_vel": (0.25, 2.0),
    "transfers": ((0, 0, 0.5), (0, 1, 0.3), (1, 1, 0.02)),
    "source": (1.0, 0.0),
}
THREE_GROUPS = {
    "species": ("neutron", "neutron", "photon"),
    "sigma_t": (1.0, 0.8, 0.1),
    "sigma_a": (0.3, 0.3, 0.08),
    "inv_vel": (0.25, 1.0, 2.0),
    "transfers": ((0, 0, 0.3), (0, 1, 0.4), (0, 2, 0.1), (1, 1, 0.5), (1, 2, 0.05), (2, 2, 0.02)),
    "source": (1.0, 0.5, 0.0),
}
FISSION = """NUM_PRECURSORS 1
SIGMA_F_BEGIN\n0 0.08\n1 0.0\nSIGMA_F_END
NU_PROMPT_BEGIN\n0 2.0\n1 0.0\nNU_PROMPT_END
NU_DELAYED_BEGIN\n0 0.5\n1 0.0\nNU_DELAYED_END
CHI_PROMPT_BEGIN\n0 1.0\n1 0.0\nCHI_PROMPT_END
CHI_DELAYED_BEGIN\nG_PRECURSOR_VAL 0 0 1.0\nG_PRECURSOR_VAL 1 0 0.0\nCHI_DELAYED_END
PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.5\nPRECURSOR_DECAY_CONSTANTS_END
PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 1.0\nPRECURSOR_FRACTIONAL_YIELDS_END
"""


def load_xs(data, fission):
    lines = [f"NUM_GROUPS {len(data['species'])}", "NUM_MOMENTS 1"]
    for name, key in (("PARTICLE_TYPES", "species"), ("SIGMA_T", "sigma_t"),
                      ("SIGMA_A", "sigma_a"), ("INV_VELOCITY", "inv_vel")):
        lines += [f"{name}_BEGIN"] + [f"{g} {v}" for g, v in enumerate(data[key])]
        lines += [f"{name}_END"]
    lines += ["TRANSFER_MOMENTS_BEGIN"]
    lines += [f"M_GFROM_GTO_VAL 0 {f} {t} {v!r}" for f, t, v in data["transfers"]]
    lines += ["TRANSFER_MOMENTS_END"]
    # Each rank reads its own copy of the file.
    path = f"transient_1d_particle_types_balance_r{rank}.xs"
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n" + (FISSION if fission else ""))
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def slab_problem(data, faces, groupsets, fission=False, time_dependent=True):
    nodes = [0.5 * i for i in range(21)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=len(data["species"]),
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
        xs_map=[{"block_ids": [0], "xs": load_xs(data, fission)}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=list(data["source"]))],
        boundary_conditions=[{"name": name, "type": faces} for name in ("zmin", "zmax")],
        options={
            "save_angular_flux": True,
            "use_precursors": fission,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


def flux_integrals(problem):
    """The integral of each group's scalar flux over the slab."""
    values = []
    for phi in problem.GetScalarFluxFieldFunction(only_scalar_flux=True):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("sum")
        ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
        ffi.AddFieldFunction(phi)
        ffi.Execute()
        values.append(ffi.GetValue())
    return values


def hand_step(phi, phi_prev, a, w):
    """The BDF2 step of the uniform flux of TWO_GROUPS, over the slab."""
    (s0, s1), (v0, v1) = [[(1.0 + w) * x - w * y for x, y in zip(phi, phi_prev)],
                          [v / a for v in TWO_GROUPS["inv_vel"]]]
    p0 = (LENGTH + v0 * s0) / (v0 + 1.0 - 0.5)
    return [p0, (v1 * s1 + 0.3 * p0) / (v1 + 0.1 - 0.02)]


def finite_max(values):
    """The largest value; infinity when one is not finite, which max would pass over."""
    return max((v if math.isfinite(v) else math.inf for v in values), default=math.inf)


def by_species(data, values):
    result = dict.fromkeys(("neutron", "photon"), 0.0)
    for s, value in zip(data["species"], values):
        result[s] += value
    return result


class Judge:
    """The largest value of each check over the steps of a case."""

    def __init__(self, data):
        self.data = data
        self.largest = {}
        self.layout = True

    def record(self, name, *values):
        self.largest[name] = finite_max([self.largest.get(name, 0.0), *values])

    def inventory(self, phi):
        return by_species(self.data, [v * p for v, p in zip(self.data["inv_vel"], phi)])

    def step(self, table, dt, a, w, phi_prev, phi, phi_end, phi_rates, production=None):
        """`phi_*` are flux integrals by group: before the step, at its start and end, and those of
        the rates."""
        data = self.data
        species = table.get("species", {})
        self.layout = (self.layout and list(species) == ["neutron", "photon"]
                       and all(set(t) == KEYS for t in species.values()))
        if not self.layout:
            return
        crossing = [0.0] * len(phi_rates)
        for f, t, value in data["transfers"]:
            if data["species"][f] != data["species"][t]:
                crossing[t] += value * phi_rates[f]
        ref = {
            "initial_inventory": self.inventory(phi),
            "final_inventory": self.inventory(phi_end),
            "absorption_rate": by_species(
                data, [s * p for s, p in zip(data["sigma_a"], phi_rates)]),
            "cross_species_transfer_rate": by_species(data, crossing),
        }
        if production is not None:
            ref["production_rate"] = by_species(data, production)
        previous = self.inventory(phi_prev)

        def scale(t):
            # Magnitudes, so that no rate of the wrong sign can make a denominator smaller.
            gain = sum(abs(t.get(key, 0.0)) for key in (
                "production_rate", "inflow_rate", "cross_species_transfer_rate"))
            return max(abs(t["initial_inventory"]), abs(t["final_inventory"]), dt * gain)

        for s, t in species.items():
            history = w * (ref["initial_inventory"][s] - previous[s])
            changes = (
                t["predicted_inventory_change"] - (a * t["balance"] + history),
                t["actual_inventory_change"] - (t["final_inventory"] - t["initial_inventory"]),
                t["inventory_residual"]
                - (t["actual_inventory_change"] - t["predicted_inventory_change"]))
            self.record("RESIDUAL_MAX", abs(t["inventory_residual"]) / scale(t))
            self.record("CHANGE_MAX_ERR", *(abs(c) / scale(t) for c in changes))
            self.record("RATES_MAX_ERR",
                        *(abs(t[key] - values[s]) / (abs(values[s]) or 1.0)
                          for key, values in ref.items()))
            if w != 0.0:
                self.record("HISTORY_TERM", abs(history) / scale(t))
        for key in KEYS - {"cross_species_transfer_rate"}:
            total = sum(t[key] for t in species.values())
            if key == "absorption_rate":
                # The absorption of all groups leaves out the transfers between the species.
                total -= sum(t["cross_species_transfer_rate"] for t in species.values())
            # The balance and the changes can vanish, so they are judged over the total's scale.
            size = abs(table[key])
            if key == "balance" or key.endswith(("change", "residual")):
                size = scale(table) / (dt if key == "balance" else 1.0)
            self.record("SUM_MAX", abs(total - table[key]) / (size or 1.0))

    def lines(self, case):
        return [f"TPB_{case}_{name}={value:.6e}" for name, value in self.largest.items()] + [
            f"TPB_{case}_LAYOUT={int(self.layout)}"]


def theta_case():
    judge = Judge(TWO_GROUPS)
    problem = slab_problem(TWO_GROUPS, "reflecting", [(0, 1)], fission=True)
    solver = TransientSolver(problem=problem, initial_state="zero", dt=0.5, theta=0.5,
                             stop_time=1.0e9, verbose=False)
    solver.Initialize()
    phi = [0.0, 0.0]
    for theta in (0.5, 0.5, 1.0):
        solver.SetTheta(theta)
        solver.Advance()
        phi_end = flux_integrals(problem)
        judge.step(solver.ComputeBalanceTable(), 0.5, 0.5, 0.0, phi, phi, phi_end,
                   [(1.0 - theta) * s + theta * e for s, e in zip(phi, phi_end)])
        phi = phi_end
    return judge


def log_case():
    problem = slab_problem(TWO_GROUPS, "reflecting", [(0, 1)])
    solver = TransientSolver(problem=problem, initial_state="zero", dt=0.5, theta=1.0,
                             stop_time=1.0e9, verbose=False, compute_balance=True)
    solver.Initialize()
    solver.Advance()


def bdf2_steps(judge, problem, solver, steps, phi, production, end_of_step):
    phi_prev, dt_prev = phi, None
    for dt in steps:
        solver.SetTimeStep(dt)
        solver.Advance()
        r = dt / dt_prev if dt_prev else 0.0
        a, w = dt * (1.0 + r) / (1.0 + 2.0 * r), r * r / (1.0 + 2.0 * r)
        phi_end = end_of_step(phi, phi_prev, a, w)
        judge.step(solver.ComputeBalanceTable(), dt, a, w, phi_prev, phi, phi_end, phi_end,
                   production)
        phi_prev, phi, dt_prev = phi, phi_end, dt
    return judge


def inf_case():
    problem = slab_problem(TWO_GROUPS, "reflecting", [(0, 1)])
    solver = TransientSolver(problem=problem, initial_state="zero", dt=0.5, stop_time=1.0e9,
                             time_scheme="bdf2", verbose=False, **AGS)
    solver.Initialize()
    return bdf2_steps(Judge(TWO_GROUPS), problem, solver, (0.5, 0.25, 0.5, 0.8, 0.3, 0.3),
                      [0.0, 0.0], [LENGTH, 0.0], hand_step)


def vac_case():
    judge = Judge(THREE_GROUPS)
    problem = slab_problem(THREE_GROUPS, "vacuum", [(0, 0), (1, 2)], time_dependent=False)
    steady = SteadyStateSourceSolver(problem=problem, **AGS)
    steady.Initialize()
    steady.Execute()
    problem.SetTimeDependentMode()
    solver = TransientSolver(problem=problem, initial_state="existing", dt=0.2, stop_time=1.0e9,
                             time_scheme="bdf2", verbose=False, **AGS)
    solver.Initialize()
    phi = flux_integrals(problem)
    judge.step(solver.ComputeBalanceTable(), 0.2, 0.2, 0.0, phi, phi, phi, phi,
               [LENGTH * q for q in THREE_GROUPS["source"]])
    problem.SetVolumetricSources(clear_volumetric_sources=True)
    return bdf2_steps(judge, problem, solver, (0.2, 0.3, 0.1, 0.24, 0.4), phi, [0.0, 0.0, 0.0],
                      lambda *_: flux_integrals(problem))


if __name__ == "__main__":
    for case, judge in (("THETA", theta_case()), ("INF", inf_case()), ("VAC", vac_case())):
        if rank == 0:
            print("\n".join(judge.lines(case)))
    log_case()
