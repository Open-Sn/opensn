#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Balance tables per particle species of k-eigenvalue problems.

The data and slab of keigenvalue_transport_1d_4g_particle_types: a 1D slab [0, 100] cm with 100
cells, fuel in [0, 50] cm (reflecting at z = 0) and a reflector in [50, 100] cm (vacuum at
z = 100); two neutron groups (0, 1) and two photon groups (2, 3) fed by neutron-to-photon
transfers, declared in PARTICLE_TYPES. Solved by power iteration with SIGMA_A given (PI_SA), by
power iteration with the absorption inferred from the same-species transfers (PI_NOSA), and by
the nonlinear k-eigenvalue solver with SIGMA_A given (NLK_SA; one groupset).

The tables have no closed form. The references are formed from the same run's flux integrals
Phi_b,g over each block b and group g (field-function volume integrals) and its leakage per group
on both faces (ComputeLeakage):
  absorption_s = sum_b sum_{g in s} sigma_a,b,g Phi_b,g,
  production_neutron = (1 / k) sum_b sum_g nu sigma_f,b,g Phi_b,g, production_photon = 0,
  transfer_photon X = sum_b sum_{g in neutron} X_b,g Phi_b,g with the neutron-to-photon
    out-transfer X_b,g of each group (fuel 0.008, 0.08; reflector 0, 0.016),
  transfer_neutron = 0 (no photon-to-neutron transfer),
  outflow_s - inflow_s = sum_{g in s} (leakage_g(zmin) + leakage_g(zmax)), the net out-flow (the
    reflecting face zmin returns its out-flow as in-flow).
The two solvers normalize the flux differently, so the references are per run.

Checks (per run):
  PTK_<run>_CLOSURE_MAX: the largest |balance_s| / (production_s + inflow_s + |transfer_s|).
  PTK_<run>_X_REL_ERR: |transfer_photon / X - 1|.
  PTK_<run>_NEUTRON_X_OVER_ABS: |transfer_neutron| / absorption_neutron.
  PTK_<run>_RATES_MAX_ERR: the largest relative error of the species' absorption, production
    and net out-flow against the references (photon production: absolute, over the neutron
    production).
  PTK_<run>_IDENTITY_MAX: the identities between species and total tables, as in
    transport_1d_particle_types_balance.
  PTK_<run>_TOTAL_BALANCE_REL: |balance| / (production + inflow) of the total table.
  PTK_<run>_SPECIES_ORDER: 1 when species is keyed (neutron, photon).
  PTK_<run>_CONVERGED: 1 when the solver converged.
"""

import math
import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import (
        DiscreteOrdinatesProblem,
        PowerIterationKEigenSolver,
        NonLinearKEigenSolver,
    )
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
    from pyopensn.logvol import RPPLogicalVolume

NUM_GROUPS = 4
SPECIES = ["neutron", "neutron", "photon", "photon"]
PHOTON_TRANSFERS = [(2, 2, 0.005), (2, 3, 0.01), (3, 3, 0.02)]
MATERIALS = {
    "fuel": {
        "block": 0,
        "zrange": (-1.0, 50.0),
        "sigma_t": [0.20, 0.80, 0.05, 0.10],
        "sigma_a": [0.015, 0.10, 0.035, 0.08],
        "transfers": [(0, 0, 0.17), (0, 1, 0.015), (1, 1, 0.70)] + PHOTON_TRANSFERS
        + [(0, 2, 0.002), (0, 3, 0.006), (1, 2, 0.02), (1, 3, 0.06)],
        "sigma_f": [0.004, 0.08, 0.0, 0.0],
        "nu": [2.43, 2.43, 0.0, 0.0],
        "chi": [1.0, 0.0, 0.0, 0.0],
    },
    "reflector": {
        "block": 1,
        "zrange": (50.0, 101.0),
        "sigma_t": [0.25, 1.20, 0.05, 0.10],
        "sigma_a": [0.002, 0.02, 0.035, 0.08],
        "transfers": [(0, 0, 0.22), (0, 1, 0.028), (1, 1, 1.18)] + PHOTON_TRANSFERS
        + [(1, 2, 0.004), (1, 3, 0.012)],
        "sigma_f": None,
    },
}


def section(name, values):
    return [f"{name}_BEGIN"] + [f"{g} {v!r}" for g, v in enumerate(values)] + [f"{name}_END"]


def xs_text(material, with_sigma_a):
    data = MATERIALS[material]
    lines = [f"NUM_GROUPS {NUM_GROUPS}", "NUM_MOMENTS 1", "PARTICLE_TYPES_BEGIN"]
    lines += [f"{g} {SPECIES[g]}" for g in range(NUM_GROUPS)]
    lines += ["PARTICLE_TYPES_END"]
    lines += section("SIGMA_T", data["sigma_t"])
    if with_sigma_a:
        lines += section("SIGMA_A", data["sigma_a"])
    lines.append("TRANSFER_MOMENTS_BEGIN")
    lines += [f"M_GFROM_GTO_VAL 0 {gf} {gt} {v!r}" for gf, gt, v in data["transfers"]]
    lines.append("TRANSFER_MOMENTS_END")
    if data["sigma_f"] is not None:
        lines += section("SIGMA_F", data["sigma_f"])
        lines += section("NU", data["nu"])
        lines += section("CHI", data["chi"])
    return "\n".join(lines) + "\n"


def load_xs(material, with_sigma_a):
    # Each rank reads its own copy of the file.
    path = f"ptypes_balance_{material}_{int(with_sigma_a)}_r{rank}.xs"
    with open(path, "w") as f:
        f.write(xs_text(material, with_sigma_a))
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def make_problem(groups, xs_map):
    nodes = [float(i) for i in range(101)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(1)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=-1.0, zmax=50.0), 0, True)
    quad = GLProductQuadrature1DSlab(n_polar=16, scattering_order=0, operator_method="standard")
    groupset = {
        "angular_quadrature": quad,
        "inner_linear_method": "petsc_gmres",
        "l_abs_tol": 1.0e-12,
        "l_max_its": 1000,
        "gmres_restart_interval": 30,
    }
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=NUM_GROUPS,
        groupsets=[dict(groupset, groups_from_to=g) for g in groups],
        xs_map=xs_map,
        boundary_conditions=[{"name": "zmin", "type": "reflecting"}],
        options={
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


def block_integrals(problem):
    """Phi[material][g]: integral of the group-g scalar flux over the material's block."""
    phi = problem.GetScalarFluxFieldFunction(only_scalar_flux=True)
    result = {}
    for name, data in MATERIALS.items():
        zmin, zmax = data["zrange"]
        values = []
        for g in range(NUM_GROUPS):
            ffi = FieldFunctionInterpolationVolume()
            ffi.SetOperationType("sum")
            ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, zmin=zmin, zmax=zmax))
            ffi.AddFieldFunction(phi[g])
            ffi.Execute()
            values.append(ffi.GetValue())
        result[name] = values
    return result


def err(value, ref):
    d = abs(value - ref) / abs(ref) if ref != 0.0 else abs(value)
    return d if math.isfinite(d) else math.inf


def finite_max(values):
    return max(v if math.isfinite(v) else math.inf for v in values)


# Across-groupset settings of both solvers
AGS = {"ags_convergence_check": "l2", "ags_tolerance": 1.0e-12, "max_ags_iterations": 100}


def run(solver_name, with_sigma_a):
    xs_map = [
        {"block_ids": [0], "xs": load_xs("fuel", with_sigma_a)},
        {"block_ids": [1], "xs": load_xs("reflector", with_sigma_a)},
    ]
    if solver_name == "PI":
        problem = make_problem([(0, 1), (2, 3)], xs_map)
        solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-12, max_iters=1000,
                                            reset_phi0=True, **AGS)
    else:
        problem = make_problem([(0, 3)], xs_map)
        solver = NonLinearKEigenSolver(problem=problem, nl_abs_tol=1.0e-12, nl_rel_tol=1.0e-12,
                                       nl_max_its=100, l_abs_tol=1.0e-12, l_max_its=100,
                                       **AGS)
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()
    converged = int(solver.IsConverged()) if hasattr(solver, "IsConverged") else 1
    table = solver.ComputeBalanceTable()
    phi = block_integrals(problem)
    leakage = problem.ComputeLeakage(["zmin", "zmax"])
    return k, converged, table, phi, {face: [float(v) for v in leakage[face]] for face in leakage}


def references(k, phi, leakage):
    absorption = {"neutron": 0.0, "photon": 0.0}
    production = 0.0
    transfer = 0.0
    for name, data in MATERIALS.items():
        for g in range(NUM_GROUPS):
            absorption[SPECIES[g]] += data["sigma_a"][g] * phi[name][g]
            if data["sigma_f"] is not None:
                production += data["nu"][g] * data["sigma_f"][g] * phi[name][g]
        for gf, gt, v in data["transfers"]:
            if SPECIES[gf] != SPECIES[gt]:
                transfer += v * phi[name][gf]
    # Net out-flow: the reflecting face zmin returns its out-flow as in-flow (net zero).
    net_outflow = {"neutron": 0.0, "photon": 0.0}
    for g in range(NUM_GROUPS):
        net_outflow[SPECIES[g]] += leakage["zmin"][g] + leakage["zmax"][g]
    return absorption, production / k, transfer, net_outflow


def identity_max(table):
    tables = list(table.get("species", {}).values())
    if not tables:
        return math.inf
    return finite_max([
        err(sum(t["production_rate"] for t in tables), table["production_rate"]),
        err(sum(t["inflow_rate"] for t in tables), table["inflow_rate"]),
        err(sum(t["outflow_rate"] for t in tables), table["outflow_rate"]),
        err(sum(t["absorption_rate"] for t in tables)
            - sum(t["cross_species_transfer_rate"] for t in tables), table["absorption_rate"]),
        abs(sum(t["balance"] for t in tables) - table["balance"])
        / (table["production_rate"] + table["inflow_rate"]),
    ])


if __name__ == "__main__":
    out = []
    tables = {}
    for name, solver_name, with_sigma_a in (("PI_SA", "PI", True), ("PI_NOSA", "PI", False),
                                            ("NLK_SA", "NLK", True)):
        k, converged, table, phi, leakage = run(solver_name, with_sigma_a)
        tables[name] = (k, table)
        species = table.get("species", {})
        out.append(f"PTK_{name}_CONVERGED={converged}")
        out.append(f"PTK_{name}_SPECIES_ORDER={int(list(species) == ['neutron', 'photon'])}")
        if set(species) != {"neutron", "photon"}:
            continue
        n, p = species["neutron"], species["photon"]
        closure = finite_max([
            abs(t["balance"])
            / (t["production_rate"] + t["inflow_rate"] + abs(t["cross_species_transfer_rate"]))
            for t in (n, p)])
        absorption, production, transfer, net_outflow = references(k, phi, leakage)
        rates = finite_max([
            err(n["absorption_rate"], absorption["neutron"]),
            err(p["absorption_rate"], absorption["photon"]),
            err(n["production_rate"], production),
            abs(p["production_rate"]) / production,
            err(n["outflow_rate"] - n["inflow_rate"], net_outflow["neutron"]),
            err(p["outflow_rate"] - p["inflow_rate"], net_outflow["photon"]),
        ])
        out.append(f"PTK_{name}_CLOSURE_MAX={closure:.6e}")
        out.append(f"PTK_{name}_X_REL_ERR={err(p['cross_species_transfer_rate'], transfer):.6e}")
        out.append("PTK_{}_NEUTRON_X_OVER_ABS={:.6e}".format(
            name, abs(n["cross_species_transfer_rate"]) / n["absorption_rate"]))
        out.append(f"PTK_{name}_RATES_MAX_ERR={rates:.6e}")
        out.append(f"PTK_{name}_IDENTITY_MAX={identity_max(table):.6e}")
        out.append("PTK_{}_TOTAL_BALANCE_REL={:.6e}".format(
            name, abs(table["balance"]) / (table["production_rate"] + table["inflow_rate"])))

    if rank == 0:
        for name, (k, table) in tables.items():
            print(f"PTK_TABLE {name} k={k!r} {table!r}")
        for line in out:
            print(line)
