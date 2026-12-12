#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Balance tables per particle species of steady-state problems, forward and adjoint.

Data H2: group 0 a neutron group (sigma_t = 1, self-scatter 0.5), group 1 a photon group
(sigma_t = 0.1, self-scatter 0.02), fed by the neutron-to-photon transfer 0 -> 1 of 0.3, declared
in PARTICLE_TYPES. Variants: SA gives SIGMA_A (0.5, 0.08), noSA leaves it to the same-species
inference, which gives the same values; H2m is noSA with an (n,2n) part, a neutron self-transfer
of 0.6; H2p1 is SA with two moments and a moment-1 neutron-to-photon entry of 0.1 that must not
enter the zeroth-moment transfer rate.

Infinite medium: a slab [0, 10] cm with 10 cells and reflecting faces, a unit volumetric source in
group 0 (forward) or in group 1 (adjoint). The fluxes are uniform and the tables exact, per unit
cross-section area:
  forward H2:   phi = (2, 7.5);    neutron absorption 10, production 10, transfer 0;
                photon absorption 6, production 0, transfer 6; total absorption 10.
  forward H2m:  phi = (2.5, 9.375); neutron absorption 10, production 10, transfer 0;
                photon absorption 7.5, production 0, transfer 7.5; total absorption 10.
  adjoint H2:   phi = (7.5, 12.5); neutron absorption 37.5, production 0, transfer 37.5 (the
                transposed entry 0.3 times 12.5 times 10); photon absorption 10, production 10,
                transfer 0; total absorption 10.
Every balance is zero. The total absorption is the sum of the species' absorption less the sum
of their cross-species transfers.

Checks:
  PTB_<case>_HAND_MAX_ERR: the largest error of a per-species or total absorption, production
    and cross-species transfer (species only) against the values above; relative where the value
    is nonzero, absolute where it is zero.
  PTB_<case>_BALANCE_MAX_ABS: the largest |balance| of the species and total tables.
  PTB_<case>_REFLECT_MAX_REL: the largest |inflow_s - outflow_s| / outflow_s over species (every
    face reflects, so each species' inflow equals its outflow).
  PTB_<case>_IDENTITY_MAX: the largest error of the identities between species and total tables:
    the sums of the species' production, inflow and outflow against the totals, the species'
    absorption less their transfers against the total absorption (relative), and the sum of the
    species' balances against the total balance over (production + inflow).
  PTB_H2_NOSA_T2_VS_UNTYPED: |A_typed / A_untyped - 1| of the total absorption against the same
    data without PARTICLE_TYPES, solved with the all-species inference.
  PTB_ADJ_TOTAL_VS_UNTYPED: the largest relative difference of the adjoint total absorption,
    production, inflow and outflow, and |balance difference| / production, against the same data
    without PARTICLE_TYPES (all-species adjoint absorption).
  PTB_VAC_<case>_*: H2 noSA on the same slab with vacuum faces, forward and adjoint (no closed
    form): each species' |balance| over (production + inflow + |transfer|); the largest relative
    error of the species' absorption against sum_g sigma_a,g Phi_g, of the transfer against the
    transfer entry times the sending group's flux integral Phi_h (field-function integrals), and
    of the outflow against the species' sum of ComputeLeakage over both faces; the identities.
  PTB_RZ_*: H2 SA in an RZ cylinder (radius 1, height 1; rmin, zmin, zmax reflecting, isotropic
    inflow (2, 7.5) on rmax), uniform phi = (2, 7.5) in physical volume pi: the species'
    absorption and transfer against the field-function integrals, their balances, the identities.
  PTB_DICT_*: 1 when the dictionary layout holds: untyped tables have exactly the keys
    absorption_rate, production_rate, inflow_rate, outflow_rate, balance; typed tables have those
    keys and species; species is keyed by name in the group order of first appearance
    (neutron, photon), each with exactly absorption_rate, production_rate, inflow_rate,
    outflow_rate, cross_species_transfer_rate, balance; with the photon group first the order is
    (photon, neutron).
The H2 noSA forward solve also logs its tables (compute_balance=True); the log checks read the
absorption, production and cross-species transfer lines of the species blocks.

The argument part="groupsets" runs only the following case (without it, only the cases above run).
Data G4: four groups of the species (neutron, neutron, photon, electron) in two groupsets, groups
(0, 1) and (2, 3), so that the species of a group of the second groupset differs from that of its
index within the groupset; sigma_t (1.0, 0.8, 0.5, 2.0), self-scatter (0.3, 0.2, 0.1, 0.5) and the
transfers 0 -> 1 of 0.2 (within the neutron species), 1 -> 2 of 0.3 (neutron to photon) and 2 -> 3
of 0.2 (photon to electron); SIGMA_A is left to the same-species inference, (0.5, 0.6, 0.4, 1.5).
The slab of the cases above has no volumetric source and isotropic in-flow of strength (1, 2, 3, 4)
on both faces. Each group's in-flow is its strength times one quadrature sum, the same in both
groupsets, so the species' in-flow is in the exact ratio 3 : 3 : 4. Checks:
  PTB_GS_SPECIES_ORDER: 1 when the species are (neutron, photon, electron) in that order.
  PTB_GS_INFLOW_RATIO_MAX_ERR: the largest relative error of inflow_s / inflow (total) against
    (0.3, 0.3, 0.4).
  PTB_GS_NET_OUTFLOW_MAX_ERR: the largest relative error of outflow_s - inflow_s against the sum of
    the species' groups' net ComputeLeakage over both faces.
  PTB_GS_INTEGRAL_MAX_ERR: the largest relative error of the species' absorption against
    sum_g sigma_a,g Phi_g and of the photon and electron transfers against 0.3 Phi_1 and
    0.2 Phi_2 (field-function integrals); |neutron transfer| over its absorption.
  PTB_GS_CLOSURE_MAX, PTB_GS_IDENTITY_MAX, PTB_GS_TOTAL_BALANCE_REL: as for PTB_VAC_<case>.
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
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLProductQuadrature1DSlab, GLCProductQuadrature2DRZ
    from pyopensn.solver import (
        DiscreteOrdinatesProblem,
        DiscreteOrdinatesCurvilinearProblem,
        SteadyStateSourceSolver,
    )
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
    from pyopensn.logvol import RPPLogicalVolume

UNTYPED_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate", "balance"}
SPECIES_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
                "cross_species_transfer_rate", "balance"}

# (sigma_t, sigma_a or None, P0 transfers (from, to, value), P1 transfers)
DATA = {
    "SA": ((1.0, 0.1), (0.5, 0.08), [(0, 0, 0.5), (0, 1, 0.3), (1, 1, 0.02)], []),
    "noSA": ((1.0, 0.1), None, [(0, 0, 0.5), (0, 1, 0.3), (1, 1, 0.02)], []),
    "H2m": ((1.0, 0.1), None, [(0, 0, 0.6), (0, 1, 0.3), (1, 1, 0.02)], []),
    "H2p1": ((1.0, 0.1), (0.5, 0.08), [(0, 0, 0.5), (0, 1, 0.3), (1, 1, 0.02)], [(0, 1, 0.1)]),
}
SIGMA_A = {"SA": (0.5, 0.08), "noSA": (0.5, 0.08), "H2m": (0.4, 0.08), "H2p1": (0.5, 0.08)}


def xs_text(variant, species=("neutron", "photon"), swap=False):
    sigma_t, sigma_a, p0, p1 = DATA[variant]
    # swap: the same data with the groups exchanged (group 0 the photon group)
    g = (lambda i: 1 - i) if swap else (lambda i: i)
    lines = ["NUM_GROUPS 2", f"NUM_MOMENTS {2 if p1 else 1}"]
    if species is not None:
        names = list(species)
        if swap:
            names.reverse()
        lines += ["PARTICLE_TYPES_BEGIN", f"0 {names[0]}", f"1 {names[1]}", "PARTICLE_TYPES_END"]

    def section(name, values):
        values = list(values)
        if swap:
            values.reverse()
        return [f"{name}_BEGIN", f"0 {values[0]!r}", f"1 {values[1]!r}", f"{name}_END"]

    lines += section("SIGMA_T", sigma_t)
    if sigma_a is not None:
        lines += section("SIGMA_A", sigma_a)
    lines.append("TRANSFER_MOMENTS_BEGIN")
    lines += [f"M_GFROM_GTO_VAL 0 {g(f)} {g(t)} {v!r}" for f, t, v in p0]
    lines += [f"M_GFROM_GTO_VAL 1 {g(f)} {g(t)} {v!r}" for f, t, v in p1]
    lines.append("TRANSFER_MOMENTS_END")
    return "\n".join(lines) + "\n"


def load_xs(tag, text):
    # Each rank reads its own copy of the file.
    path = f"transport_1d_particle_types_balance_{tag}_r{rank}.xs"
    with open(path, "w") as f:
        f.write(text)
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def slab_problem(xs, source, faces="reflecting", adjoint=False):
    nodes = [float(i) for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLProductQuadrature1DSlab(
                    n_polar=8, scattering_order=xs.scattering_order),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 1000,
                "gmres_restart_interval": 30,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=source)],
        boundary_conditions=[
            {"name": "zmin", "type": faces},
            {"name": "zmax", "type": faces},
        ],
        options={
            "adjoint": adjoint,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


def solve(problem, log_balance=False):
    solver = SteadyStateSourceSolver(problem=problem, compute_balance=log_balance)
    solver.Initialize()
    solver.Execute()
    return solver.ComputeBalanceTable()


def flux_integrals(problem, num_groups=2):
    """Integral of each group's scalar flux over the whole domain (physical measure)."""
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


def err(value, ref):
    """Relative error where ref is nonzero, absolute error where it is zero; NaN gives inf."""
    d = abs(value - ref) / abs(ref) if ref != 0.0 else abs(value)
    return d if math.isfinite(d) else math.inf


def species_tables(table):
    return table.get("species", {})


def hand_max_err(table, hand):
    errors = []
    for name, ref in hand.items():
        row = table if name == "total" else species_tables(table).get(name)
        if row is None:
            return math.inf
        for key, value in ref.items():
            errors.append(err(row[key], value))
    return max(errors)


def balance_max_abs(table):
    values = [abs(table["balance"])] + [abs(t["balance"]) for t in species_tables(table).values()]
    return max(v if math.isfinite(v) else math.inf for v in values)


def reflect_max_rel(table):
    tables = species_tables(table)
    if not tables:
        return math.inf
    return max(err(t["inflow_rate"], t["outflow_rate"]) for t in tables.values())


def identity_max(table):
    tables = list(species_tables(table).values())
    if not tables:
        return math.inf
    errors = [
        err(sum(t["production_rate"] for t in tables), table["production_rate"]),
        err(sum(t["inflow_rate"] for t in tables), table["inflow_rate"]),
        err(sum(t["outflow_rate"] for t in tables), table["outflow_rate"]),
        err(sum(t["absorption_rate"] for t in tables)
            - sum(t["cross_species_transfer_rate"] for t in tables), table["absorption_rate"]),
        abs(sum(t["balance"] for t in tables) - table["balance"])
        / (table["production_rate"] + table["inflow_rate"]),
    ]
    return max(e if math.isfinite(e) else math.inf for e in errors)


def closure_max(table):
    """Largest |balance_s| / (production_s + inflow_s + |transfer_s|) over species."""
    tables = species_tables(table)
    if not tables:
        return math.inf
    values = []
    for t in tables.values():
        scale = t["production_rate"] + t["inflow_rate"] + abs(t["cross_species_transfer_rate"])
        values.append(abs(t["balance"]) / scale)
    return max(v if math.isfinite(v) else math.inf for v in values)


def integral_max_err(table, phi_int, sigma_a, transfer, adjoint, leak=None):
    """Species rates against the flux integrals. transfer is the 0 -> 1 P0 entry: forward it moves
    neutrons into the photon group, adjoint the transposed entry moves importance from the photon
    group into the neutron group."""
    tables = species_tables(table)
    if set(tables) != {"neutron", "photon"}:
        return math.inf
    n, p = tables["neutron"], tables["photon"]
    errors = [
        err(n["absorption_rate"], sigma_a[0] * phi_int[0]),
        err(p["absorption_rate"], sigma_a[1] * phi_int[1]),
    ]
    if adjoint:
        errors += [err(n["cross_species_transfer_rate"], transfer * phi_int[1]),
                   abs(p["cross_species_transfer_rate"]) / p["absorption_rate"]]
    else:
        errors += [err(p["cross_species_transfer_rate"], transfer * phi_int[0]),
                   abs(n["cross_species_transfer_rate"]) / n["absorption_rate"]]
    if leak is not None:
        errors += [err(n["outflow_rate"], leak[0]), err(p["outflow_rate"], leak[1])]
    return max(e if math.isfinite(e) else math.inf for e in errors)


def leakage_per_group(problem):
    leakage = problem.ComputeLeakage(["zmin", "zmax"])
    return [float(leakage["zmin"][g] + leakage["zmax"][g]) for g in range(2)]


def dict_layout(table, order):
    tables = table.get("species")
    if set(table) != UNTYPED_KEYS | {"species"} or not isinstance(tables, dict):
        return 0
    if list(tables) != order:
        return 0
    for t in tables.values():
        if set(t) != SPECIES_KEYS or not all(isinstance(v, float) for v in t.values()):
            return 0
    return 1


def forward_hand(phi0, phi1, sigma_a0):
    neutron_abs = sigma_a0 * phi0 * 10.0
    photon_abs = 0.08 * phi1 * 10.0
    transfer = 0.3 * phi0 * 10.0
    return {
        "neutron": {"absorption_rate": neutron_abs, "production_rate": 10.0,
                    "cross_species_transfer_rate": 0.0},
        "photon": {"absorption_rate": photon_abs, "production_rate": 0.0,
                   "cross_species_transfer_rate": transfer},
        "total": {"absorption_rate": neutron_abs + photon_abs - transfer, "production_rate": 10.0},
    }


ADJOINT_HAND = {
    "neutron": {"absorption_rate": 37.5, "production_rate": 0.0,
                "cross_species_transfer_rate": 37.5},
    "photon": {"absorption_rate": 10.0, "production_rate": 10.0,
               "cross_species_transfer_rate": 0.0},
    "total": {"absorption_rate": 10.0, "production_rate": 10.0},
}


def rz_case():
    radius, height = 1.0, 1.0
    grid = OrthogonalMeshGenerator(
        node_sets=[[radius * i / 4 for i in range(5)], [height * i / 2 for i in range(3)]],
        coord_sys="cylindrical",
    ).Execute()
    grid.SetUniformBlockID(0)
    xs = load_xs("rz", xs_text("SA"))
    problem = DiscreteOrdinatesCurvilinearProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLCProductQuadrature2DRZ(
                    n_polar=4, n_azimuthal=8, scattering_order=0),
                "angle_aggregation_type": "azimuthal",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 1000,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 0.0])],
        boundary_conditions=[
            {"name": "rmin", "type": "reflecting"},
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
            {"name": "rmax", "type": "isotropic", "group_strength": [2.0, 7.5]},
        ],
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
    )
    table = solve(problem)
    phi_int = flux_integrals(problem)
    volume = math.pi * radius * radius * height
    return table, phi_int, volume


G4_SPECIES = ("neutron", "neutron", "photon", "electron")
G4_SIGMA_T = (1.0, 0.8, 0.5, 2.0)
G4_TRANSFERS = [(0, 0, 0.3), (0, 1, 0.2), (1, 1, 0.2), (1, 2, 0.3), (2, 2, 0.1), (2, 3, 0.2),
                (3, 3, 0.5)]
G4_INFLOW = [1.0, 2.0, 3.0, 4.0]


def g4_xs():
    lines = ["NUM_GROUPS 4", "NUM_MOMENTS 1", "PARTICLE_TYPES_BEGIN"]
    lines += [f"{g} {name}" for g, name in enumerate(G4_SPECIES)]
    lines += ["PARTICLE_TYPES_END", "SIGMA_T_BEGIN"]
    lines += [f"{g} {value!r}" for g, value in enumerate(G4_SIGMA_T)]
    lines += ["SIGMA_T_END", "TRANSFER_MOMENTS_BEGIN"]
    lines += [f"M_GFROM_GTO_VAL 0 {f} {t} {v!r}" for f, t, v in G4_TRANSFERS]
    lines.append("TRANSFER_MOMENTS_END")
    return load_xs("g4", "\n".join(lines) + "\n")


def groupsets_case():
    xs = g4_xs()
    grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(11)]]).Execute()
    grid.SetUniformBlockID(0)
    groupset = {
        "inner_linear_method": "petsc_gmres",
        "l_abs_tol": 1.0e-13,
        "l_max_its": 1000,
        "gmres_restart_interval": 30,
    }
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=4,
        groupsets=[
            dict(groupset, groups_from_to=groups,
                 angular_quadrature=GLProductQuadrature1DSlab(n_polar=8, scattering_order=0))
            for groups in ((0, 1), (2, 3))
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "zmin", "type": "isotropic", "group_strength": G4_INFLOW},
            {"name": "zmax", "type": "isotropic", "group_strength": G4_INFLOW},
        ],
        options={
            "ags_tolerance": 1.0e-12,
            "max_ags_iterations": 100,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )
    table = solve(problem)
    phi_int = flux_integrals(problem, num_groups=4)
    leakage = problem.ComputeLeakage(["zmin", "zmax"])
    net = [float(leakage["zmin"][g] + leakage["zmax"][g]) for g in range(4)]

    names = ["neutron", "photon", "electron"]
    sigma_a = [G4_SIGMA_T[g] - sum(v for f, t, v in G4_TRANSFERS
                                   if f == g and G4_SPECIES[t] == G4_SPECIES[g])
               for g in range(4)]
    tables = species_tables(table)
    out = [f"PTB_GS_SPECIES_ORDER={int(list(tables) == names)}"]
    if set(tables) != set(names):
        ratio_err = net_err = integral_err = math.inf
    else:
        ratio_err = max(err(tables[s]["inflow_rate"] / table["inflow_rate"], ref)
                        for s, ref in zip(names, (0.3, 0.3, 0.4)))
        net_err = max(err(tables[s]["outflow_rate"] - tables[s]["inflow_rate"],
                          sum(net[g] for g in range(4) if G4_SPECIES[g] == s)) for s in names)
        errors = [err(tables[s]["absorption_rate"],
                      sum(sigma_a[g] * phi_int[g] for g in range(4) if G4_SPECIES[g] == s))
                  for s in names]
        errors += [err(tables["photon"]["cross_species_transfer_rate"], 0.3 * phi_int[1]),
                   err(tables["electron"]["cross_species_transfer_rate"], 0.2 * phi_int[2]),
                   abs(tables["neutron"]["cross_species_transfer_rate"])
                   / tables["neutron"]["absorption_rate"]]
        integral_err = max(e if math.isfinite(e) else math.inf for e in errors)
    out.append(f"PTB_GS_INFLOW_RATIO_MAX_ERR={ratio_err:.6e}")
    out.append(f"PTB_GS_NET_OUTFLOW_MAX_ERR={net_err:.6e}")
    out.append(f"PTB_GS_INTEGRAL_MAX_ERR={integral_err:.6e}")
    out.append(f"PTB_GS_CLOSURE_MAX={closure_max(table):.6e}")
    out.append(f"PTB_GS_IDENTITY_MAX={identity_max(table):.6e}")
    gain = table["production_rate"] + table["inflow_rate"]
    out.append(f"PTB_GS_TOTAL_BALANCE_REL={abs(table['balance']) / gain:.6e}")
    return table, out


PART = globals().get("part")
if PART not in (None, "groupsets"):
    raise ValueError('part must be "groupsets" or absent')


if __name__ == "__main__" and PART == "groupsets":
    table, out = groupsets_case()
    if rank == 0:
        print(f"PTB_TABLE G4 {table!r}")
        for line in out:
            print(line)
elif __name__ == "__main__":
    out = []
    results = {}

    # Infinite medium, forward
    hands = {
        "H2_SA": forward_hand(2.0, 7.5, 0.5),
        "H2_NOSA": forward_hand(2.0, 7.5, 0.5),
        "H2M_NOSA": forward_hand(2.5, 9.375, 0.4),
        "H2P1_SA": forward_hand(2.0, 7.5, 0.5),
    }
    variants = {"H2_SA": "SA", "H2_NOSA": "noSA", "H2M_NOSA": "H2m", "H2P1_SA": "H2p1"}
    for case, variant in variants.items():
        xs = load_xs(case, xs_text(variant))
        table = solve(slab_problem(xs, [1.0, 0.0]), log_balance=(case == "H2_NOSA"))
        results[case] = table
        out.append(f"PTB_{case}_HAND_MAX_ERR={hand_max_err(table, hands[case]):.6e}")
        out.append(f"PTB_{case}_BALANCE_MAX_ABS={balance_max_abs(table):.6e}")
        out.append(f"PTB_{case}_REFLECT_MAX_REL={reflect_max_rel(table):.6e}")
        out.append(f"PTB_{case}_IDENTITY_MAX={identity_max(table):.6e}")

    untyped = solve(slab_problem(load_xs("untyped", xs_text("noSA", species=None)), [1.0, 0.0]))
    out.append("PTB_H2_NOSA_T2_VS_UNTYPED="
               f"{err(results['H2_NOSA']['absorption_rate'], untyped['absorption_rate']):.6e}")

    # Infinite medium, adjoint
    for case, variant in (("ADJ_SA", "SA"), ("ADJ_NOSA", "noSA")):
        xs = load_xs(case, xs_text(variant))
        table = solve(slab_problem(xs, [0.0, 1.0], adjoint=True))
        results[case] = table
        out.append(f"PTB_{case}_HAND_MAX_ERR={hand_max_err(table, ADJOINT_HAND):.6e}")
        out.append(f"PTB_{case}_BALANCE_MAX_ABS={balance_max_abs(table):.6e}")
        out.append(f"PTB_{case}_REFLECT_MAX_REL={reflect_max_rel(table):.6e}")
        out.append(f"PTB_{case}_IDENTITY_MAX={identity_max(table):.6e}")
    adj_untyped = solve(slab_problem(load_xs("adj_untyped", xs_text("SA", species=None)),
                                     [0.0, 1.0], adjoint=True))
    typed = results["ADJ_SA"]
    adj_diff = max(
        err(typed["absorption_rate"], adj_untyped["absorption_rate"]),
        err(typed["production_rate"], adj_untyped["production_rate"]),
        err(typed["inflow_rate"], adj_untyped["inflow_rate"]),
        err(typed["outflow_rate"], adj_untyped["outflow_rate"]),
        abs(typed["balance"] - adj_untyped["balance"]) / adj_untyped["production_rate"],
    )
    out.append(f"PTB_ADJ_TOTAL_VS_UNTYPED={adj_diff:.6e}")

    # Vacuum faces, forward and adjoint
    for case, source, adjoint in (("FWD", [1.0, 0.0], False), ("ADJ", [0.0, 1.0], True)):
        problem = slab_problem(load_xs(f"vac_{case}", xs_text("noSA")), source, faces="vacuum",
                               adjoint=adjoint)
        table = solve(problem)
        phi_int = flux_integrals(problem)
        leak = leakage_per_group(problem)
        out.append(f"PTB_VAC_{case}_CLOSURE_MAX={closure_max(table):.6e}")
        out.append(f"PTB_VAC_{case}_INTEGRAL_MAX_ERR="
                   f"{integral_max_err(table, phi_int, (0.5, 0.08), 0.3, adjoint, leak):.6e}")
        out.append(f"PTB_VAC_{case}_IDENTITY_MAX={identity_max(table):.6e}")
        gain = table["production_rate"] + table["inflow_rate"]
        out.append(f"PTB_VAC_{case}_TOTAL_BALANCE_REL={abs(table['balance']) / gain:.6e}")

    # RZ cylinder
    table, phi_int, volume = rz_case()
    out.append(f"PTB_RZ_PHI_0_OVER_EXACT={phi_int[0] / (2.0 * volume):.12e}")
    rz_err = integral_max_err(table, phi_int, (0.5, 0.08), 0.3, False)
    out.append(f"PTB_RZ_INTEGRAL_MAX_ERR={rz_err:.6e}")
    out.append(f"PTB_RZ_CLOSURE_MAX={closure_max(table):.6e}")
    out.append(f"PTB_RZ_IDENTITY_MAX={identity_max(table):.6e}")

    # Dictionary layout
    out.append(f"PTB_DICT_UNTYPED_KEYS={int(set(untyped) == UNTYPED_KEYS)}")
    out.append(f"PTB_DICT_UNTYPED_ADJOINT_KEYS={int(set(adj_untyped) == UNTYPED_KEYS)}")
    layout = all(dict_layout(results[case], ["neutron", "photon"]) for case in results)
    out.append(f"PTB_DICT_TYPED_LAYOUT={int(layout)}")
    swapped = solve(slab_problem(load_xs("swap", xs_text("SA", swap=True)), [0.0, 1.0]))
    out.append(f"PTB_DICT_SWAPPED_LAYOUT={dict_layout(swapped, ['photon', 'neutron'])}")
    out.append(f"PTB_SWAPPED_HAND_MAX_ERR={hand_max_err(swapped, hands['H2_SA']):.6e}")

    if rank == 0:
        for name, table in results.items():
            print(f"PTB_TABLE {name} {table!r}")
        for line in out:
            print(line)
