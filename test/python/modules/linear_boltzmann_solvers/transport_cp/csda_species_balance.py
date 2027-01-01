#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
CSDA balance entries per particle species.

Cases (the argument case="CU", "SIGN", "NEG" or "ONE" selects one; without it all run):
  CU: the CSDA form of the copper library of transport_1d_cepxs_ii3d (40 electron and 40 photon
    groups, P15) labeled ["electron", "photon"], on its 0.07 cm slab with 50 cells, a normally
    incident unit-current electron beam in group 0 on zmin and vacuum on zmax.
  SIGN: the five-group fixture of csda_charge_sign (electron groups 0-1, a photon group 2,
    positron groups 3-4; material A with stopping power in both charged blocks, material B only in
    the positron block; no transfers), a positron source in material B. Only positrons move, so
    the electron and photon tables are zero and the positron table carries all of the deposition.
  NEG: a five-group fixture with the same energy structure (centers: electron 2.5, 1.5; photon
    2.0; positron 2.5, 1.5 MeV), sigma_t 1 and self-scatter 0.1 in every group, stopping power 0.8
    in the charged groups, the within-species transfers 0 -> 1 and 3 -> 4 of 0.1, and the
    cross-species transfers photon -> electron (2 -> 1) of 0.1, electron -> photon (1 -> 2) of
    0.05, positron -> photon (3 -> 2) of -0.2, a negative entry as in the positron rows of CEPXS
    libraries, and photon -> positron (2 -> 3) of 0.1. A 4 cm slab with 16 cells and reflecting
    faces (an infinite medium) and sources (1, 0, 2, 2, 0) in the groups. The photon's net
    cross-species transfer 0.05 Phi_1 - 0.2 Phi_3 is negative.
  ONE: the NEG problem stopped after a single transport sweep (petsc_richardson with
    l_max_its = 1), a state whose species balances are not zero and whose particle and energy
    balances differ. It logs its tables (compute_balance=True).

Checks (<case> as above):
  CSS_<case>_BALANCE_MAX: the largest |csda_particle_balance| and |csda_energy_balance| of the
    species and of the total. At most 1.4e-11 (CU), 4e-14 (SIGN), and 6e-15 (NEG) on one and two
    ranks; the bound of 1e-10 is fixed.
  CSS_CU_INFLOW: the total in-flow, the unit current of the beam. The beam enters in the first group
    of the electrons, so theirs is the same and that of the photons is 0 (CSS_CU_INFLOW_SPLIT).
  CSS_<case>_IDENTITY_MAX: the sums over species of csda_particle_deposition_rate, the CSDA energy
    production, inflow and outflow, and production, inflow and outflow against the totals; the
    species' absorption less their transfers against the total absorption; and the energy
    identity sum_s (csda_energy_collision_loss_rate_s + csda_energy_continuous_loss_rate_s) -
    sum_s csda_energy_cross_species_transfer_rate_s against the total collision and continuous
    loss, (E_prod + E_net_in) - csda_energy_balance (E_prod + E_in) of the total table (relative).
  CSS_<case>_LAYOUT: 1 when species is keyed in the group order of first appearance and each
    species holds exactly the rate keys without balance, plus the nine CSDA keys.
  CSS_SIGN_DEPOSITION_SPLIT: the largest of |deposition_electron|, |deposition_photon| and the
    relative error of the positron deposition against the total.
  CSS_NEG_PHOTON_TRANSFER_NEGATIVE: 1 when the photon's cross-species transfer is negative.
  CSS_NEG_HAND_MAX_ERR: against the group flux integrals Phi_g of the run: each species'
    absorption sum sigma_a,g Phi_g, production and its energy, in-flow and out-flow (each face
    crossed by the quadrature's partial current of the uniform isotropic flux) and their energy,
    cross-species transfer and its energy-weighted form (each entry times the receiving group's
    midpoint energy and the sending group's flux), and its collision energy loss
    sum_{g in s} Phi_g (E_g sigma_t,g - sum_{h in s} E_h S(g -> h)); the photon deposition
    exactly 0.
  CSS_NEG_DEFICIT_MAX_ERR: with the converged flux held, the sources halved: each species' particle
    and energy balances against -Q_s / 2 / (Q_s / 2 + inflow_s + |transfer_s|) and
    -E_s / 2 / (E_s / 2 + energy inflow_s + |energy transfer_s|), Q_s and E_s the species' full
    source and its energy (absolute error).
  CSS_ONE_ELECTRON_PARTICLE_BALANCE, CSS_ONE_ELECTRON_ENERGY_BALANCE: the electron's CSDA particle
    and energy balances after the single sweep, as returned in the table. (The photon has one
    group, so its two balances are equal: every energy term is its particle term times the group's
    energy.)
  CSS_ONE_DISTINCT: 1 when the electron's energy balance exceeds 1e-6 in magnitude and differs, by
    more than 1e-3 of its magnitude, from the particle balance of every species and from the total
    energy balance, and each value that a log check reads differs as much from the same entry of
    every later species.
The ONE solve, and no other, logs its tables (compute_balance=True). The log checks read the
balances of every species and the transfers of the photon and the positron (also printed as
CSS_ONE_<species>_*). A log check passes on any later line that has its value, so the values differ,
which the zero balances of a converged solve would not, and each entry that is read in one block is
also read in every later block.
"""

import math
import os
import struct
import sys
import tempfile

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.math import AngularFluxFunction
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
    from pyopensn.source import VolumetricSource
    from pyopensn.xs import MultiGroupXS
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
    from pyopensn.logvol import RPPLogicalVolume

RATE_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
             "cross_species_transfer_rate"}
CSDA_KEYS = {"csda_particle_deposition_rate", "csda_particle_balance",
             "csda_energy_production_rate", "csda_energy_inflow_rate", "csda_energy_outflow_rate",
             "csda_energy_collision_loss_rate", "csda_energy_continuous_loss_rate",
             "csda_energy_cross_species_transfer_rate", "csda_energy_balance"}
ORDER = ["electron", "photon", "positron"]

# NEG fixture
NEG_SPECIES = ["electron", "electron", "photon", "positron", "positron"]
NEG_ENERGY = [2.5, 1.5, 2.0, 2.5, 1.5]
NEG_SIGMA_T = 1.0
NEG_STOPPING = [0.8, 0.8, 0.0, 0.8, 0.8]
# (from, to, value), P0
NEG_TRANSFERS = [(g, g, 0.1) for g in range(5)] + [
    (0, 1, 0.1), (3, 4, 0.1), (2, 1, 0.1), (1, 2, 0.05), (3, 2, -0.2), (2, 3, 0.1)]
NEG_SOURCE = [1.0, 0.0, 2.0, 2.0, 0.0]
NEG_LENGTH = 4.0


def write_bxslib(title, table, num_entries, total_row, self_row):
    """Write a one-material, P0 CEPXS CSDA fixture, shared by ranks; returns its path."""
    path = None
    if rank == 0:
        with tempfile.NamedTemporaryFile(dir=os.getcwd(), suffix=".bxslib", delete=False) as f:
            path = f.name

            def record(payload):
                marker = struct.pack("<I", len(payload))
                f.write(marker + payload + marker)

            record(title)
            record(struct.pack("<8i", 5, 1, num_entries, total_row, self_row, 1, 0, 1))
            record(struct.pack("<6d", 3.0, 2.0, 1.0, 1.0, 2.0, 1.0))
            record(struct.pack(f"<{num_entries * 5}d", *table))
    return comm.bcast(path, root=0)


def load_fixture(path):
    xs = MultiGroupXS()
    xs.LoadFromCEPXS(path, material_id=0, csda_format=True, particle_order=ORDER)
    comm.Barrier()
    if rank == 0:
        os.remove(path)
    return xs


def sign_xs(stopping):
    """The fixture of csda_charge_sign: 11 entries, total in row 8, self-scatter in row 9."""
    table = [0.0] * 55
    for g in range(5):
        table[11 * g + 1] = 0.01
        table[11 * g + 2] = 0.1
        table[11 * g + 4] = stopping[g]
        table[11 * g + 7] = 0.1
    return load_fixture(write_bxslib(b"CSDA SPECIES SIGN", table, 11, 8, 9))


def neg_xs():
    """13 entries: total in row 8 (index 7), upscatter from g + 1 in index 8, self-scatter in row
    10 (index 9), downscatter from g - 1 in index 10."""
    n = 13
    table = [0.0] * (n * 5)
    for g in range(5):
        table[n * g + 1] = 0.01
        table[n * g + 2] = 0.1
        table[n * g + 4] = NEG_STOPPING[g]
        table[n * g + 7] = NEG_SIGMA_T
    for g_from, g_to, value in NEG_TRANSFERS:
        table[n * g_to + 9 + (g_to - g_from)] = value
    return load_fixture(write_bxslib(b"CSDA SPECIES NEGATIVE TRANSFER", table, n, 8, 10))


def make_normal_beam(quadrature):
    """A unit-current normal beam in group 0 on the most-forward ordinate."""
    incoming = [
        (n, float(omega.z), float(quadrature.weights[n]))
        for n, omega in enumerate(quadrature.omegas)
        if float(omega.z) > 0.0 and float(quadrature.weights[n]) > 0.0
    ]
    direction, mu, weight = max(incoming, key=lambda item: item[1])
    angular_flux = 1.0 / (mu * weight)

    def boundary_flux(group, angle):
        if group == 0 and angle == direction:
            return angular_flux
        return 0.0

    return AngularFluxFunction(boundary_flux)


def groupset(num_groups, quadrature, tol, single_sweep=False):
    if single_sweep:
        method = {"inner_linear_method": "petsc_richardson", "l_max_its": 1}
    else:
        method = {"inner_linear_method": "petsc_gmres", "l_abs_tol": tol, "l_max_its": 5000,
                  "gmres_restart_interval": 300}
    return {
        "groups_from_to": (0, num_groups - 1),
        "angular_quadrature": quadrature,
        "angle_aggregation_type": "single",
        **method,
    }


def options():
    return {"csda_enabled": True, "verbose_inner_iterations": False,
            "verbose_outer_iterations": False}


def solve(problem, log_balance=False):
    solver = SteadyStateSourceSolver(problem=problem, compute_balance=log_balance)
    solver.Initialize()
    solver.Execute()
    return solver, solver.ComputeBalanceTable()


def flux_integrals(problem, num_groups):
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


def finite_max(values):
    return max(v if math.isfinite(v) else math.inf for v in values)


def total_loss(t):
    """Total collision plus continuous energy loss, from the total table's energy balance."""
    net_in = t["csda_energy_inflow_rate"] - t["csda_energy_outflow_rate"]
    return (t["csda_energy_production_rate"] + net_in
            - t["csda_energy_balance"] * (t["csda_energy_production_rate"]
                                          + t["csda_energy_inflow_rate"]))


def total_loss_reflecting(t):
    """As total_loss, for reflecting faces, whose net energy inflow is zero."""
    return (t["csda_energy_production_rate"]
            - t["csda_energy_balance"] * (t["csda_energy_production_rate"]
                                          + t["csda_energy_inflow_rate"]))


def judge(name, table, order, out, reflecting):
    species = table.get("species", {})
    layout = list(species) == order and all(set(t) == RATE_KEYS | CSDA_KEYS
                                            for t in species.values())
    out.append(f"CSS_{name}_LAYOUT={int(layout)}")
    if not layout:
        return species
    rows = list(species.values())
    worst = finite_max([abs(t[f"csda_{kind}_balance"]) for t in [table, *rows]
                        for kind in ("particle", "energy")])
    out.append(f"CSS_{name}_BALANCE_MAX={worst:.6e}")
    loss = total_loss_reflecting(table) if reflecting else total_loss(table)
    identity = [
        err(sum(t["csda_particle_deposition_rate"] for t in rows),
            table["csda_particle_deposition_rate"]),
        err(sum(t["absorption_rate"] for t in rows)
            - sum(t["cross_species_transfer_rate"] for t in rows), table["absorption_rate"]),
        err(sum(t["csda_energy_collision_loss_rate"] + t["csda_energy_continuous_loss_rate"]
                for t in rows)
            - sum(t["csda_energy_cross_species_transfer_rate"] for t in rows), loss),
    ]
    for key in ("production_rate", "inflow_rate", "outflow_rate", "csda_energy_production_rate",
                "csda_energy_inflow_rate", "csda_energy_outflow_rate"):
        identity.append(err(sum(t[key] for t in rows), table[key]))
    out.append(f"CSS_{name}_IDENTITY_MAX={finite_max(identity):.6e}")
    return species


def cu_case(out):
    xs = MultiGroupXS()
    xs.LoadFromCEPXS(
        os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../assets/xs",
                                     "Cu_40ge_40gp_p15_CEPXS_CSDA.bxslib")),
        material_id=0,
        csda_format=True,
        particle_order=["electron", "photon"],
    )
    nodes = [i * 0.07 / 50 for i in range(51)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    quadrature = GLProductQuadrature1DSlab(n_polar=16, scattering_order=xs.scattering_order)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=xs.num_groups,
        groupsets=[groupset(xs.num_groups, quadrature, 1.0e-13)],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "zmin", "type": "arbitrary", "function": make_normal_beam(quadrature)},
            {"name": "zmax", "type": "vacuum"},
        ],
        options=options(),
    )
    _, table = solve(problem)
    species = judge("CU", table, ["electron", "photon"], out, reflecting=False)
    out.append(f"CSS_CU_INFLOW={table['inflow_rate']:.15e}")
    if species:
        split = finite_max([err(species["electron"]["inflow_rate"], 1.0),
                            err(species["photon"]["inflow_rate"], 0.0)])
        out.append(f"CSS_CU_INFLOW_SPLIT={split:.6e}")
    return table


def sign_case(out):
    grid = OrthogonalMeshGenerator(node_sets=[[i / 16 for i in range(17)]]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=0.5, zmax=1.0), 1, True)
    both_blocks = sign_xs([0.8, 0.8, 0.0, 0.8, 0.8])
    positron_only = sign_xs([0.0, 0.0, 0.0, 0.8, 0.8])
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=5,
        groupsets=[groupset(5, GLProductQuadrature1DSlab(n_polar=4, scattering_order=0), 1e-12)],
        xs_map=[{"block_ids": [0], "xs": both_blocks}, {"block_ids": [1], "xs": positron_only}],
        volumetric_sources=[VolumetricSource(block_ids=[1],
                                             group_strength=[0.0, 0.0, 0.0, 1.0, 0.0])],
        boundary_conditions=[{"name": name, "type": "reflecting"} for name in ("zmin", "zmax")],
        options=options(),
    )
    _, table = solve(problem)
    species = judge("SIGN", table, ORDER, out, reflecting=True)
    if species:
        split = finite_max([abs(species["electron"]["csda_particle_deposition_rate"]),
                            abs(species["photon"]["csda_particle_deposition_rate"]),
                            err(species["positron"]["csda_particle_deposition_rate"],
                                table["csda_particle_deposition_rate"])])
        out.append(f"CSS_SIGN_DEPOSITION_SPLIT={split:.6e}")
    out.append(f"CSS_SIGN_DEPOSITION={table['csda_particle_deposition_rate']:.12e}")
    return table


def neg_source(problem, factor):
    problem.SetVolumetricSources(clear_volumetric_sources=True)
    problem.SetVolumetricSources(volumetric_sources=[
        VolumetricSource(block_ids=[0], group_strength=[factor * q for q in NEG_SOURCE])])


def neg_hand(species, phi, quadrature):
    """Species rates from flux integrals: absorption, production, in-flow and out-flow, transfers,
    and their energy forms, and the collision energy loss. The uniform isotropic flux phi_g
    crosses each reflecting face as the partial current c phi_g, c = sum_{mu > 0} w mu / sum w."""
    weights = [float(w) for w in quadrature.weights]
    mus = [float(omega.z) for omega in quadrature.omegas]
    c = sum(w * mu for w, mu in zip(weights, mus) if mu > 0.0) / sum(weights)
    names = sorted(set(NEG_SPECIES), key=NEG_SPECIES.index)
    keys = ("absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
            "cross_species_transfer_rate", "csda_energy_production_rate",
            "csda_energy_inflow_rate", "csda_energy_outflow_rate",
            "csda_energy_cross_species_transfer_rate", "csda_energy_collision_loss_rate")
    hand = {s: {k: 0.0 for k in keys} for s in names}
    for g in range(5):
        s = NEG_SPECIES[g]
        current = 2.0 * c * phi[g] / NEG_LENGTH
        hand[s]["production_rate"] += NEG_SOURCE[g] * NEG_LENGTH
        hand[s]["csda_energy_production_rate"] += NEG_ENERGY[g] * NEG_SOURCE[g] * NEG_LENGTH
        for side in ("inflow_rate", "outflow_rate"):
            hand[s][side] += current
            hand[s]["csda_energy_" + side] += NEG_ENERGY[g] * current
    out_same = [0.0] * 5
    out_energy_same = [0.0] * 5
    for g_from, g_to, value in NEG_TRANSFERS:
        s_from, s_to = NEG_SPECIES[g_from], NEG_SPECIES[g_to]
        if s_from == s_to:
            out_same[g_from] += value
            out_energy_same[g_from] += NEG_ENERGY[g_to] * value
        else:
            hand[s_to]["cross_species_transfer_rate"] += value * phi[g_from]
            hand[s_to]["csda_energy_cross_species_transfer_rate"] += (
                NEG_ENERGY[g_to] * value * phi[g_from])
    for g in range(5):
        s = NEG_SPECIES[g]
        hand[s]["absorption_rate"] += (NEG_SIGMA_T - out_same[g]) * phi[g]
        hand[s]["csda_energy_collision_loss_rate"] += (
            NEG_ENERGY[g] * NEG_SIGMA_T - out_energy_same[g]) * phi[g]
    errors = [abs(species["photon"]["csda_particle_deposition_rate"])]
    for s, values in hand.items():
        for key, value in values.items():
            errors.append(err(species[s][key], value))
    return finite_max(errors)


def neg_problem(single_sweep=False):
    grid = OrthogonalMeshGenerator(
        node_sets=[[NEG_LENGTH * i / 16 for i in range(17)]]).Execute()
    grid.SetUniformBlockID(0)
    quadrature = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=5,
        groupsets=[groupset(5, quadrature, 1e-13, single_sweep)],
        xs_map=[{"block_ids": [0], "xs": neg_xs()}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=list(NEG_SOURCE))],
        boundary_conditions=[{"name": name, "type": "reflecting"} for name in ("zmin", "zmax")],
        options=options(),
    )
    return problem, quadrature


def neg_case(out):
    problem, quadrature = neg_problem()
    solver, table = solve(problem)
    species = judge("NEG", table, ORDER, out, reflecting=True)
    if not species:
        return table, None
    photon_transfer = species["photon"]["cross_species_transfer_rate"]
    out.append(f"CSS_NEG_PHOTON_TRANSFER_NEGATIVE={int(photon_transfer < 0.0)}")
    out.append(f"CSS_NEG_PHOTON_TRANSFER={photon_transfer:.12e}")
    phi = flux_integrals(problem, 5)
    out.append(f"CSS_NEG_HAND_MAX_ERR={neg_hand(species, phi, quadrature):.6e}")

    # Sources halved with the converged flux held: the residual of each species is minus half
    # its source (particles) and minus half its source energy.
    neg_source(problem, 0.5)
    deficit = solver.ComputeBalanceTable()
    errors = []
    for s in ORDER:
        groups = [g for g in range(5) if NEG_SPECIES[g] == s]
        q = sum(NEG_SOURCE[g] for g in groups) * NEG_LENGTH
        e = sum(NEG_ENERGY[g] * NEG_SOURCE[g] for g in groups) * NEG_LENGTH
        t = deficit["species"][s]
        particle = -0.5 * q / (0.5 * q + abs(t["inflow_rate"])
                               + abs(t["cross_species_transfer_rate"]))
        energy = -0.5 * e / (0.5 * e + abs(t["csda_energy_inflow_rate"])
                             + abs(t["csda_energy_cross_species_transfer_rate"]))
        errors.append(abs(t["csda_particle_balance"] - particle))
        errors.append(abs(t["csda_energy_balance"] - energy))
    out.append(f"CSS_NEG_DEFICIT_MAX_ERR={finite_max(errors):.6e}")
    return table, deficit


def one_case(out):
    problem, _ = neg_problem(single_sweep=True)
    _, table = solve(problem, log_balance=True)
    species = table.get("species", {})
    if list(species) != ORDER:
        out.append("CSS_ONE_DISTINCT=0")
        return table
    electron = species["electron"]["csda_energy_balance"]
    others = [t["csda_particle_balance"] for t in species.values()]
    others.append(table["csda_energy_balance"])
    distinct = abs(electron) > 1.0e-6 and all(abs(electron - v) > 1.0e-3 * abs(electron)
                                              for v in others)
    for s, key in (("electron", "csda_particle_balance"), ("electron", "csda_energy_balance"),
                   ("photon", "cross_species_transfer_rate"), ("photon", "csda_particle_balance"),
                   ("photon", "csda_energy_balance"), ("positron", "cross_species_transfer_rate"),
                   ("positron", "csda_particle_balance"), ("positron", "csda_energy_balance")):
        value = species[s][key]
        distinct = distinct and all(abs(value - species[later][key]) > 1.0e-3 * abs(value)
                                    for later in ORDER[ORDER.index(s) + 1:])
        label = key.removeprefix("csda_").removesuffix("_rate").upper()
        out.append(f"CSS_ONE_{s.upper()}_{label}={value:.12e}")
    out.append(f"CSS_ONE_DISTINCT={int(distinct)}")
    return table


CASE = globals().get("case")
if CASE not in (None, "CU", "SIGN", "NEG", "ONE"):
    raise ValueError('case must be "CU", "SIGN", "NEG", "ONE" or absent')

if __name__ == "__main__":
    out = []
    tables = []
    if CASE in (None, "CU"):
        tables.append(("CU", cu_case(out)))
    if CASE in (None, "SIGN"):
        tables.append(("SIGN", sign_case(out)))
    if CASE in (None, "NEG"):
        table, deficit = neg_case(out)
        tables += [("NEG", table), ("NEG_DEFICIT", deficit)]
    if CASE in (None, "ONE"):
        tables.append(("ONE", one_case(out)))
    if rank == 0:
        for name, table in tables:
            print(f"CSS_TABLE {name} {table!r}")
        for line in out:
            print(line)
