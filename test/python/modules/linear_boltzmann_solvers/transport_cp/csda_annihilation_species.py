#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Positron annihilation photons in the balance tables of each particle species.

A five-group CSDA fixture with the particle order electron, positron, photon. The bounds record
(2.0, 0.4, 1.0, 0.4, 1.2, 0.3) MeV gives an electron group 0 of [0.4, 2.0], adjacent positron groups
1 [1.0, 2.0] and 2 [0.4, 1.0], and photon groups 3 [1.2, 2.0] and 4 [0.3, 1.2]. Only photon group 4
receives the annihilation photons, at its center 0.75 MeV; the electron group 0 also contains the
electron rest energy, and the positron cutoff group 2 has center 0.7 MeV. sigma_t is 1/cm and the
self-scatter 0.1/cm in every group, the stopping power 0.8 MeV/cm in the charged groups, and the
P0 transfers are 0 -> 3 of 0.1, 3 -> 0 of 0.05, 1 -> 2 of 0.1, 2 -> 4 of 0.05 and 3 -> 4 of 0.1
(none into a positron group from another species). A reflecting 2 cm slab of 32 cells: block 0,
z in [0, 0.5], an untyped five-group material with sigma_t 1/cm and no transfers or stopping power,
so that the problem's species map, not every material's particle types, labels its groups; block 1
the fixture. Groupsets (0, 2) and (3, 4); GMRES to 1e-13 and the across-groupset iteration to 1e-12.

Cases:
  ANN: sources (1, 2, 0, 0.5, 0) per cm in block 1.
  ELE: an electron source of 1 per cm in group 0 of block 1 only.
  REF: the fixture on both blocks, labeled electron, positron, photon on block 0 and positron,
    electron, photon on block 1, which conflict, with groupsets (0, 0) and (1, 4).

Checks (A = the total production_rate less the fixed source 1.5 (1 + 2 + 0.5), the annihilation
photons; Phi_g^b the integral of the group flux over block b):
  CAS_ANN_LAYOUT: 1 when species is keyed electron, positron, photon and the photon dictionary
    holds the rate and CSDA keys plus annihilation_photon_rate and
    csda_energy_annihilation_photon_rate, the others the rate and CSDA keys only.
  CAS_ANN_ANNIHILATION: A (positive).
  CAS_ANN_PAIR_ERR: |A / (2 positron csda_particle_deposition_rate) - 1|.
  CAS_ANN_HAND_MAX_ERR: relative errors against flux integrals of: annihilation_photon_rate
    against A; csda_energy_annihilation_photon_rate against 0.75 A; each species'
    cross_species_transfer_rate against its P0 gain sum S(h -> g) Phi_h^1 (g in the species, h not),
    plus A for the photon; its csda_energy_cross_species_transfer_rate against the gain with each
    entry times the receiving group's center, plus 0.75 A for the photon; each species'
    absorption_rate against sum_g (sigma_t,g - sum_{h same species} S(g -> h)) Phi_g^1 + Phi_g^0;
    each species' production_rate against its source.
  CAS_ANN_TOTAL_MAX_ERR: the total absorption_rate against the species absorption less their
    transfers other than the annihilation photons, and the total production_rate against the
    species production plus A (relative).
  CAS_ANN_BALANCE_MAX: the largest |csda_particle_balance| and |csda_energy_balance| of the total
    and of each species.
  CAS_ELE_LAYOUT: as CAS_ANN_LAYOUT for ELE.
  CAS_ELE_SOURCE_ERR: relative errors of the electron production_rate and of the total
    production_rate against the source 1.5 (1 per cm over block 1, 1.5 cm; no annihilation
    photons are produced, so the total is the source alone).
  CAS_ELE_DEPOSITION_POSITIVE: 1 when the electron csda_particle_deposition_rate is finite and
    positive (the electrons slow down out of group 0, the only electron group).
  CAS_ELE_POSITRON_MAX: the largest |rate| of the positron table (absorption, production, inflow,
    outflow, transfer, deposition) and |annihilation_photon_rate| of the photon (exactly 0: no
    slowing down crosses from the electron group into the adjacent positron group).
  CAS_ELE_HAS_KEY: 1 when the photon still holds annihilation_photon_rate (the coupling exists).
  CAS_ELE_BALANCE_MAX: as CAS_ANN_BALANCE_MAX for ELE.
  CAS_REF_PREFIX: 1 when the refusal is the problem's collected configuration error.
  CAS_REF_CONFLICT: 1 when it names the conflicting species of group 0.
  CAS_REF_SPLIT: 1 when it reports the charged range [0, 2], left unsplit by the groups of
    unknown species, as split across groupsets.
"""

import math
import os
import struct
import sys
import tempfile

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume

ORDER = ["electron", "positron", "photon"]
SPECIES = ["electron", "positron", "positron", "photon", "photon"]
BOUNDS = [2.0, 0.4, 1.0, 0.4, 1.2, 0.3]
CENTER = [1.2, 1.5, 0.7, 1.6, 0.75]
ANNIHILATION_CENTER = 0.75
SIGMA_T = 1.0
STOPPING = [0.8, 0.8, 0.8, 0.0, 0.0]
# (from, to, value), P0
TRANSFERS = [(g, g, 0.1) for g in range(5)] + [
    (0, 3, 0.1), (3, 0, 0.05), (1, 2, 0.1), (2, 4, 0.05), (3, 4, 0.1)]
LENGTH = 2.0
SPLIT = 0.5
SOURCES = {"ANN": [1.0, 2.0, 0.0, 0.5, 0.0], "ELE": [1.0, 0.0, 0.0, 0.0, 0.0]}

RATE_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
             "cross_species_transfer_rate"}
CSDA_KEYS = {"csda_particle_deposition_rate", "csda_particle_balance",
             "csda_energy_production_rate", "csda_energy_inflow_rate", "csda_energy_outflow_rate",
             "csda_energy_collision_loss_rate", "csda_energy_continuous_loss_rate",
             "csda_energy_cross_species_transfer_rate", "csda_energy_balance"}
ANNIHILATION_KEYS = {"annihilation_photon_rate", "csda_energy_annihilation_photon_rate"}


def write_file(suffix, write):
    """A file written by rank 0 in the working directory, shared by ranks; returns its path."""
    path = None
    if rank == 0:
        with tempfile.NamedTemporaryFile(dir=os.getcwd(), suffix=suffix, delete=False) as f:
            path = f.name
            write(f)
    return comm.bcast(path, root=0)


def remove(path):
    comm.Barrier()
    if rank == 0:
        os.remove(path)


def fixture(order):
    """17 entries per group: total in row 8, self-scatter in row 13 (index 12); index 12 + k holds
    the transfer from g - k, index 12 - k the one from g + k."""
    n = 17
    table = [0.0] * (n * 5)
    for g in range(5):
        table[n * g + 1] = 0.01
        table[n * g + 2] = 0.1
        table[n * g + 4] = STOPPING[g]
        table[n * g + 7] = SIGMA_T
    for g_from, g_to, value in TRANSFERS:
        table[n * g_to + 12 + (g_to - g_from)] = value

    def write(f):
        def record(payload):
            marker = struct.pack("<I", len(payload))
            f.write(marker + payload + marker)

        record(b"CSDA ANNIHILATION SPECIES")
        record(struct.pack("<8i", 5, 1, n, 8, 13, 1, 0, 1))
        record(struct.pack("<6d", *BOUNDS))
        record(struct.pack(f"<{n * 5}d", *table))

    path = write_file(".bxslib", write)
    xs = MultiGroupXS()
    xs.LoadFromCEPXS(path, material_id=0, csda_format=True, particle_order=order)
    remove(path)
    return xs


def absorber():
    def write(f):
        f.write(b"NUM_GROUPS 5\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n")
        for g in range(5):
            f.write(f"{g} {SIGMA_T}\n".encode())
        f.write(b"SIGMA_T_END\n")

    path = write_file(".xs", write)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    remove(path)
    return xs


def make_mesh():
    grid = OrthogonalMeshGenerator(node_sets=[[LENGTH * i / 32 for i in range(33)]]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=SPLIT, zmax=LENGTH), 1, True)
    return grid


def make_problem(xs_map, ranges, source):
    quadrature = GLProductQuadrature1DSlab(n_polar=8, scattering_order=0)
    return DiscreteOrdinatesProblem(
        mesh=make_mesh(),
        num_groups=5,
        groupsets=[{"groups_from_to": pair, "angular_quadrature": quadrature,
                    "inner_linear_method": "petsc_gmres", "l_abs_tol": 1.0e-13,
                    "l_max_its": 5000, "gmres_restart_interval": 300} for pair in ranges],
        xs_map=xs_map,
        volumetric_sources=[VolumetricSource(block_ids=[1], group_strength=source)],
        boundary_conditions=[{"name": name, "type": "reflecting"} for name in ("zmin", "zmax")],
        options={"csda_enabled": True, "verbose_inner_iterations": False,
                 "verbose_outer_iterations": False},
    )


def flux_integrals(problem, zmin, zmax):
    phi = problem.GetScalarFluxFieldFunction(only_scalar_flux=True)
    values = []
    for g in range(5):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("sum")
        ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, zmin=zmin, zmax=zmax))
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


def solve(name):
    problem = make_problem([{"block_ids": [0], "xs": absorber()},
                            {"block_ids": [1], "xs": fixture(ORDER)}],
                           [(0, 2), (3, 4)], SOURCES[name])
    solver = SteadyStateSourceSolver(problem=problem, ags_tolerance=1.0e-12,
                                     max_ags_iterations=200)
    solver.Initialize()
    solver.Execute()
    return problem, solver.ComputeBalanceTable()


def layout(species):
    return int(list(species) == ORDER and all(
        set(t) == RATE_KEYS | CSDA_KEYS | (ANNIHILATION_KEYS if s == "photon" else set())
        for s, t in species.items()))


def balance_max(table):
    rows = [table] + list(table.get("species", {}).values())
    return finite_max([abs(t[f"csda_{kind}_balance"]) for t in rows
                       for kind in ("particle", "energy")])


def hand(problem, source, annihilation):
    """Species rates from the group flux integrals of the two blocks."""
    phi1 = flux_integrals(problem, SPLIT, LENGTH)
    phi0 = flux_integrals(problem, 0.0, SPLIT)
    rates = {s: {"absorption_rate": 0.0, "production_rate": 0.0,
                 "cross_species_transfer_rate": 0.0,
                 "csda_energy_cross_species_transfer_rate": 0.0} for s in ORDER}
    same_out = [0.0] * 5
    for g_from, g_to, value in TRANSFERS:
        if SPECIES[g_from] == SPECIES[g_to]:
            same_out[g_from] += value
        else:
            t = rates[SPECIES[g_to]]
            t["cross_species_transfer_rate"] += value * phi1[g_from]
            t["csda_energy_cross_species_transfer_rate"] += CENTER[g_to] * value * phi1[g_from]
    for g in range(5):
        t = rates[SPECIES[g]]
        t["absorption_rate"] += (SIGMA_T - same_out[g]) * phi1[g] + SIGMA_T * phi0[g]
        t["production_rate"] += source[g] * (LENGTH - SPLIT)
    rates["photon"]["cross_species_transfer_rate"] += annihilation
    rates["photon"]["csda_energy_cross_species_transfer_rate"] += ANNIHILATION_CENTER * annihilation
    rates["photon"]["annihilation_photon_rate"] = annihilation
    rates["photon"]["csda_energy_annihilation_photon_rate"] = ANNIHILATION_CENTER * annihilation
    return rates


def ann_case(out):
    problem, table = solve("ANN")
    species = table.get("species", {})
    ok = layout(species)
    out.append(f"CAS_ANN_LAYOUT={ok}")
    if not ok:
        return table
    source = SOURCES["ANN"]
    fixed = sum(source) * (LENGTH - SPLIT)
    annihilation = table["production_rate"] - fixed
    out.append(f"CAS_ANN_ANNIHILATION={annihilation:.12e}")
    pair = annihilation / (2.0 * species["positron"]["csda_particle_deposition_rate"])
    out.append(f"CAS_ANN_PAIR_ERR={abs(pair - 1.0):.6e}")
    errors = []
    for s, values in hand(problem, source, annihilation).items():
        for key, value in values.items():
            errors.append(err(species[s][key], value))
    out.append(f"CAS_ANN_HAND_MAX_ERR={finite_max(errors):.6e}")
    rows = list(species.values())
    totals = [
        err(sum(t["absorption_rate"] for t in rows)
            - sum(t["cross_species_transfer_rate"] - t.get("annihilation_photon_rate", 0.0)
                  for t in rows), table["absorption_rate"]),
        err(sum(t["production_rate"] for t in rows) + annihilation, table["production_rate"]),
    ]
    out.append(f"CAS_ANN_TOTAL_MAX_ERR={finite_max(totals):.6e}")
    out.append(f"CAS_ANN_BALANCE_MAX={balance_max(table):.6e}")
    return table


def ele_case(out):
    _, table = solve("ELE")
    species = table.get("species", {})
    if list(species) != ORDER:
        out.append("CAS_ELE_HAS_KEY=0")
        return table
    out.append(f"CAS_ELE_LAYOUT={layout(species)}")
    fixed = SOURCES["ELE"][0] * (LENGTH - SPLIT)
    electron = species["electron"]
    source_errors = [err(electron["production_rate"], fixed), err(table["production_rate"], fixed)]
    out.append(f"CAS_ELE_SOURCE_ERR={finite_max(source_errors):.6e}")
    deposition = electron["csda_particle_deposition_rate"]
    out.append(f"CAS_ELE_DEPOSITION_POSITIVE={int(math.isfinite(deposition) and deposition > 0.0)}")
    positron = species["positron"]
    photon = species["photon"]
    values = [positron[key] for key in RATE_KEYS | {"csda_particle_deposition_rate"}]
    values.append(photon.get("annihilation_photon_rate", math.inf))
    out.append(f"CAS_ELE_POSITRON_MAX={finite_max([abs(v) for v in values]):.6e}")
    out.append(f"CAS_ELE_HAS_KEY={int('annihilation_photon_rate' in photon)}")
    out.append(f"CAS_ELE_BALANCE_MAX={balance_max(table):.6e}")
    return table


def ref_case(out):
    problem = None
    message = ""
    try:
        problem = make_problem([{"block_ids": [0], "xs": fixture(ORDER)},
                                {"block_ids": [1], "xs": fixture(["positron", "electron",
                                                                  "photon"])}],
                               [(0, 0), (1, 4)], [0.0] * 5)
    except Exception as error:
        message = str(error)
    if any(m != message for m in comm.allgather(message)):
        message = f"the message of rank {rank} is not that of every rank: {message}"
    out.append(f"CAS_REF_PREFIX="
               f"{int(problem is None and message.startswith('DiscreteOrdinatesProblem: '))}")
    out.append("CAS_REF_CONFLICT="
               f"{int('Materials assign conflicting particle species to group 0' in message)}")
    out.append("CAS_REF_SPLIT="
               f"{int('CSDA charged-particle group range [0, 2] is split across' in message)}")
    if rank == 0 and problem is None:
        print(f"CAS_REF_MESSAGE {message!r}")


if __name__ == "__main__":
    out = []
    tables = [("ANN", ann_case(out)), ("ELE", ele_case(out))]
    ref_case(out)
    if rank == 0:
        for name, table in tables:
            print(f"CAS_TABLE {name} {table!r}")
        for line in out:
            print(line)
