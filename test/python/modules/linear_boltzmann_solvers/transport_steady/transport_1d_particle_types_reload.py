#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
A cross section reloaded in place after a problem is initialized, and the species balance tables.

The data are those of transport_1d_particle_types_balance.py (H2): group 0 a neutron group
(sigma_t = 1, self-scatter 0.5, SIGMA_A 0.5), group 1 a photon group (sigma_t = 0.1,
self-scatter 0.02, SIGMA_A 0.08), and the neutron-to-photon transfer 0 -> 1 of 0.3. A slab
[0, 10] cm with 10 cells and reflecting faces, a unit source in group 0, solved once. The problem
keeps the MultiGroupXS object it was given, so a reload of that object (LoadFromOpenSn on it)
changes the problem's material in place; the problem's species map stays as it was resolved.

Checks (each flag is 1 when the check holds):
  PTYPES_RL_SAME_BITWISE: reloading the same file keeps the species, and the balance table (total
    and species entries) is bitwise the table before the reload.
  PTYPES_RL_GROUP1_REFUSED: a reload that makes group 1 a neutron group (group 0 unchanged) is
    refused by ComputeBalanceTable with ValueError naming group 1 and its old and new species.
  PTYPES_RL_GROUP0_REFUSED: the same for a reload that makes group 0 a photon group.
  PTYPES_RL_UNTYPED_REFUSED: a reload without species is refused, naming group 0.
  PTYPES_RL_RESTORED_BITWISE: reloading the first file again is accepted, and the table is bitwise
    the first table.
  PTYPES_RL_TYPED_ON_UNTYPED_REFUSED: a problem built with the data without species refuses its
    table after a reload with species, naming group 0 and neutron.
  PTYPES_RL_UNTYPED_SAME_BITWISE: the same problem accepts a reload without species, with the
    table bitwise as before and no species tables.
  PTYPES_RL_SETXSMAP_SPECIES: after the reload to two neutron groups and SetXSMap with the same
    object, the problem takes the new species: the table has exactly one species table, neutron,
    whose rates are the total's (relative difference at most 1e-12).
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
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver

RATE_KEYS = ("absorption_rate", "production_rate", "inflow_rate", "outflow_rate", "balance")


def xs_text(species):
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1"]
    if species:
        lines += ["PARTICLE_TYPES_BEGIN"] + [f"{g} {s}" for g, s in enumerate(species)]
        lines += ["PARTICLE_TYPES_END"]
    lines += ["SIGMA_T_BEGIN", "0 1.0", "1 0.1", "SIGMA_T_END",
              "SIGMA_A_BEGIN", "0 0.5", "1 0.08", "SIGMA_A_END",
              "TRANSFER_MOMENTS_BEGIN",
              "M_GFROM_GTO_VAL 0 0 0 0.5",
              "M_GFROM_GTO_VAL 0 0 1 0.3",
              "M_GFROM_GTO_VAL 0 1 1 0.02",
              "TRANSFER_MOMENTS_END"]
    return "\n".join(lines) + "\n"


def load_into(xs, species):
    """Loads the H2 data with the given species into `xs` (in place). Each rank reads its own
    file."""
    path = f"transport_1d_particle_types_reload_r{rank}.xs"
    with open(path, "w") as f:
        f.write(xs_text(species))
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def solved_problem(xs):
    grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(11)]]).Execute()
    grid.SetUniformBlockID(0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[{
            "groups_from_to": (0, 1),
            "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.0e-12,
            "l_max_its": 500,
        }],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 0.0])],
        boundary_conditions=[{"name": "zmin", "type": "reflecting"},
                             {"name": "zmax", "type": "reflecting"}],
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return problem, solver


def refusal(solver, parts):
    """1 when ComputeBalanceTable raises ValueError whose message contains every part."""
    try:
        solver.ComputeBalanceTable()
    except ValueError as error:
        missing = [p for p in parts if p not in str(error)]
        if missing and rank == 0:
            print(f"message lacks {missing}: {error}")
        return int(not missing)
    return 0


def flag(name, value):
    if rank == 0:
        print(f"PTYPES_RL_{name}={int(bool(value))}")


xs = load_into(MultiGroupXS(), ["neutron", "photon"])
problem, solver = solved_problem(xs)
first = solver.ComputeBalanceTable()
assert sorted(first["species"]) == ["neutron", "photon"], first

load_into(xs, ["neutron", "photon"])
flag("SAME_BITWISE", solver.ComputeBalanceTable() == first)

load_into(xs, ["neutron", "neutron"])
flag("GROUP1_REFUSED", refusal(solver, ["group 1", "photon", "neutron"]))
load_into(xs, ["photon", "photon"])
flag("GROUP0_REFUSED", refusal(solver, ["group 0", "neutron", "photon"]))
load_into(xs, [])
flag("UNTYPED_REFUSED", refusal(solver, ["group 0", "neutron"]))

load_into(xs, ["neutron", "photon"])
flag("RESTORED_BITWISE", solver.ComputeBalanceTable() == first)

plain = load_into(MultiGroupXS(), [])
_, plain_solver = solved_problem(plain)
plain_first = plain_solver.ComputeBalanceTable()
load_into(plain, ["neutron", "photon"])
flag("TYPED_ON_UNTYPED_REFUSED", refusal(plain_solver, ["group 0", "neutron"]))
load_into(plain, [])
plain_again = plain_solver.ComputeBalanceTable()
flag("UNTYPED_SAME_BITWISE", plain_again == plain_first and not plain_again.get("species"))

load_into(xs, ["neutron", "neutron"])
problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": xs}])
table = solver.ComputeBalanceTable()
species = table.get("species", {})
ok = sorted(species) == ["neutron"]
if ok:
    for key in RATE_KEYS:
        total = table[key]
        value = species["neutron"][key]
        scale = max(abs(total), abs(value))
        ok = ok and (abs(value - total) <= 1.0e-12 * scale if scale > 0.0 else value == total)
    ok = ok and species["neutron"]["cross_species_transfer_rate"] == 0.0
    ok = ok and all(math.isfinite(species["neutron"][k]) for k in RATE_KEYS)
if not ok and rank == 0:
    print(f"table after SetXSMap: {table}")
flag("SETXSMAP_SPECIES", ok)
