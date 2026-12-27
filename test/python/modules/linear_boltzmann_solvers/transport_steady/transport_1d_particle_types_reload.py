#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
A cross section reloaded in place after a problem is initialized, and the particle species.

A problem keeps the MultiGroupXS object it was given, so a reload of that object (LoadFromOpenSn on
it) changes the problem's material in place, while the problem's species map stays as it was
resolved. A reload that changes the species is refused by the next solve, before any sweep, and by
the balance table; SetXSMap resolves the map again.

Group 0 is a neutron group (sigma_t = 1, self-scatter 0.5), group 1 a photon group (sigma_t = 0.1,
self-scatter 0.02) fed by the transfer 0 -> 1 of 0.3, with SIGMA_A (0.5, 0.08) and INV_VELOCITY
(0.25, 2). A slab [0, 10] cm of 10 cells with reflecting faces and a unit source in group 0.

Every action that a check judges is collective and is called on every rank, whatever the others
gave. Checks, 1 when they hold on every rank, where a refusal is a ValueError with the same text on
every rank. STEADY is a SteadyStateSourceSolver after its solve, TRANSIENT a
TransientSolver (theta = 1/2) after its first step; "solve" is Execute or Advance:
  PTYPES_RL_<solver>_SAME_BITWISE: a reload of the same file is accepted and the balance table is
    bitwise the table before it.
  PTYPES_RL_<solver>_TABLE_REFUSED, PTYPES_RL_<solver>_SOLVE_REFUSED: after a reload that makes
    group 1 a neutron group, one that makes group 0 a photon group, and one without species,
    ComputeBalanceTable and the solve are refused, naming the first group that changed with its old
    and new species. The flux of every rank is bitwise unchanged after the refused solve.
  PTYPES_RL_<solver>_ONE_RANK_REFUSED: the same after a reload on the last rank alone that makes its
    group 1 a neutron group; the message names that rank.
  PTYPES_RL_<solver>_RESTORED_BITWISE: after a reload of the first file the table is bitwise the
    first one, so the refused calls changed nothing.
  PTYPES_RL_<solver>_SOLVES_AGAIN: the solve is then accepted, and the residual of each species in
    its table is within 1e-9 of its scale: for the balance |production| + |inflow| + |transfer|, for
    the inventory residual of a step the largest of dt times that sum and the two inventories.
  PTYPES_RL_INITIALIZE_REFUSED: Initialize of a second solver of the steady problem is refused after
    a reload with other species.
  PTYPES_RL_START_REFUSED: the balance table of an initialized transient before its first step is
    refused too, and bitwise the first one after a reload of the first file.
  PTYPES_RL_UNTYPED: a problem built without species accepts a reload without species, with the
    table bitwise as before, and refuses its table and its solve after a reload with species.
  PTYPES_RL_SETXSMAP: after a reload to two neutron groups and SetXSMap with the same object the
    problem solves, and its table has one species, neutron, with the rates of the total.
"""

import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank
last = comm.size - 1

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver, TransientSolver

FIRST = ["neutron", "photon"]
DT = 0.5
# species after the reload: the first group that changes, its old species and its new one
CHANGES = [(["neutron", "neutron"], ["group 1", "photon", "neutron"]),
           (["photon", "photon"], ["group 0", "neutron", "photon"]),
           ([], ["group 0", "neutron"])]


def load_into(xs, species):
    """Loads the data with the given species into `xs`, in place."""
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1"]
    if species:
        lines += ["PARTICLE_TYPES_BEGIN"] + [f"{g} {s}" for g, s in enumerate(species)]
        lines += ["PARTICLE_TYPES_END"]
    if species != ["neutron", "neutron"]:
        lines += ["SIGMA_A_BEGIN", "0 0.5", "1 0.08", "SIGMA_A_END"]
    lines += ["SIGMA_T_BEGIN", "0 1.0", "1 0.1", "SIGMA_T_END",
              "INV_VELOCITY_BEGIN", "0 0.25", "1 2.0", "INV_VELOCITY_END",
              "TRANSFER_MOMENTS_BEGIN", "M_GFROM_GTO_VAL 0 0 0 0.5", "M_GFROM_GTO_VAL 0 0 1 0.3",
              "M_GFROM_GTO_VAL 0 1 1 0.02", "TRANSFER_MOMENTS_END"]
    # Each rank reads its own copy of the file.
    path = f"transport_1d_particle_types_reload_r{rank}.xs"
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def make_problem(xs, time_dependent=False):
    grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(11)]]).Execute()
    grid.SetUniformBlockID(0)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        time_dependent=time_dependent,
        groupsets=[{
            "groups_from_to": (0, 1),
            "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.0e-13,
            "l_max_its": 500,
        }],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 0.0])],
        boundary_conditions=[{"name": "zmin", "type": "reflecting"},
                             {"name": "zmax", "type": "reflecting"}],
        options={"save_angular_flux": time_dependent, "verbose_inner_iterations": False,
                 "verbose_outer_iterations": False},
    )


def refused(action, parts, when=("after the problem was initialized",)):
    """True when the action raises ValueError on every rank, with one text that contains every
    part. Collective."""
    message = None
    try:
        action()
    except ValueError as error:
        message = str(error)
    messages = comm.allgather(message)
    good = all(m is not None and m == messages[0] and all(p in m for p in [*parts, *when])
               for m in messages)
    if not good and rank == 0:
        print(f"not refused with {[*parts, *when]} on every rank: {messages}")
    return good


def flag(name, *values):
    """Prints 1 when every value is true on every rank. Collective."""
    good = comm.allreduce(all(values), op=MPI.LAND)
    if rank == 0:
        print(f"PTYPES_RL_{name}={int(good)}")


def residual_small(t):
    gain = sum(abs(t[key]) for key in (
        "production_rate", "inflow_rate", "cross_species_transfer_rate"))
    if "inventory_residual" not in t:
        return abs(t["balance"]) <= 1.0e-9 * gain
    scale = max(abs(t["initial_inventory"]), abs(t["final_inventory"]), DT * gain)
    return abs(t["inventory_residual"]) <= 1.0e-9 * scale


def reload_solver(name, xs, problem, solver, solve):
    """The checks of a solver that has solved once."""
    first = solver.ComputeBalanceTable()
    assert sorted(first["species"]) == sorted(FIRST), first
    load_into(xs, FIRST)
    flag(f"{name}_SAME_BITWISE", solver.ComputeBalanceTable() == first)

    phi = list(problem.GetPhiNewLocal())
    table_refused, solve_refused = [], []
    for species, parts in CHANGES:
        load_into(xs, species)
        table_refused.append(refused(solver.ComputeBalanceTable, parts))
        solve_refused.append(refused(solve, parts))
        solve_refused.append(list(problem.GetPhiNewLocal()) == phi)
    flag(f"{name}_TABLE_REFUSED", *table_refused)
    flag(f"{name}_SOLVE_REFUSED", *solve_refused)

    # The materials are objects of each rank, so a reload can change them on one rank only. The
    # solve compares the ranks before it compares the map with that of the problem.
    load_into(xs, FIRST if rank != last else ["neutron", "neutron"])
    parts = [f"Rank {last}: ", *CHANGES[0][1]]
    one_rank = [refused(solver.ComputeBalanceTable, parts), refused(solve, parts, when=()),
                list(problem.GetPhiNewLocal()) == phi]
    flag(f"{name}_ONE_RANK_REFUSED", *one_rank)

    load_into(xs, FIRST)
    flag(f"{name}_RESTORED_BITWISE", solver.ComputeBalanceTable() == first)
    solve()
    species = solver.ComputeBalanceTable()["species"]
    flag(f"{name}_SOLVES_AGAIN", sorted(species) == sorted(FIRST),
         *(residual_small(t) for t in species.values()))


def steady_solver(problem):
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return solver


# Steady state
xs = load_into(MultiGroupXS(), FIRST)
problem = make_problem(xs)
solver = steady_solver(problem)
reload_solver("STEADY", xs, problem, solver, solver.Execute)

load_into(xs, ["neutron", "neutron"])
flag("INITIALIZE_REFUSED",
     refused(SteadyStateSourceSolver(problem=problem).Initialize, CHANGES[0][1]))
problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": xs}])
table = steady_solver(problem).ComputeBalanceTable()
neutron = table["species"].get("neutron", {})
flag("SETXSMAP", list(table["species"]) == ["neutron"]
     and neutron["cross_species_transfer_rate"] == 0.0
     and all(abs(neutron[key] - table[key]) <= 1.0e-12 * abs(table["production_rate"])
             for key in table if key != "species"))

# Without species
plain = load_into(MultiGroupXS(), [])
solver = steady_solver(make_problem(plain))
first = solver.ComputeBalanceTable()
load_into(plain, [])
same = solver.ComputeBalanceTable() == first and "species" not in first
load_into(plain, FIRST)
parts = ["group 0", "neutron"]
flag("UNTYPED", same, refused(solver.ComputeBalanceTable, parts), refused(solver.Execute, parts))

# Transient
xs = load_into(MultiGroupXS(), FIRST)
problem = make_problem(xs, time_dependent=True)
solver = TransientSolver(problem=problem, initial_state="zero", dt=DT, theta=0.5, stop_time=5.0,
                         verbose=False)
solver.Initialize()
start = solver.ComputeBalanceTable()
load_into(xs, ["neutron", "neutron"])
start_refused = refused(solver.ComputeBalanceTable, CHANGES[0][1])
load_into(xs, FIRST)
flag("START_REFUSED", start_refused, solver.ComputeBalanceTable() == start)
solver.Advance()
reload_solver("TRANSIENT", xs, problem, solver, solver.Advance)
