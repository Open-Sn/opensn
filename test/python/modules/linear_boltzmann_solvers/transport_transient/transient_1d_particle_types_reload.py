#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
A cross section reloaded in place after a problem is initialized, and the timestep tables.

The data are H2 of transient_1d_particle_types_balance.py (a neutron group and a photon group fed
by the transfer 0 -> 1 of 0.3, with INV_VELOCITY (0.25, 2.0)) on the same slab with reflecting
faces, a unit source in group 0 switched on at t = 0, and theta = 1/2. The problem keeps the
MultiGroupXS object it was given, so a reload of that object (LoadFromOpenSn on it) changes the
problem's material in place; the problem's species map stays as it was resolved.

Checks (each flag is 1 when the check holds):
  PTYPES_TRL_STEP0_REFUSED: before the first step, a reload that makes group 1 a neutron group is
    refused by the transient solver's ComputeBalanceTable with ValueError naming group 1 and its
    old and new species.
  PTYPES_TRL_STEP0_RESTORED_BITWISE: reloading the first file again gives bitwise the table of the
    first file before the step.
  PTYPES_TRL_SAME_BITWISE: after one step, reloading the same file gives bitwise the step's table.
  PTYPES_TRL_GROUP1_REFUSED: after the step, the reload that makes group 1 a neutron group is
    refused as before the step.
  PTYPES_TRL_GROUP0_REFUSED: the same for a reload that makes group 0 a photon group.
  PTYPES_TRL_RESTORED_BITWISE: reloading the first file again gives bitwise the step's table, so the
    refused calls left the problem's state (flux, time, step, theta) as it was.
  PTYPES_TRL_ADVANCE_AFTER_RESTORE: a second step then gives a table whose species residuals are
    within 1e-9 of the species' scales (as in transient_1d_particle_types_balance.py).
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
    from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver

DT = 0.5


def xs_text(species):
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1"]
    lines += ["PARTICLE_TYPES_BEGIN"] + [f"{g} {s}" for g, s in enumerate(species)]
    lines += ["PARTICLE_TYPES_END"]
    lines += ["SIGMA_T_BEGIN", "0 1.0", "1 0.1", "SIGMA_T_END",
              "SIGMA_A_BEGIN", "0 0.5", "1 0.08", "SIGMA_A_END",
              "INV_VELOCITY_BEGIN", "0 0.25", "1 2.0", "INV_VELOCITY_END",
              "TRANSFER_MOMENTS_BEGIN",
              "M_GFROM_GTO_VAL 0 0 0 0.5",
              "M_GFROM_GTO_VAL 0 0 1 0.3",
              "M_GFROM_GTO_VAL 0 1 1 0.02",
              "TRANSFER_MOMENTS_END"]
    return "\n".join(lines) + "\n"


def load_into(xs, species):
    """Loads the H2 data with the given species into `xs` (in place). Each rank reads its own
    file."""
    path = f"transient_1d_particle_types_reload_r{rank}.xs"
    with open(path, "w") as f:
        f.write(xs_text(species))
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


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
        print(f"PTYPES_TRL_{name}={int(bool(value))}")


def residual_max(table):
    values = []
    for t in table.get("species", {}).values():
        gain = t["production_rate"] + t["inflow_rate"] + abs(t["cross_species_transfer_rate"])
        scale = max(abs(t["initial_inventory"]), abs(t["final_inventory"]), DT * gain)
        values.append(abs(t["inventory_residual"]) / scale)
    # max() skips a NaN after the first value, so a value that is not finite is caught here.
    if len(values) != 2 or not all(math.isfinite(v) for v in values):
        return math.inf
    return max(values)


xs = load_into(MultiGroupXS(), ["neutron", "photon"])
grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(11)]]).Execute()
grid.SetUniformBlockID(0)
problem = DiscreteOrdinatesProblem(
    mesh=grid,
    num_groups=2,
    time_dependent=True,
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
    options={"save_angular_flux": True, "verbose_inner_iterations": False,
             "verbose_outer_iterations": False},
)
solver = TransientSolver(problem=problem, initial_state="zero", dt=DT, theta=0.5,
                         stop_time=10.0 * DT, verbose=False)
solver.Initialize()

before = solver.ComputeBalanceTable()
load_into(xs, ["neutron", "neutron"])
flag("STEP0_REFUSED", refusal(solver, ["group 1", "photon", "neutron"]))
load_into(xs, ["neutron", "photon"])
flag("STEP0_RESTORED_BITWISE", solver.ComputeBalanceTable() == before)

solver.Advance()
step = solver.ComputeBalanceTable()
assert sorted(step["species"]) == ["neutron", "photon"], step
load_into(xs, ["neutron", "photon"])
flag("SAME_BITWISE", solver.ComputeBalanceTable() == step)

load_into(xs, ["neutron", "neutron"])
flag("GROUP1_REFUSED", refusal(solver, ["group 1", "photon", "neutron"]))
load_into(xs, ["photon", "photon"])
flag("GROUP0_REFUSED", refusal(solver, ["group 0", "neutron", "photon"]))

load_into(xs, ["neutron", "photon"])
flag("RESTORED_BITWISE", solver.ComputeBalanceTable() == step)

solver.Advance()
second = solver.ComputeBalanceTable()
worst = residual_max(second)
if rank == 0:
    print(f"second step species residual max {worst:.3e}")
flag("ADVANCE_AFTER_RESTORE", worst <= 1.0e-9)
