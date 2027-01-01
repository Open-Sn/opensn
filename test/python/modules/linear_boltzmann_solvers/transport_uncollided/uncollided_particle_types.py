#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Uncollided source and outflow per particle species: the script writes the uncollided flux files of
the cases below, solves the collided problems that read them, and checks their balance tables.

Data H2: group 0 a neutron group (sigma_t = 1, self-scatter 0.5), group 1 a photon group
(sigma_t = 0.1, self-scatter 0.02), fed by the neutron-to-photon transfer 0 -> 1 of 0.3, declared
in PARTICLE_TYPES; the absorption (0.5, 0.08) is left to the same-species inference. Mesh: the box
[-1, 1] x [-1, 1] x [0, 2] cm of 8 x 8 x 8 cells, vacuum boundaries unless named.

Each case has an uncollided flux file with the H2 data and, for each group with a source, a
one-group file with that group's total cross section and strengths. Uncollided groups do not couple,
so the outflow of a one-group file is the outflow of its group in the two-group file. Cases (point
sources as (location, strengths (neutron, photon)); near-source region a box of half width 0.15
around each source unless named):
  FB  forward, A (1, 0.35) and B (0.5, 0.75).
  FS  forward, T (1, 0.35) on the top face z = 2 with exact near-source leakage, the
      near-source region the top layer from T to the face x = 1, so the near-source leakage
      through that face and the half of the strength that leaves directly are part of the
      outflow.
  FR  forward, A (1, 0.35) and C (0.5, 0.75), xmin reflecting. The outflow includes the projected
      reflected image of A. The image of each group is projected with that group's cross section, so
      the one-group files also check that the image's outflow is booked to its own group. C lies on
      the reflecting face and emits half of its strength into the domain.
  AB  adjoint, A (0.4, 1).
  AN  adjoint, A (1, 0). No adjoint source reaches the photons, so every rate of theirs is 0.
A = (0.11, -0.23, 1.07), B = (-0.322228, 0.183878, 0.87), T = (0.11, -0.23, 2),
C = (-1, 0.183878, 0.87).

Files of sources that are not ray traced through every cell are written on one rank, so the script
runs on one rank. The H2 problem of every case is solved with its file. Checks, over the cases:
  UPT_SPECIES_LAYOUT: 1 when every table has the species (neutron, photon) in that order, each
    with exactly the keys absorption_rate, production_rate, inflow_rate, outflow_rate,
    uncollided_outflow_rate, cross_species_transfer_rate, balance, and the total keeps its keys.
  UPT_PRODUCTION_MAX_ERR: the largest relative error of a species' production against the sum of the
    strengths of its group over the point sources, half of that of C: without volumetric sources the
    production is the uncollided source alone (absolute error where the strengths are zero, here
    and below).
  UPT_UNCOLLIDED_OUTFLOW_MAX_ERR: the largest relative error of a species' uncollided_outflow_rate
    against the outflow in the one-group file of its group.
  UPT_NET_OUTFLOW_MAX_ERR: the largest relative error of outflow_s - inflow_s against the net
    collided leakage of the species' groups (ComputeLeakage over every boundary) plus its
    uncollided_outflow_rate.
  UPT_INTEGRAL_MAX_ERR: the largest relative error of a species' absorption against
    sigma_a,g Phi_g and of the receiving species' transfer against 0.3 Phi of the sending group
    (field-function integrals of the total flux); |transfer| of the other species.
  UPT_ZERO_SPECIES_MAX_ABS: the largest |rate| of the photons of AN.
  UPT_BALANCE_MAX: the largest |balance_s| / (|production_s| + |inflow_s| + |transfer_s|) over the
    species of FB, FS, AB, and AN, at most 2e-14. The bound of 1e-10 is fixed: it
    does not depend on the balance of the total table, which holds the same uncollided rates and
    would share an error in them.
  UPT_BALANCE_REFLECTING: the same for FR, 1.2e-3 with a bound of 2e-3. This is the projection
    error on this mesh of the reflected image, whose flux is not corrected for conservation.
    The one-group file has the same defect, to rounding, but also any error of the outflow,
    so it is no reference for this check.
  UPT_IDENTITY_MAX: the largest error of the identities between species and total tables: the
    sums of the species' production, inflow, outflow and uncollided outflow against the totals
    and the species' absorption less their transfers against the total absorption (relative),
    and the sum of the balances against the total balance over (production + inflow).
FB logs its tables (compute_balance=True); the log checks read the "of which uncollided" lines
of the species blocks. The exact escape rates of the box, 0.467539 and 0.977356, differ from the
values there by 1.4% and 0.07%, the discretization error.
"""

import math
import os
import sys

import h5py

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (
    DiscreteOrdinatesProblem,
    SteadyStateSourceSolver,
    UncollidedProblem,
    UncollidedSolver,
)
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS


SIGMA_T = (1.0, 0.1)
SIGMA_A = (0.5, 0.08)
TRANSFER = 0.3
H2_TEXT = """NUM_GROUPS 2
NUM_MOMENTS 1
PARTICLE_TYPES_BEGIN
0 neutron
1 photon
PARTICLE_TYPES_END
SIGMA_T_BEGIN
0 1.0
1 0.1
SIGMA_T_END
TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 0.5
M_GFROM_GTO_VAL 0 0 1 0.3
M_GFROM_GTO_VAL 0 1 1 0.02
TRANSFER_MOMENTS_END
"""

A = (0.11, -0.23, 1.07)
B = (-0.322228, 0.183878, 0.87)
T = (0.11, -0.23, 2.0)
C = (-1.0, 0.183878, 0.87)
CELLS = 8

# name: (adjoint, point sources, source on the boundary, reflecting)
CASES = {
    "FB": (False, [(A, (1.0, 0.35)), (B, (0.5, 0.75))], False, False),
    "FS": (False, [(T, (1.0, 0.35))], True, False),
    "FR": (False, [(A, (1.0, 0.35)), (C, (0.5, 0.75))], False, True),
    "AB": (True, [(A, (0.4, 1.0))], False, False),
    "AN": (True, [(A, (1.0, 0.0))], False, False),
}

SPECIES = ["neutron", "photon"]
SPECIES_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
                "uncollided_outflow_rate", "cross_species_transfer_rate", "balance"}
TOTAL_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
              "uncollided_outflow_rate", "balance", "species"}
REFLECTING = [{"name": "xmin", "type": "reflecting"}]


def file_name(case, group=None):
    suffix = "" if group is None else f"_g{group}"
    return f"uncollided_particle_types_{case}{suffix}.h5"


_GRID = []


def mesh():
    """The mesh, built once and shared by every problem of the run."""
    if not _GRID:
        nodes = [2.0 * i / CELLS for i in range(CELLS + 1)]
        faces = [x - 1.0 for x in nodes]
        grid = OrthogonalMeshGenerator(node_sets=[faces, faces, nodes]).Execute()
        grid.SetUniformBlockID(0)
        grid.SetOrthogonalBoundaries()
        _GRID.append(grid)
    return _GRID[0]


def h2_xs():
    path = "uncollided_particle_types_h2.xs"
    with open(path, "w") as f:
        f.write(H2_TEXT)
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def one_group_xs(group):
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=SIGMA_T[group], c=0.0)
    return xs


def near_region(location, boundary):
    """A box of half width 0.15 around the source. For the source on the top face, the top layer
    from the source to the face x = 1, so that near-source cells have outgoing faces on the
    boundary (the faces in the plane of the source carry no current)."""
    if boundary:
        return RPPLogicalVolume(xmin=location[0] - 0.15, xmax=1.01,
                                ymin=location[1] - 0.3, ymax=location[1] + 0.3,
                                zmin=2.0 - 2.0 / CELLS - 0.01, zmax=2.01)
    return RPPLogicalVolume(
        xmin=location[0] - 0.15, xmax=location[0] + 0.15,
        ymin=location[1] - 0.15, ymax=location[1] + 0.15,
        zmin=location[2] - 0.15, zmax=location[2] + 0.15,
    )


def generate(case, group=None):
    """Writes the uncollided flux file of a case, two-group or of one group."""
    adjoint, sources, boundary, reflecting = CASES[case]
    if group is None:
        xs, num_groups, strengths = h2_xs(), 2, [s for _, s in sources]
    else:
        xs, num_groups, strengths = one_group_xs(group), 1, [[s[group]] for _, s in sources]
    name = file_name(case, group)
    if os.path.exists(name):
        os.remove(name)
    params = {
        "mesh": mesh(),
        "num_groups": num_groups,
        "groupsets": [{"groups_from_to": [0, num_groups - 1]}],
        "xs_map": [{"block_ids": [0], "xs": xs}],
        "point_sources": [PointSource(location=list(loc), strength=list(s))
                          for (loc, _), s in zip(sources, strengths)],
        "near_source": [near_region(loc, boundary) for loc, _ in sources],
        "scattering_order": 0,
        "options": {"adjoint": adjoint},
    }
    if boundary:
        params["exact_near_source_leakage"] = True
    if reflecting:
        params["boundary_conditions"] = REFLECTING
    solver = UncollidedSolver(problem=UncollidedProblem(**params), file_name=name)
    solver.Initialize()
    solver.Execute()


def has_source(case, group):
    return any(s[group] != 0.0 for _, s in CASES[case][1])


def outflow_reference(case, group):
    """The outflow in the one-group file of a group, 0 without a source."""
    if not has_source(case, group):
        return 0.0
    with h5py.File(file_name(case, group), "r") as f:
        return float(f.attrs["out-flow"])


def collided(case, log_balance=False):
    """Solves the problem of a file and returns the balance table with the problem."""
    adjoint, _, _, reflecting = CASES[case]
    params = {
        "mesh": mesh(),
        "num_groups": 2,
        "groupsets": [
            {
                "groups_from_to": [0, 1],
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=4, n_azimuthal=12, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 300,
            }
        ],
        "xs_map": [{"block_ids": [0], "xs": h2_xs()}],
        "uncollided_flux": file_name(case),
        "options": {
            "adjoint": adjoint,
            "save_angular_flux": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    }
    if reflecting:
        params["boundary_conditions"] = REFLECTING
    problem = DiscreteOrdinatesProblem(**params)
    solver = SteadyStateSourceSolver(problem=problem, compute_balance=log_balance)
    solver.Initialize()
    solver.Execute()
    return solver.ComputeBalanceTable(), problem


def flux_integrals(problem):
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


def net_leakage(problem):
    leakage = problem.ComputeLeakage([])
    return [float(sum(values[g] for values in leakage.values())) for g in range(2)]


def err(value, ref):
    """Relative error where ref is nonzero, absolute error where it is zero; NaN gives inf."""
    d = abs(value - ref) / abs(ref) if ref != 0.0 else abs(value)
    return d if math.isfinite(d) else math.inf


def worst(values):
    return max(v if math.isfinite(v) else math.inf for v in values)


def layout(table):
    species = table.get("species")
    if set(table) != TOTAL_KEYS or not isinstance(species, dict) or list(species) != SPECIES:
        return False
    return all(set(t) == SPECIES_KEYS for t in species.values())


def gain_of(row):
    """The scale of a balance, or 1 if every rate is zero. Magnitudes, so that a rate of the wrong
    sign cannot make it negative."""
    return sum(abs(row.get(key, 0.0)) for key in (
        "production_rate", "inflow_rate", "cross_species_transfer_rate")) or 1.0


def check(case, table, problem):
    """The errors of a case, by check name."""
    adjoint, sources, _, reflecting = CASES[case]
    rows = [table["species"][name] for name in SPECIES]
    strengths = [math.fsum((0.5 if location is C else 1.0) * s[g] for location, s in sources)
                 for g in range(2)]
    phi = flux_integrals(problem)
    leak = net_leakage(problem)
    receiving, sending = (0, 1) if adjoint else (1, 0)
    balance = worst(abs(t["balance"]) / gain_of(t) for t in rows)
    zero = [abs(v) for g, t in enumerate(rows) if not has_source(case, g) for v in t.values()]
    sums = [err(sum(t[key] for t in rows), table[key])
            for key in ("production_rate", "inflow_rate", "outflow_rate",
                        "uncollided_outflow_rate")]
    return {
        **({"ZERO_SPECIES_MAX_ABS": worst(zero)} if zero else {}),
        "PRODUCTION_MAX_ERR": worst(err(t["production_rate"], strengths[g])
                                    for g, t in enumerate(rows)),
        "UNCOLLIDED_OUTFLOW_MAX_ERR": worst(
            err(t["uncollided_outflow_rate"], outflow_reference(case, g))
            for g, t in enumerate(rows)),
        "NET_OUTFLOW_MAX_ERR": worst(
            err(t["outflow_rate"] - t["inflow_rate"], leak[g] + t["uncollided_outflow_rate"])
            for g, t in enumerate(rows)),
        "INTEGRAL_MAX_ERR": worst(
            [err(t["absorption_rate"], SIGMA_A[g] * phi[g]) for g, t in enumerate(rows)]
            + [err(rows[receiving]["cross_species_transfer_rate"], TRANSFER * phi[sending]),
               abs(rows[sending]["cross_species_transfer_rate"])]),
        "IDENTITY_MAX": worst(sums + [
            err(sum(t["absorption_rate"] for t in rows)
                - sum(t["cross_species_transfer_rate"] for t in rows), table["absorption_rate"]),
            abs(sum(t["balance"] for t in rows) - table["balance"]) / gain_of(table),
        ]),
        "BALANCE_REFLECTING" if reflecting else "BALANCE_MAX": balance,
    }


if __name__ == "__main__":
    errors = {}
    layout_ok = True
    for case in CASES:
        for group in (None, 0, 1):
            if group is None or has_source(case, group):
                generate(case, group)
        table, problem = collided(case, log_balance=(case == "FB"))
        layout_ok = layout_ok and layout(table)
        result = check(case, table, problem)
        print(f"UPT_TABLE {case} {table!r}")
        print(f"UPT_CASE {case} " + " ".join(f"{k}={v:.6e}" for k, v in result.items()))
        for key, value in result.items():
            errors.setdefault(key, []).append(value)

    print(f"UPT_SPECIES_LAYOUT={int(layout_ok)}")
    for key, values in errors.items():
        print(f"UPT_{key}={worst(values):.6e}")
    sys.stdout.flush()
