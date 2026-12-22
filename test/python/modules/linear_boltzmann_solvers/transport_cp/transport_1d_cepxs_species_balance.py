#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Balance tables per particle species of coupled CEPXS problems.

W: the tungsten library of transport_1d_cepxs_iv1a (50 electron, 30 photon and 50 positron
groups, P15, full coupling) loaded with particle_order ["electron", "photon", "positron"], on a
1 cm slab with 50 cells, a normally incident unit-current beam in group 0 on zmin and vacuum on
zmax. Cu: the standard (not CSDA) form of the copper library of transport_1d_cepxs_ii3d (40
electron and 40 photon groups, P15) loaded with particle_order ["electron", "photon"], on its
0.07 cm slab with 50 cells and the same beam. CU_CSDA: the CSDA form of that library, labeled the
same way, with csda_enabled, whose total absorption must still be net of the transfers between
species for its CSDA particle balance to vanish.

The inner solves use l_abs_tol = 1e-13 (the regression of iv1a uses 1e-8, enough for its photon
leakage but not for a balance). The argument library ("W", "CU" or "CU_CSDA") selects one
library; without it all run. Each run without CSDA is judged first by its total table: the total
balance must vanish relative to production + inflow, else the solve is not converged enough for
the species tables to mean anything. The library's transfers between species include negative
entries (positron-to-photon entries of 26 positron groups of W), so the transfer rates are judged
in absolute value.

Checks (per library):
  CSB_<lib>_TOTAL_BALANCE_REL: |balance| / (production + inflow) of the total table.
  CSB_<lib>_CLOSURE_MAX: the largest |balance_s| / (production_s + inflow_s + |transfer_s|) over
    the species.
  CSB_<lib>_IDENTITY_MAX: the identities between species and total tables: the sums of the
    species' production, inflow and outflow against the totals, their absorption less their
    transfers against the total absorption (relative), and the sum of the species' balances
    against the total balance over (production + inflow).
  CSB_<lib>_SPECIES_ORDER: 1 when species is keyed in the group order (electron, photon[,
    positron]) with the per-species keys only.
  CSB_<lib>_<species>_TRANSFER: each species' cross-species transfer rate, reported.
  CSB_<lib>_INFLOW: the total inflow (unit beam current).
  CSB_CU_CSDA_PARTICLE_BALANCE: |csda_particle_balance| of the CSDA run.
"""

import math
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.math import AngularFluxFunction
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
    from pyopensn.xs import MultiGroupXS

SPECIES_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
                "cross_species_transfer_rate", "balance"}
L_ABS_TOL = globals().get("l_abs_tol", 1.0e-13)

LIBRARIES = {
    "W": ("W_50ge_30gp_50gpos_p15_CEPXS_standard.bxslib", ["electron", "photon", "positron"],
          1.0, 130, False),
    "CU": ("Cu_40ge_40gp_p15_CEPXS_standard.bxslib", ["electron", "photon"], 0.07, 80, False),
    "CU_CSDA": ("Cu_40ge_40gp_p15_CEPXS_CSDA.bxslib", ["electron", "photon"], 0.07, 80, True),
}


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


def run(name):
    filename, order, thickness, num_groups, csda = LIBRARIES[name]
    num_cells = 50
    nodes = [i * thickness / num_cells for i in range(num_cells + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.LoadFromCEPXS(
        os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../assets/xs", filename)),
        material_id=0,
        csda_format=csda,
        particle_order=order,
    )
    if xs.num_groups != num_groups:
        raise RuntimeError(f"Expected {num_groups} groups, found {xs.num_groups}")

    quadrature = GLProductQuadrature1DSlab(n_polar=16, scattering_order=xs.scattering_order)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=xs.num_groups,
        groupsets=[
            {
                "groups_from_to": (0, xs.num_groups - 1),
                "angular_quadrature": quadrature,
                "angle_aggregation_type": "single",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": L_ABS_TOL,
                "l_max_its": 5000,
                "gmres_restart_interval": 300,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "zmin", "type": "arbitrary", "function": make_normal_beam(quadrature)},
            {"name": "zmax", "type": "vacuum"},
        ],
        options={
            "csda_enabled": csda,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return order, solver.ComputeBalanceTable()


def finite_max(values):
    return max(v if math.isfinite(v) else math.inf for v in values)


def err(value, ref):
    d = abs(value - ref) / abs(ref) if ref != 0.0 else abs(value)
    return d if math.isfinite(d) else math.inf


if __name__ == "__main__":
    out = []
    tables = {}
    selected = globals().get("library")
    if selected is not None and selected not in LIBRARIES:
        raise ValueError(f"library must be one of {sorted(LIBRARIES)}")
    for name in [selected] if selected is not None else LIBRARIES:
        order, table = run(name)
        tables[name] = table
        if LIBRARIES[name][4]:
            out.append(f"CSB_{name}_PARTICLE_BALANCE={abs(table['csda_particle_balance']):.6e}")
            out.append(f"CSB_{name}_INFLOW={table['inflow_rate']:.12e}")
            continue
        species = table.get("species", {})
        layout = list(species) == order and all(set(t) == SPECIES_KEYS for t in species.values())
        gain = table["production_rate"] + table["inflow_rate"]
        out.append(f"CSB_{name}_TOTAL_BALANCE_REL={abs(table['balance']) / gain:.6e}")
        out.append(f"CSB_{name}_SPECIES_ORDER={int(layout)}")
        out.append(f"CSB_{name}_INFLOW={table['inflow_rate']:.12e}")
        if not layout:
            continue
        rows = list(species.values())
        closure = finite_max([
            abs(t["balance"])
            / (t["production_rate"] + t["inflow_rate"] + abs(t["cross_species_transfer_rate"]))
            for t in rows])
        identity = finite_max([
            err(sum(t["production_rate"] for t in rows), table["production_rate"]),
            err(sum(t["inflow_rate"] for t in rows), table["inflow_rate"]),
            err(sum(t["outflow_rate"] for t in rows), table["outflow_rate"]),
            err(sum(t["absorption_rate"] for t in rows)
                - sum(t["cross_species_transfer_rate"] for t in rows), table["absorption_rate"]),
            abs(sum(t["balance"] for t in rows) - table["balance"]) / gain,
        ])
        out.append(f"CSB_{name}_CLOSURE_MAX={closure:.6e}")
        out.append(f"CSB_{name}_IDENTITY_MAX={identity:.6e}")
        for species_name, t in species.items():
            out.append(f"CSB_{name}_{species_name.upper()}_TRANSFER="
                       f"{t['cross_species_transfer_rate']:.12e}")

    if rank == 0:
        for name, table in tables.items():
            print(f"CSB_TABLE {name} {table!r}")
        for line in out:
            print(line)
