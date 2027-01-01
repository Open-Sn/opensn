#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Particle species in k-eigenvalue problems: the balance tables, and labels that change no solution.

A 1D slab [0, 100] cm with 100 cells has fuel in [0, 50] cm (reflecting at z = 0) and a reflector in
[50, 100] cm (vacuum at z = 100). Two neutron groups (0, 1) feed two photon groups (2, 3).

Runs:
  PI: power iteration, groupsets (0, 1) and (2, 3), files with SIGMA_A.
  NLK: the nonlinear solver, one groupset, files without SIGMA_A, so that the absorption is
    inferred from the transfers within each species. It must be that of the other files.
  NEUTRONS: PI with the two neutron groups alone, one groupset. The photon groups add no fission
    neutrons, so k and the neutron flux must be those of PI.

The references of the tables are the run's own flux integrals over each block and group, and its
leakage by group: sigma_a Phi for the absorption, nu sigma_f Phi / k for the production of neutrons
(none of photons), the neutron-to-photon transfers for the cross-species transfer of photons
(none of neutrons), and the leakage for the outflow less the inflow (the reflecting face returns its
outflow).

Checks (per run):
  PTK_<run>_CONVERGED, PTK_<run>_SPECIES_ORDER: 1 when the solver converged, and when the table has
    the species neutron and photon in this order.
  PTK_<run>_BALANCE_MAX: the largest |balance_s| / (|production_s| + |inflow_s| + |transfer_s|).
  PTK_<run>_RATES_MAX_ERR: the largest relative error of the species' rates against the references
    (rates that must vanish: over the neutron production).
  PTK_<run>_SUM_MAX: the largest relative difference between the sums over the species and the
    table of all groups.
  PTK_LABELS_CHANGE: 0 when PI from files without the PARTICLE_TYPES section takes as many
    iterations and has the same k and flux moments, bit for bit.
  PTK_NEUTRONS_CONVERGED: 1 when NEUTRONS has converged.
  PTK_NEUTRONS_K_ERR, PTK_NEUTRONS_PHI_ERR: the relative difference of k, and the largest difference
    of a neutron flux moment over the largest one, between NEUTRONS and PI.

On several ranks the default sweeps add the flux moments in message-arrival order, so the solves use
deterministic_sweeps.
"""

import math
import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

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
# Transfers (moment 0) as (from, to, value).
PHOTON_TRANSFERS = [(2, 2, 0.005), (2, 3, 0.01), (3, 3, 0.02)]
MATERIALS = {
    "fuel": {
        "zrange": (-1.0, 50.0),
        "sigma_t": [0.20, 0.80, 0.05, 0.10],
        "sigma_a": [0.015, 0.10, 0.035, 0.08],
        "transfers": [(0, 0, 0.17), (0, 1, 0.015), (1, 1, 0.70)] + PHOTON_TRANSFERS
        + [(0, 2, 0.002), (0, 3, 0.006), (1, 2, 0.02), (1, 3, 0.06)],
        "nu_sigma_f": [2.43 * 0.004, 2.43 * 0.08, 0.0, 0.0],
        "fission": {"SIGMA_F": [0.004, 0.08, 0.0, 0.0], "NU": [2.43, 2.43, 0.0, 0.0],
                    "CHI": [1.0, 0.0, 0.0, 0.0]},
    },
    "reflector": {
        "zrange": (50.0, 101.0),
        "sigma_t": [0.25, 1.20, 0.05, 0.10],
        "sigma_a": [0.002, 0.02, 0.035, 0.08],
        "transfers": [(0, 0, 0.22), (0, 1, 0.028), (1, 1, 1.18)] + PHOTON_TRANSFERS
        + [(1, 2, 0.004), (1, 3, 0.012)],
        "nu_sigma_f": [0.0] * NUM_GROUPS,
        "fission": {},
    },
}


def load_xs(material, labeled, with_sigma_a):
    data = MATERIALS[material]
    sections = {"SIGMA_T": data["sigma_t"], **data["fission"]}
    if labeled:
        sections["PARTICLE_TYPES"] = SPECIES
    if with_sigma_a:
        sections["SIGMA_A"] = data["sigma_a"]
    lines = [f"NUM_GROUPS {NUM_GROUPS}", "NUM_MOMENTS 1"]
    for name, values in sections.items():
        lines += [f"{name}_BEGIN"] + [f"{g} {v}" for g, v in enumerate(values)] + [f"{name}_END"]
    lines.append("TRANSFER_MOMENTS_BEGIN")
    lines += [f"M_GFROM_GTO_VAL 0 {gf} {gt} {v!r}" for gf, gt, v in data["transfers"]]
    lines.append("TRANSFER_MOMENTS_END")
    # Each rank reads its own copy of the file.
    path = f"keigenvalue_transport_1d_4g_particle_types_{material}_r{rank}.xs"
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def make_problem(groups, labeled, with_sigma_a):
    num_groups = groups[-1][1] + 1
    grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(101)]]).Execute()
    grid.SetUniformBlockID(1)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=-1.0, zmax=50.0), 0, True)
    quad = GLProductQuadrature1DSlab(n_polar=16, scattering_order=0)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": g,
                "angular_quadrature": quad,
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 1000,
                "gmres_restart_interval": 30,
            }
            for g in groups
        ],
        xs_map=[{"block_ids": [block], "xs": load_xs(material, labeled, with_sigma_a)}
                for block, material in enumerate(MATERIALS)],
        boundary_conditions=[{"name": "zmin", "type": "reflecting"}],
        options={
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
            "deterministic_sweeps": True,
        },
    )


def run(name, labeled=True):
    ags = {"ags_convergence_check": "l2", "ags_tolerance": 1.0e-12, "max_ags_iterations": 100}
    if name in ("PI", "NEUTRONS"):
        problem = make_problem([(0, 1), (2, 3)] if name == "PI" else [(0, 1)], labeled, True)
        solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-12, max_iters=1000, **ags)
    else:
        problem = make_problem([(0, 3)], labeled, False)
        solver = NonLinearKEigenSolver(problem=problem, nl_abs_tol=1.0e-12, nl_rel_tol=1.0e-12,
                                       nl_max_its=100, l_abs_tol=1.0e-12, l_max_its=100, **ags)
    solver.Initialize()
    solver.Execute()
    return problem, solver


def state(problem, solver):
    return (solver.GetNumPowerIterations(), solver.GetEigenvalue(), list(problem.GetPhiNewLocal()))


def neutrons_only(problem, solver):
    """The differences of k and of the neutron flux of a PI run from NEUTRONS. Collective."""
    alone, alone_solver = run("NEUTRONS")
    k, k_alone = solver.GetEigenvalue(), alone_solver.GetEigenvalue()
    phi, ref = list(problem.GetPhiNewLocal()), list(alone.GetPhiNewLocal())
    # Both list the groups of a node together, NUM_GROUPS here and the two neutron groups there.
    neutrons = [v for i, v in enumerate(phi) if i % NUM_GROUPS < 2]
    difference = finite_max(abs(a - b) for a, b in zip(neutrons, ref))
    difference = comm.allreduce(difference if len(neutrons) == len(ref) else math.inf, op=MPI.MAX)
    scale = comm.allreduce(finite_max(abs(v) for v in ref), op=MPI.MAX)
    return [("NEUTRONS_CONVERGED", int(alone_solver.IsConverged())),
            ("NEUTRONS_K_ERR", abs(k - k_alone) / abs(k_alone)),
            ("NEUTRONS_PHI_ERR", difference / scale)]


def flux_integral(phi, zmin, zmax):
    ffi = FieldFunctionInterpolationVolume()
    ffi.SetOperationType("sum")
    ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, zmin=zmin, zmax=zmax))
    ffi.AddFieldFunction(phi)
    ffi.Execute()
    return ffi.GetValue()


def references(problem, k):
    phi = problem.GetScalarFluxFieldFunction(only_scalar_flux=True)
    ref = {s: dict.fromkeys(("absorption", "production", "transfer", "leakage"), 0.0)
           for s in ("neutron", "photon")}
    for data in MATERIALS.values():
        integrals = [flux_integral(phi[g], *data["zrange"]) for g in range(NUM_GROUPS)]
        for g, value in enumerate(integrals):
            ref[SPECIES[g]]["absorption"] += data["sigma_a"][g] * value
            ref["neutron"]["production"] += data["nu_sigma_f"][g] * value / k
        for gf, gt, value in data["transfers"]:
            if SPECIES[gf] != SPECIES[gt]:
                ref[SPECIES[gt]]["transfer"] += value * integrals[gf]
    for values in problem.ComputeLeakage(["zmin", "zmax"]).values():
        for g in range(NUM_GROUPS):
            ref[SPECIES[g]]["leakage"] += float(values[g])
    return ref


def finite_max(values):
    """The largest value; infinity when one is not finite, which max would pass over."""
    return max((v if math.isfinite(v) else math.inf for v in values), default=math.inf)


def judge(name, problem, solver, out):
    table = solver.ComputeBalanceTable()
    species = table.get("species", {})
    out.append((f"{name}_CONVERGED", int(solver.IsConverged())))
    out.append((f"{name}_SPECIES_ORDER", int(list(species) == ["neutron", "photon"])))
    ref = references(problem, solver.GetEigenvalue())
    production = ref["neutron"]["production"]
    balance, rates = [], []
    for s, t in species.items():
        # Magnitudes, so that a rate of the wrong sign cannot make the scale negative.
        balance.append(abs(t["balance"]) / sum(abs(t[key]) for key in (
            "production_rate", "inflow_rate", "cross_species_transfer_rate")))
        found = {"absorption": t["absorption_rate"], "production": t["production_rate"],
                 "transfer": t["cross_species_transfer_rate"],
                 "leakage": t["outflow_rate"] - t["inflow_rate"]}
        rates += [abs(found[key] - value) / (abs(value) or abs(production))
                  for key, value in ref[s].items()]
    sums = {key: sum(t[key] for t in species.values()) for key in next(iter(species.values()), {})}
    # The absorption of the total table leaves out the transfers between the species.
    sums["absorption_rate"] = (sums.get("absorption_rate", math.nan)
                               - sums.pop("cross_species_transfer_rate", math.nan))
    out.append((f"{name}_BALANCE_MAX", finite_max(balance)))
    out.append((f"{name}_RATES_MAX_ERR", finite_max(rates)))
    out.append((f"{name}_SUM_MAX", finite_max(
        abs(value - table[key]) / abs(production if key == "balance" else table[key])
        for key, value in sums.items())))


if __name__ == "__main__":
    out = []
    for name in ("PI", "NLK"):
        problem, solver = run(name)
        judge(name, problem, solver, out)
        if name == "PI":
            change = state(problem, solver) != state(*run(name, labeled=False))
            out.append(("LABELS_CHANGE", int(comm.allreduce(change, op=MPI.LOR))))
            out += neutrons_only(problem, solver)
    if rank == 0:
        for key, value in out:
            print(f"PTK_{key}={value:.6e}" if isinstance(value, float) else f"PTK_{key}={value}")
