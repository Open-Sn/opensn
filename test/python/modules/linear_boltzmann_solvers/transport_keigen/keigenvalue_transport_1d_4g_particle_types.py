#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
PARTICLE_TYPES in OpenSn cross-section files: coupled neutron-photon power iteration.

A 1D slab [0, 100] cm with 100 cells has fuel in [0, 50] cm (reflecting at z = 0) and a reflector
in [50, 100] cm (vacuum at z = 100). The synthetic data have two neutron groups (0 fast,
1 thermal) and two photon groups (2, 3) fed by neutron-to-photon transfers. Every file gives
SIGMA_A and a PARTICLE_TYPES section. Three variants are solved by power iteration:
  A   the neutron groups only (groups 0-1, one groupset),
  B2  all four groups, groupsets [0, 1] and [2, 3],
  B1  all four groups, one groupset [0, 3].
The photon groups add exact zeros to the fission production, so B2 follows A's trajectory.

Checks:
  PTYPES_D1_N<N>_*: A and B2 stopped after N = 5 and N = 20 power iterations (neither
    converged): the iteration counts, the relative difference of k and the largest difference of
    a neutron flux moment over the largest neutron flux moment (zero).
  PTYPES_D2_*: converged B2 and B1 against A, |k - k_A|/k_A. B2 is checked against the sum of
    the two runs' k tolerances (2e-12); B1, whose single groupset takes other inner iterates, is
    printed only.
  PTYPES_D3_*: B2 from files with and without the PARTICLE_TYPES section: the relative difference
    of k, the largest difference of any flux moment over the largest flux moment, and the
    difference of the iteration counts (zero).
  PTYPES_DETERMINISTIC_SWEEPS: 1 when the solves use the deterministic_sweeps option, else 0.

On several ranks the default sweeps add the flux moments in message-arrival order, so two solves of
the same problem can differ in the last bits. The two-rank entry passes deterministic_sweeps=True.
"""

import math
import os
import sys

if "opensn_console" not in globals():
    from mpi4py import MPI

    size = MPI.COMM_WORLD.size
    rank = MPI.COMM_WORLD.rank

    _mpi_ops = {"sum": MPI.SUM, "max": MPI.MAX, "min": MPI.MIN}

    def MPIAllReduce(value, op="sum"):
        return MPI.COMM_WORLD.allreduce(value, op=_mpi_ops[op])

    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
    from pyopensn.logvol import RPPLogicalVolume

# Set to True on the command line (deterministic_sweeps=True) for bitwise reproducible sweeps.
DETERMINISTIC_SWEEPS = globals().get("deterministic_sweeps", False)
if not isinstance(DETERMINISTIC_SWEEPS, bool):
    raise TypeError("deterministic_sweeps must be True or False")

NEUTRON_GROUPS = 2

# Transfers (moment 0) as (from, to, value).
PHOTON_TRANSFERS = [(2, 2, 0.005), (2, 3, 0.01), (3, 3, 0.02)]
MATERIALS = {
    "fuel": {
        "sigma_t": [0.20, 0.80, 0.05, 0.10],
        "sigma_a": [0.015, 0.10, 0.035, 0.08],
        "neutron_transfers": [(0, 0, 0.17), (0, 1, 0.015), (1, 1, 0.70)],
        "photon_transfers": PHOTON_TRANSFERS
        + [(0, 2, 0.002), (0, 3, 0.006), (1, 2, 0.02), (1, 3, 0.06)],
        "fission": {"sigma_f": [0.004, 0.08, 0.0, 0.0], "nu": [2.43, 2.43, 0.0, 0.0],
                    "chi": [1.0, 0.0, 0.0, 0.0]},
    },
    "reflector": {
        "sigma_t": [0.25, 1.20, 0.05, 0.10],
        "sigma_a": [0.002, 0.02, 0.035, 0.08],
        "neutron_transfers": [(0, 0, 0.22), (0, 1, 0.028), (1, 1, 1.18)],
        "photon_transfers": PHOTON_TRANSFERS + [(1, 2, 0.004), (1, 3, 0.012)],
        "fission": None,
    },
}
SPECIES = ["neutron", "neutron", "photon", "photon"]


def section(name, values):
    return ([f"{name}_BEGIN"] + [f"{g} {v!r}" for g, v in enumerate(values)]
            + [f"{name}_END"])


def xs_text(material, num_groups, with_particle_types):
    data = MATERIALS[material]
    transfers = data["neutron_transfers"]
    if num_groups > NEUTRON_GROUPS:
        transfers = transfers + data["photon_transfers"]
    lines = [f"NUM_GROUPS {num_groups}", "NUM_MOMENTS 1"]
    if with_particle_types:
        lines += ["PARTICLE_TYPES_BEGIN"]
        lines += [f"{g} {SPECIES[g]}" for g in range(num_groups)]
        lines += ["PARTICLE_TYPES_END"]
    lines += section("SIGMA_T", data["sigma_t"][:num_groups])
    lines += section("SIGMA_A", data["sigma_a"][:num_groups])
    lines.append("TRANSFER_MOMENTS_BEGIN")
    lines += [f"M_GFROM_GTO_VAL 0 {gf} {gt} {v!r}" for gf, gt, v in transfers]
    lines.append("TRANSFER_MOMENTS_END")
    if data["fission"] is not None:
        for key, name in (("sigma_f", "SIGMA_F"), ("nu", "NU"), ("chi", "CHI")):
            lines += section(name, data["fission"][key][:num_groups])
    return "\n".join(lines) + "\n"


def load_xs(material, num_groups, with_particle_types):
    # Each rank reads its own copy of the file.
    path = f"ptypes_{material}_{num_groups}_{int(with_particle_types)}_r{rank}.xs"
    with open(path, "w") as f:
        f.write(xs_text(material, num_groups, with_particle_types))
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def solve(variant, max_iters, with_particle_types=True):
    num_groups = NEUTRON_GROUPS if variant == "A" else 4
    if variant == "A":
        groups = [(0, 1)]
    elif variant == "B2":
        groups = [(0, 1), (2, 3)]
    else:
        groups = [(0, 3)]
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
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[dict(groupset, groups_from_to=g) for g in groups],
        xs_map=[
            {"block_ids": [0], "xs": load_xs("fuel", num_groups, with_particle_types)},
            {"block_ids": [1], "xs": load_xs("reflector", num_groups, with_particle_types)},
        ],
        boundary_conditions=[{"name": "zmin", "type": "reflecting"}],
        options={
            "use_precursors": False,
            "ags_convergence_check": "l2",
            "ags_tolerance": 1.0e-12,
            "max_ags_iterations": 100,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
            "deterministic_sweeps": DETERMINISTIC_SWEEPS,
        },
    )
    solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-12, max_iters=max_iters,
                                        reset_phi0=True)
    solver.Initialize()
    solver.Execute()
    return {
        "k": solver.GetEigenvalue(),
        "its": solver.GetNumPowerIterations(),
        "converged": bool(solver.IsConverged()),
        "phi": list(problem.GetPhiNewLocal()),
        "num_groups": num_groups,
    }


def max_abs_diff(a, b):
    """Largest |a_i - b_i| on this rank; a NaN or a length mismatch gives infinity."""
    if len(a) != len(b):
        return math.inf
    diff = 0.0
    for x, y in zip(a, b):
        d = abs(x - y)
        # A NaN must fail the check, and max() would skip it.
        diff = max(diff, d) if math.isfinite(d) else math.inf
    return diff


def neutron_moments(run):
    """The neutron flux moments (one moment per node, groups fastest) of a run."""
    g_total = run["num_groups"]
    phi = run["phi"]
    if len(phi) % g_total != 0:
        return [math.nan]
    return [phi[i * g_total + g] for i in range(len(phi) // g_total)
            for g in range(NEUTRON_GROUPS)]


def rel_flux_diff(a, b):
    diff = MPIAllReduce(max_abs_diff(a, b), "max")
    scale = MPIAllReduce(max((abs(x) for x in a), default=0.0), "max")
    return diff / scale if scale > 0.0 else math.inf


if __name__ == "__main__":
    out = []

    # D1: fixed trajectory
    for n in (5, 20):
        run_a = solve("A", n)
        run_b2 = solve("B2", n)
        out.append(f"PTYPES_D1_N{n}_ITS_A={run_a['its']}")
        out.append(f"PTYPES_D1_N{n}_ITS_B2={run_b2['its']}")
        out.append(f"PTYPES_D1_N{n}_CONVERGED_ANY={int(run_a['converged'] or run_b2['converged'])}")
        out.append(f"PTYPES_D1_N{n}_K_A={run_a['k']:.17e}")
        out.append(f"PTYPES_D1_N{n}_K_REL_DIFF={abs(run_b2['k'] / run_a['k'] - 1.0):.17e}")
        phi_diff = rel_flux_diff(neutron_moments(run_a), neutron_moments(run_b2))
        out.append(f"PTYPES_D1_N{n}_PHI_N_MAX_REL_DIFF={phi_diff:.17e}")

    # D2: converged
    run_a = solve("A", 1000)
    run_b2 = solve("B2", 1000)
    run_b1 = solve("B1", 1000)
    for name, run in (("A", run_a), ("B2", run_b2), ("B1", run_b1)):
        out.append(f"PTYPES_D2_{name}_K={run['k']:.17e}")
        out.append(f"PTYPES_D2_{name}_ITS={run['its']}")
        out.append(f"PTYPES_D2_{name}_CONVERGED={int(run['converged'])}")
    out.append(f"PTYPES_D2_B2_K_REL_ERR={abs(run_b2['k'] - run_a['k']) / run_a['k']:.17e}")
    out.append(f"PTYPES_D2_B1_K_REL_ERR={abs(run_b1['k'] - run_a['k']) / run_a['k']:.17e}")

    # D3: the section is data only
    run_plain = solve("B2", 1000, with_particle_types=False)
    out.append(f"PTYPES_D3_K_REL_DIFF={abs(run_b2['k'] / run_plain['k'] - 1.0):.17e}")
    out.append(f"PTYPES_D3_PHI_MAX_REL_DIFF={rel_flux_diff(run_plain['phi'], run_b2['phi']):.17e}")
    out.append(f"PTYPES_D3_ITS_DIFF={run_b2['its'] - run_plain['its']}")
    out.append(f"PTYPES_DETERMINISTIC_SWEEPS={int(DETERMINISTIC_SWEEPS)}")

    if rank == 0:
        for line in out:
            print(line)
