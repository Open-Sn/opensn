#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""CSDA restrictions that must hold after construction as well as during it.

Checks that a CSDA problem rejects an uncollided flux file, time-dependent mode, a 1D
spherical mesh, and two-grid DSA at construction, accepts within-group DSA, rejects a
later switch to adjoint or time-dependent mode, is rejected by the k-eigenvalue solvers,
and rejects replacement cross sections whose charged-particle block would be split
across groupsets or whose group count does not match the problem. An electron block
directly above a positron block is rejected because the two would form one slowing-down
range. Supplied material energy structures must agree, and at least one is required. All
rejections must be ValueErrors. Each rejected call must leave the problem unchanged, so
the original problem must still solve to a converged particle and energy balance
afterward.
"""

import os
import struct
import tempfile

from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab, GLProductQuadrature1DSpherical
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (
    DiscreteOrdinatesCurvilinearProblem,
    DiscreteOrdinatesProblem,
    NonLinearKEigenSolver,
    PowerIterationKEigenSolver,
    SteadyStateSourceSolver,
)
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD


def make_xs(stopping, bounds=None, particle_order=None):
    """Write a CEPXS CSDA fixture with len(stopping) groups, shared by ranks."""
    num_groups = len(stopping)
    path = None
    if comm.rank == 0:
        with tempfile.NamedTemporaryFile(dir=os.getcwd(), suffix=".bxslib", delete=False) as f:
            path = f.name

            def record(payload):
                marker = struct.pack("<I", len(payload))
                f.write(marker + payload + marker)

            table = [0.0] * (11 * num_groups)
            for g in range(num_groups):
                table[11 * g + 1] = [0.05, 0.03, 0.01, 0.005, 0.0025][g]
                table[11 * g + 2] = [0.5, 0.35, 0.2, 0.1, 0.05][g]
                table[11 * g + 4] = stopping[g]
                table[11 * g + 7] = [1.0, 1.2, 1.5, 1.8, 2.0][g]
            if bounds is None:
                bounds = [float(num_groups - i) for i in range(num_groups + 1)]
            record(b"CSDA VALIDATION REGRESSION")
            record(struct.pack("<8i", num_groups, 1, 11, 8, 9, 1, 0, 1))
            record(struct.pack(f"<{num_groups + 1}d", *bounds))
            record(struct.pack(f"<{11 * num_groups}d", *table))
    path = comm.bcast(path, root=0)
    xs = MultiGroupXS()
    try:
        xs.LoadFromCEPXS(
            path,
            material_id=0,
            csda_format=True,
            particle_order=[] if particle_order is None else particle_order,
        )
    finally:
        comm.Barrier()
        if comm.rank == 0:
            os.remove(path)
    return xs


def expect_rejected(action, message, label):
    """Require a ValueError, as documented, whose text contains message."""
    try:
        action()
    except ValueError as err:
        assert message in str(err), (label, str(err))
        return
    raise AssertionError(f"{label}: expected ValueError containing '{message}'")


grid = OrthogonalMeshGenerator(node_sets=[[i / 8 for i in range(9)]]).Execute()
grid.SetUniformBlockID(0)

# Group 0 is a photon block. Groups 1 and 2 form an explicitly identified
# electron block, and both sit in the second groupset.
split_safe_xs = make_xs(
    [0.0, 0.3, 0.2], bounds=[3.0, 1.0, 2.0, 1.0],
    particle_order=["photon", "electron"])
# Groups 0-2 are all charged, so this block would span both groupsets.
split_xs = make_xs([0.4, 0.3, 0.2])
# A fourth group: more groups than the problem, which CSDA does not allow.
four_group_xs = make_xs([0.0, 0.3, 0.2, 0.1])


def problem_args(**overrides):
    quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
    args = dict(
        mesh=grid,
        num_groups=3,
        groupsets=[
            {"groups_from_to": (0, 0), "angular_quadrature": quad,
             "inner_linear_method": "petsc_gmres", "l_abs_tol": 1e-12, "l_max_its": 1000},
            {"groups_from_to": (1, 2), "angular_quadrature": quad,
             "inner_linear_method": "petsc_gmres", "l_abs_tol": 1e-12, "l_max_its": 1000},
        ],
        xs_map=[{"block_ids": [0], "xs": split_safe_xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[0.0, 2.0, 0.0])],
        boundary_conditions=[{"name": name, "type": "reflecting"} for name in ("zmin", "zmax")],
        options={"csda_enabled": True},
    )
    args.update(overrides)
    return args


# An uncollided flux file is rejected at construction, before the file is read.
expect_rejected(
    lambda: DiscreteOrdinatesProblem(**problem_args(uncollided_flux="does_not_exist.h5")),
    "CSDA is not supported with an uncollided flux file",
    "uncollided flux")

# CSDA is steady-state only.
expect_rejected(
    lambda: DiscreteOrdinatesProblem(**problem_args(time_dependent=True)),
    "cannot be used in time-dependent mode", "time-dependent construction")

# The curvilinear sweeps do not solve for the energy slope.
sphere = OrthogonalMeshGenerator(
    node_sets=[[i / 8 for i in range(9)]], coord_sys="spherical").Execute()
sphere.SetUniformBlockID(0)
sphere_quad = GLProductQuadrature1DSpherical(n_polar=4, scattering_order=0)
for sweep_type in ("AAH", "CBC"):
    expect_rejected(
        lambda: DiscreteOrdinatesCurvilinearProblem(**problem_args(
            mesh=sphere,
            groupsets=[dict(groupset, angular_quadrature=sphere_quad)
                       for groupset in problem_args()["groupsets"]],
            boundary_conditions=[],
            sweep_type=sweep_type)),
        "CSDA is not supported for 1D spherical problems", f"spherical {sweep_type}")

# The two-grid operator omits the CSDA slowing-down operator, so TGDSA is rejected. WGDSA builds a
# CSDA operator and is accepted.
groupsets = problem_args()["groupsets"]
groupsets[1] = dict(groupsets[1], apply_tgdsa=True)
expect_rejected(
    lambda: DiscreteOrdinatesProblem(**problem_args(groupsets=groupsets)),
    "Groupset 1: apply_tgdsa is not supported with CSDA", "apply_tgdsa")
groupsets = problem_args()["groupsets"]
groupsets[1] = dict(groupsets[1], apply_wgdsa=True)
DiscreteOrdinatesProblem(**problem_args(groupsets=groupsets))

# CSDA requires at least one material to supply energy bounds.
unbounded = MultiGroupXS()
unbounded.CreateSimpleOneGroup(sigma_t=0.0, c=0.0)
expect_rejected(
    lambda: DiscreteOrdinatesProblem(**problem_args(
        num_groups=1,
        groupsets=[{"groups_from_to": (0, 0),
                    "angular_quadrature": GLProductQuadrature1DSlab(
                        n_polar=4, scattering_order=0)}],
        xs_map=[{"block_ids": [0], "xs": unbounded}], volumetric_sources=[])),
    "complete energy group structure", "missing problem energy structure")

# CSDA with no charged group would silently run neutral transport, so it is rejected.
neutral_xs = make_xs([0.0, 0.0, 0.0])
expect_rejected(
    lambda: DiscreteOrdinatesProblem(**problem_args(
        xs_map=[{"block_ids": [0], "xs": neutral_xs}], volumetric_sources=[])),
    "at least one charged-particle group", "no charged groups")

# Multi-block CSDA libraries must supply the CEPXS ordering explicitly.
multi_species_bounds = [3.0, 2.0, 1.0, 2.0, 1.0]
expect_rejected(
    lambda: make_xs([0.8, 0.8, 0.0, 0.0], bounds=multi_species_bounds),
    "requires particle_order", "missing multi-block particle order")
four_group_quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
four_group_args = problem_args(
    num_groups=4,
    groupsets=[{"groups_from_to": (0, 3), "angular_quadrature": four_group_quad}],
    xs_map=[],
    volumetric_sources=[],
)

# The same structure is accepted when its CEPXS block ordering is supplied.
explicit_species_xs = make_xs(
    [0.8, 0.8, 0.0, 0.0],
    bounds=multi_species_bounds,
    particle_order=["electron", "photon"],
)
DiscreteOrdinatesProblem(**{
    **four_group_args,
    "xs_map": [{"block_ids": [0], "xs": explicit_species_xs}],
})

# An electron block directly above a positron block, as in a CEPXS photon-source library in
# photon, electron, positron order, gives one charged range per species. It is accepted.
adjacent_species_xs = make_xs(
    [0.8, 0.8, 0.6, 0.6],
    bounds=multi_species_bounds,
    particle_order=["electron", "positron"],
)
DiscreteOrdinatesProblem(**{
    **four_group_args,
    "xs_map": [{"block_ids": [0], "xs": adjacent_species_xs}],
})

problem = DiscreteOrdinatesProblem(**problem_args())

expect_rejected(lambda: problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": neutral_xs}]),
                "at least one charged-particle group", "replacement with no charged groups")

# Switching an existing CSDA problem to adjoint or time-dependent mode is rejected.
expect_rejected(lambda: problem.SetAdjoint(True),
                "CSDA is not supported for adjoint problems", "adjoint switch")
expect_rejected(lambda: problem.SetTimeDependentMode(),
                "cannot be used in time-dependent mode", "time-dependent switch")

# Only the steady-state fixed-source solver supports CSDA.
for eigen_solver in (PowerIterationKEigenSolver, NonLinearKEigenSolver):
    expect_rejected(lambda: eigen_solver(problem=problem).Initialize(),
                    "CSDA is only supported by the steady-state fixed-source solver",
                    eigen_solver.__name__)

# Replacement cross sections that split a charged block across groupsets are rejected.
expect_rejected(lambda: problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": split_xs}]),
                "is split across groupsets", "split XS map")

# Replacement CSDA cross sections with the wrong number of groups are rejected as bad
# input rather than as an internal error.
expect_rejected(lambda: problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": four_group_xs}]),
                "incompatible with the configured number of groups", "group count")

# Even a neutral material must agree on both bounds, not just group widths.
for bounds in ([6.0, 4.0, 2.0, 0.0], [4.0, 3.0, 2.0, 1.0]):
    conflicting_xs = make_xs([0.0, 0.0, 0.0], bounds=bounds)
    conflicting_map = [{"block_ids": [0], "xs": split_safe_xs},
                       {"block_ids": [1], "xs": conflicting_xs}]
    expect_rejected(
        lambda: DiscreteOrdinatesProblem(**problem_args(xs_map=conflicting_map)),
        "all supplied energy group structures must match", "constructor energy mismatch")
    expect_rejected(
        lambda: problem.SetXSMap(xs_map=conflicting_map),
        "all supplied energy group structures must match",
        "replacement energy mismatch")

# The rejected calls must not have changed the problem: it still solves in forward
# mode with the original cross sections and closes both balances.
solver = SteadyStateSourceSolver(problem=problem)
solver.Initialize()
solver.Execute()
balance = solver.ComputeBalanceTable()
max_balance = max(abs(balance["csda_particle_balance"]), abs(balance["csda_energy_balance"]))
assert max_balance < 1e-9, balance

if comm.rank == 0:
    print(f"CSDA_VALIDATION_MAX_BALANCE={max_balance:.12e}")
