#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
A transient started with initial_state="zero" does not depend on the problem's history.

A slab with reflecting boundaries on both ends has a sweep cycle: one end's incoming angular flux is
lagged from the previous sweep. Each solve does a single classic Richardson sweep (l_max_its = 1),
so a step reads the lagged flux directly. initial_state="zero" sets the state to zero, including
the lagged flux. A step from it therefore equals the same step of a new problem, which has never
swept, bit for bit on the same decomposition: a 1D slab adds no contributions from other ranks to a
cell's flux, so the sweeps are deterministic.

The history makes the lagged flux nonzero: ten steps from zero reach the infinite-medium
equilibrium phi = Q / sigma_a, where the angular flux is psi = phi / 2 (the Gauss-Legendre weights
sum to 2). If the zero state kept that lagged flux, the first sweep of the step would see it at the
lagged end instead of zero. The difference reaches the step's final sweep after crossing the slab
and back, attenuated with sigma_a + 1 / (v dt) = 1.5 cm^-1, so phi at that end would differ by
psi / phi * sum over mu > 0 of w exp(-2 * 1.5 * L / mu) / sum of w = 0.5 * 3.28e-4 = 1.64e-4
relative (L = 2 cm, 4-point Gauss-Legendre quadrature), far above round-off.

ZERO_STATE_REL_DIFF is max |phi - phi_new_problem| / (Q / sigma_a) over all ranks.
HISTORY_LAGGED_REL_CHANGE is the same measure between the state after the history and zero, to show
that the history left a nonzero state to clear.
"""

import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver

LENGTH = 2.0
NUM_CELLS = 40
SIGMA_T = 1.0
Q = 2.0
# v = 1 cm/s, so 1 / (v dt) = 0.5 cm^-1.
DT = 2.0


def make_problem():
    nodes = [i * LENGTH / NUM_CELLS for i in range(NUM_CELLS + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(SIGMA_T, 0.0, 1.0)

    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        time_dependent=True,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                "inner_linear_method": "classic_richardson",
                "l_abs_tol": 1.0e-14,
                "l_max_its": 1,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[Q])],
        boundary_conditions=[
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
        ],
        options={
            "save_angular_flux": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


def one_step_from_zero(problem):
    solver = TransientSolver(
        problem=problem, dt=DT, theta=1.0, stop_time=DT, initial_state="zero", verbose=False
    )
    solver.Initialize()
    solver.Execute()
    return list(problem.GetPhiNewLocal())


def max_rel_diff(a, b):
    local = max((abs(x - y) for x, y in zip(a, b)), default=0.0)
    return comm.allreduce(local, op=MPI.MAX) / (Q / SIGMA_T)


if __name__ == "__main__":
    if comm.size != 2:
        sys.exit(f"Incorrect number of processors. Expected 2 but got {comm.size}.")

    reference = one_step_from_zero(make_problem())

    # The history: ten steps towards equilibrium leave a nonzero lagged flux.
    problem = make_problem()
    history = TransientSolver(
        problem=problem, dt=DT, theta=1.0, stop_time=10 * DT, initial_state="zero", verbose=False
    )
    history.Initialize()
    history.Execute()
    history_change = max_rel_diff(list(problem.GetPhiNewLocal()), [0.0] * len(reference))

    restarted = one_step_from_zero(problem)
    zero_state_diff = max_rel_diff(restarted, reference)

    if rank == 0:
        print(f"HISTORY_LAGGED_REL_CHANGE {history_change:.6e}")
        print(f"ZERO_STATE_REL_DIFF {zero_state_diff:.6e}")
