#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
A failed time step leaves the transient solver usable or refuses to step, by the phase it failed in.

The problem stores one angular flux. The sweeps of a step read it as psi^n, and after the groupsets
converge one more sweep per groupset overwrites it with psi^{n+1}. A step that fails before those
final sweeps restores phi and the time and leaves psi^n unchanged, so the solver can step again. A
step that fails in a final sweep leaves the groupsets before it at psi^{n+1} and the others at
psi^n. The solver cannot restore that, so Advance() and Execute() raise an error until
Initialize() replaces the state.

The model is a 1D slab with two groups, one groupset per group, classic Richardson with one
iteration, and one across-groupset iteration. Each step then builds the source four times, in this
order: the solve of groupset 0, the solve of groupset 1, the final sweep of groupset 0, and the
final sweep of groupset 1. The solver warns that the across-groupset iteration did not converge,
which is intended. The volumetric source is a callback, which every source build calls once per
local node for group 0. BUILDS_PER_STEP checks the count of four on a step that does not fail. For
each build k = 1 to 4, the callback then raises on the first call of build k of a step from the
zero state, and the step must raise the callback's error and leave the time unchanged. A final
sweep builds its source before it sweeps, and the ranks agree on a failure of that preparation
before the sweep, which communicates, so k = 3, 4 raise the callback's error on every rank as a
RuntimeError that names it. Then:

* k = 1, 2 (the solve): the next step must succeed and match a step from the same zero state.
  SOLVE_FAILURE_PHI_DIFF is the larger difference of the two.
* k = 3, 4 (the final sweeps; at k = 4 groupset 0 holds psi^{n+1}): Advance() and Execute() must
  raise the solver's error. After Initialize() with initial_state="zero", a step must match a step
  from the zero state. RECOVERED_PHI_DIFF is the larger difference of the two.
* When the callback fails at k = 3 on rank 0 only, every rank must raise the callback's error.
* After a failure at k = 4, a solver with initial_state="existing" must still raise the solver's
  error after Initialize(). The problem holds the mark, so a second solver with
  initial_state="existing" on the same problem must raise it as well.
* A steady-state solve rewrites the whole angular flux. After SetSteadyStateMode(), a steady-state
  solve, and SetTimeDependentMode(), a solver with initial_state="existing" must step again.

END_OF_STEP_FAILURE_PASS is 1 if every call raised as stated. The phi differences are
max |phi - phi_ref| / max |phi_ref| over all ranks, where phi_ref is one step from the zero state.
Both runs take the same arithmetic, so the difference is round-off.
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
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver, TransientSolver


NUM_GROUPS = 2
DT = 0.1
BUILDS_PER_STEP = 4
USE_GPU = globals().get("use_gpus", False)
SWEEP_TYPE = globals().get("sweep_type", "AAH")


class SourceFailure(Exception):
    pass


class CountingSource:
    """Unit source strength that counts the source builds and can fail on a chosen one."""

    def __init__(self):
        self.calls = 0
        self.raise_at = None

    def __call__(self, group, time):
        if group == 0:
            self.calls += 1
            if self.raise_at is not None and self.calls == self.raise_at:
                raise SourceFailure("source callback failed on purpose")
        return 1.0


def make_problem(grid, xs, callback):
    groupsets = [
        {
            "groups_from_to": (g, g),
            "angular_quadrature": GLProductQuadrature1DSlab(n_polar=2, scattering_order=0),
            "allow_cycles": SWEEP_TYPE == "AAH",
            "inner_linear_method": "classic_richardson",
            "l_abs_tol": 1.0e-10,
            "l_max_its": 1,
        }
        for g in range(NUM_GROUPS)
    ]
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=NUM_GROUPS,
        time_dependent=True,
        use_gpus=USE_GPU,
        sweep_type=SWEEP_TYPE,
        groupsets=groupsets,
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], strength_function=callback)],
        boundary_conditions=[
            {"name": "zmin", "type": "vacuum"},
            {"name": "zmax", "type": "vacuum"},
        ],
        options={
            "save_angular_flux": True,
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


def make_solver(problem, initial_state):
    return TransientSolver(
        problem=problem, dt=DT, theta=1.0, stop_time=10.0, initial_state=initial_state,
        max_ags_iterations=1, verbose=False
    )


def raises(func, exc_type, text=None):
    try:
        func()
    except exc_type as err:
        return text is None or text in str(err)
    return False


def phi_diff(problem, phi_ref, ref_max):
    phi = list(problem.GetPhiNewLocal())
    local = max([abs(a - b) for a, b in zip(phi, phi_ref)] + [0.0])
    return comm.allreduce(local, op=MPI.MAX) / ref_max


if __name__ == "__main__":
    nodes = [i * 0.5 for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.LoadFromOpenSn(os.path.join(
        os.path.dirname(__file__), "../../../../assets/xs/simple_2g_downscatter_td.cxs"))

    # Reference: one step from the zero state, and the source builds it takes.
    ref_source = CountingSource()
    ref_problem = make_problem(grid, xs, ref_source)
    ref_solver = make_solver(ref_problem, "zero")
    ref_solver.Initialize()
    ref_source.calls = 0
    ref_solver.Advance()
    phi_ref = list(ref_problem.GetPhiNewLocal())
    ref_max = comm.allreduce(max([abs(v) for v in phi_ref] + [0.0]), op=MPI.MAX)
    # One flux moment, so each local node has NUM_GROUPS values.
    calls_per_build = len(phi_ref) // NUM_GROUPS
    builds = ref_source.calls / calls_per_build
    builds_min = comm.allreduce(builds, op=MPI.MIN)
    builds_max = comm.allreduce(builds, op=MPI.MAX)

    ok = builds_min == BUILDS_PER_STEP and builds_max == BUILDS_PER_STEP

    source = CountingSource()
    problem = make_problem(grid, xs, source)
    solver = make_solver(problem, "zero")
    solve_failure_diff = 0.0
    recovered_diff = 0.0
    for build in range(1, BUILDS_PER_STEP + 1):
        solver.Initialize()
        source.calls = 0
        source.raise_at = (build - 1) * calls_per_build + 1
        if build <= 2:
            ok = raises(solver.Advance, SourceFailure) and ok
        else:
            ok = raises(solver.Advance, RuntimeError, "SourceFailure") and ok
        source.raise_at = None
        ok = problem.GetTime() == 0.0 and ok
        if build <= 2:
            # A failure in the solve leaves psi^n, so the solver steps again from the same state.
            solver.Advance()
            solve_failure_diff = max(solve_failure_diff, phi_diff(problem, phi_ref, ref_max))
        else:
            # A failure in a final sweep leaves psi partly advanced.
            ok = raises(solver.Advance, RuntimeError, "angular flux") and ok
            ok = raises(solver.Execute, RuntimeError, "angular flux") and ok
            ok = problem.GetTime() == 0.0 and ok
            # initial_state="zero" replaces the state.
            solver.Initialize()
            solver.Advance()
            recovered_diff = max(recovered_diff, phi_diff(problem, phi_ref, ref_max))

    # A final sweep whose source fails on one rank must stop every rank before the sweep.
    solver.Initialize()
    source.calls = 0
    source.raise_at = 2 * calls_per_build + 1 if rank == 0 else None
    ok = raises(solver.Advance, RuntimeError, "Rank 0: SourceFailure") and ok
    source.raise_at = None
    ok = problem.GetTime() == 0.0 and ok

    # initial_state="existing" keeps the angular flux, so the solver still refuses to step.
    existing_source = CountingSource()
    existing_problem = make_problem(grid, xs, existing_source)
    existing_solver = make_solver(existing_problem, "existing")
    existing_solver.Initialize()
    existing_source.calls = 0
    existing_source.raise_at = (BUILDS_PER_STEP - 1) * calls_per_build + 1
    ok = raises(existing_solver.Advance, RuntimeError, "SourceFailure") and ok
    existing_source.raise_at = None
    existing_solver.Initialize()
    ok = raises(existing_solver.Advance, RuntimeError, "angular flux") and ok

    # The problem holds the mark, so another solver on it refuses to step too.
    other_solver = make_solver(existing_problem, "existing")
    other_solver.Initialize()
    ok = raises(other_solver.Advance, RuntimeError, "angular flux") and ok
    ok = raises(other_solver.Execute, RuntimeError, "angular flux") and ok

    # A completed steady-state solve replaces the angular flux, so stepping resumes.
    existing_problem.SetSteadyStateMode()
    steady_solver = SteadyStateSourceSolver(problem=existing_problem, max_ags_iterations=1)
    steady_solver.Initialize()
    steady_solver.Execute()
    existing_problem.SetTimeDependentMode()
    resumed_solver = make_solver(existing_problem, "existing")
    resumed_solver.Initialize()
    ok = not raises(resumed_solver.Advance, RuntimeError) and ok

    ok = comm.allreduce(1 if ok else 0, op=MPI.MIN) == 1

    if rank == 0:
        print(f"BUILDS_PER_STEP {builds_min:.1f} {builds_max:.1f}")
        print(f"SOLVE_FAILURE_PHI_DIFF {solve_failure_diff:.6e}")
        print(f"RECOVERED_PHI_DIFF {recovered_diff:.6e}")
        print(f"END_OF_STEP_FAILURE_PASS {1 if ok else 0}")
