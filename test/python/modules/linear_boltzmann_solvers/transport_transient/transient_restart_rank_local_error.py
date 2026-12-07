#!/usr/bin/env python3

"""A transient restart whose angular flux fails to read on one rank only is refused on every rank.

Two transient restarts are written with the same mesh and partition but different quadratures:
n_polar=2 and n_polar=4. Vacuum boundaries leave no lagged angular unknowns, so the lagged layout
fingerprints agree, and the scalar flux has the same size in both. A restart made of the first
run's rank-0 file and the second run's rank-1 file therefore fails only on rank 1, where the
angular flux has twice the values the n_polar=2 problem holds.

Checks:
- every rank raises from TransientSolver.Initialize() instead of leaving the other rank waiting in
  a collective;
- the angular flux of the problem is not set from the restart on any rank, including rank 0, whose
  own file is valid (it stays zero);
- the intact restart still sets the full angular flux: it equals the writer's to round-off.
"""

import os
import shutil
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank
size = comm.size

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver

WORK_DIR = "transient_restart_rank_local_error"


def write_xs_file(xs_path):
    if rank == 0:
        with open(xs_path, "w", encoding="ascii") as xs_file:
            xs_file.write(
                """NUM_GROUPS 1
NUM_MOMENTS 1

INV_VELOCITY_BEGIN
0 1.0
INV_VELOCITY_END

SIGMA_T_BEGIN
0 1.0
SIGMA_T_END

SIGMA_A_BEGIN
0 0.5
SIGMA_A_END

TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 0.5
TRANSFER_MOMENTS_END
"""
            )
    comm.Barrier()


def make_problem(xs_path, n_polar, restart_read="", restart_write=""):
    nodes = [i / 10.0 for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.LoadFromOpenSn(xs_path)

    options = {"save_angular_flux": True, "verbose_inner_iterations": False}
    if restart_read:
        options["read_restart_path"] = restart_read
    if restart_write:
        options["restart_writes_enabled"] = True
        options["write_restart_path"] = restart_write

    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        time_dependent=True,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLProductQuadrature1DSlab(
                    n_polar=n_polar, scattering_order=0
                ),
                "inner_linear_method": "petsc_richardson",
                "l_abs_tol": 1.0e-10,
                "l_max_its": 200,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        options=options,
    )


def write_restart(xs_path, n_polar, stem):
    """Takes one backward-Euler step and writes a restart; returns the angular flux written."""
    problem = make_problem(xs_path, n_polar, restart_write=stem)
    solver = TransientSolver(
        problem=problem, dt=0.1, theta=1.0, stop_time=0.1, initial_state="zero", verbose=False
    )
    solver.Initialize()
    solver.Execute()
    return [list(v) for v in problem.GetPsi()]


def max_abs(psi):
    return max((abs(x) for v in psi for x in v), default=0.0)


if __name__ == "__main__":
    if size != 2:
        sys.exit(f"Incorrect number of processors. Expected 2 but got {size}.")

    if rank == 0:
        shutil.rmtree(WORK_DIR, ignore_errors=True)
        for sub in ("n2", "n4", "mixed"):
            os.makedirs(os.path.join(WORK_DIR, sub))
    comm.Barrier()
    xs_path = os.path.join(WORK_DIR, "one_group_td.xs")
    write_xs_file(xs_path)

    n2_stem = os.path.join(WORK_DIR, "n2", "transient")
    n4_stem = os.path.join(WORK_DIR, "n4", "transient")
    mixed_stem = os.path.join(WORK_DIR, "mixed", "transient")
    written_psi = write_restart(xs_path, 2, n2_stem)
    write_restart(xs_path, 4, n4_stem)

    comm.Barrier()
    if rank == 0:
        shutil.copy(n2_stem + "0.restart.h5", mixed_stem + "0.restart.h5")
        shutil.copy(n4_stem + "1.restart.h5", mixed_stem + "1.restart.h5")
    comm.Barrier()

    # Rank 1 cannot read its angular flux; rank 0 can.
    bad_problem = make_problem(xs_path, 2, restart_read=mixed_stem)
    bad_solver = TransientSolver(
        problem=bad_problem, dt=0.1, theta=1.0, stop_time=0.2, initial_state="existing",
        verbose=False
    )
    raised = 0
    try:
        bad_solver.Initialize()
    except Exception:
        raised = 1
    num_raised = comm.allreduce(raised, op=MPI.SUM)
    bad_psi_max = comm.allreduce(max_abs(bad_problem.GetPsi()), op=MPI.MAX)

    # The intact restart sets the whole angular flux.
    good_problem = make_problem(xs_path, 2, restart_read=n2_stem)
    good_solver = TransientSolver(
        problem=good_problem, dt=0.1, theta=1.0, stop_time=0.2, initial_state="existing",
        verbose=False
    )
    good_solver.Initialize()
    good_psi = [list(v) for v in good_problem.GetPsi()]
    local_diff = max(
        (abs(a - b) for va, vb in zip(good_psi, written_psi) for a, b in zip(va, vb)), default=0.0
    )
    sizes_match = int(all(len(a) == len(b) for a, b in zip(good_psi, written_psi)))
    good_diff = comm.allreduce(local_diff, op=MPI.MAX)
    good_sizes_match = comm.allreduce(sizes_match, op=MPI.MIN)
    written_max = comm.allreduce(max_abs(written_psi), op=MPI.MAX)

    # The step after the restart runs from the loaded state.
    good_solver.Execute()

    if rank == 0:
        print(f"RANK_LOCAL_RESTART_ERROR_RANKS_RAISED {num_raised}")
        print(f"RANK_LOCAL_RESTART_ERROR_PSI_MAX {bad_psi_max:.6e}")
        # The written angular flux is nonzero, so a zero angular flux shows that none was set.
        print(f"RANK_LOCAL_RESTART_WRITTEN_PSI_NONZERO {int(written_max > 0.0)}")
        print(f"RANK_LOCAL_RESTART_VALID_PSI_SIZES_MATCH {good_sizes_match}")
        print(f"RANK_LOCAL_RESTART_VALID_PSI_MAX_ABS_DIFF {good_diff:.6e}")

    comm.Barrier()
    if rank == 0:
        shutil.rmtree(WORK_DIR, ignore_errors=True)
