#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
A restart whose files come from different restarts is rejected on every rank.

Two problems write steady-state restarts with the same time to two stems. Each problem chooses its
own restart run ID. Rank 1's file of the first restart then replaces rank 1's file of the second,
which is what a failed rename on one rank leaves behind. Reading the second restart must raise the
same error on every rank, while reading the first, unmixed restart must succeed.

Checks:
  RESTART_MIXED_FILES_REJECTED: 1 if every rank raised the same error for the mixed restart.
  RESTART_UNMIXED_READ: 1 if every rank read the unmixed restart.
"""

import os
import shutil
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def make_problem(options):
    nodes = [i / 6.0 for i in range(7)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.5)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": (0, 0),
                    "angular_quadrature": GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=4,
                                                                   scattering_order=0),
                    "inner_linear_method": "petsc_gmres",
                    "l_abs_tol": 1.0e-10}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        options={"verbose_inner_iterations": False, **options},
    )


def write_restart(stem):
    problem = make_problem({"restart_writes_enabled": True,
                            "write_delayed_psi_to_restart": False,
                            "write_restart_path": stem})
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()


def read_error(stem):
    """The error that reading the restart raised, or None. Collective."""
    try:
        solver = SteadyStateSourceSolver(problem=make_problem({"read_restart_path": stem}))
        solver.Initialize()
    except Exception as error:
        return f"{type(error).__name__}: {error}"
    return None


if __name__ == "__main__":
    if rank == 0:
        os.makedirs("restart_mixed_files", exist_ok=True)
    comm.Barrier()
    write_restart("restart_mixed_files/first")
    write_restart("restart_mixed_files/second")
    comm.Barrier()
    if rank == 1:
        shutil.copyfile("restart_mixed_files/first1.restart.h5",
                        "restart_mixed_files/second1.restart.h5")
    comm.Barrier()

    mixed_errors = comm.allgather(read_error("restart_mixed_files/second"))
    mixed_rejected = int(mixed_errors[0] is not None
                         and "from a different restart" in mixed_errors[0]
                         and all(error == mixed_errors[0] for error in mixed_errors))
    unmixed_read = int(all(error is None
                           for error in comm.allgather(read_error("restart_mixed_files/first"))))

    comm.Barrier()
    if rank == 0:
        shutil.rmtree("restart_mixed_files")
        print(f"RESTART_MIXED_FILES_REJECTED {mixed_rejected}")
        print(f"RESTART_UNMIXED_READ {unmixed_read}")
