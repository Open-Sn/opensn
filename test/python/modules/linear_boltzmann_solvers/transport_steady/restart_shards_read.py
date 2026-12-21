# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Two readers must agree on errors in file 3 of a four-rank restart.

A change in one file is inconsistent with the other three. A bad coordinate
also tests rank-local failure before the optional transient solver callback.
"""

from shutil import copyfile

import h5py
import numpy as np
from mpi4py import MPI
from pyopensn.context import Log
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.solver import TransientSolver
from restart_quadrature import make_solver, model

comm = MPI.COMM_WORLD
mesh, xs, q = model()


def read(initial=False, quadrature=q):
    path = "read_initial_condition_path" if initial else "read_restart_path"
    problem, solver = make_solver(mesh, xs, "AAH", quadrature, **{path: "copy_"})
    if initial:
        solver = TransientSolver(problem=problem, dt=0.1, stop_time=0.3, initial_state="existing")
    solver.Initialize()
    return problem


def reject(diagnostic, initial=False, quadrature=q):
    message = ""
    try:
        read(initial, quadrature)
    except ValueError as error:
        message = str(error)
    messages = comm.allgather(message)
    if len(set(messages)) != 1 or diagnostic not in message:
        raise RuntimeError(f"Expected a collective {diagnostic} error, got {messages}")


def change(dataset, offset):
    if comm.rank == 0:
        with h5py.File("copy_3.restart.h5", "r+") as state:
            state[dataset][0] += offset
    comm.Barrier()


def change_version(offset):
    if comm.rank == 0:
        with h5py.File("copy_3.restart.h5", "r+") as state:
            version = int(state.attrs["restart_format_version"])
            state.attrs.modify("restart_format_version", version + offset)
    comm.Barrier()


if comm.rank == 0:
    for rank in range(4):
        copyfile(f"state_{rank}.restart.h5", f"copy_{rank}.restart.h5")
comm.Barrier()
control = read()
if not comm.allreduce(np.allclose(control.GetPhiNewLocal(), 1.0, rtol=0, atol=1.e-10), op=MPI.LAND):
    raise RuntimeError("Repartitioning changed the unit flux.")
# A transient initialization reads the steady checkpoint before it changes the problem mode.
other = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=4, scattering_order=0)
reject("restart angular quadrature", initial=True, quadrature=other)
change_version(-1)
reject("format version differs")
change_version(1)
change("mesh/nodes_x", 0.125)
reject("node coordinates")
reject("node coordinates", initial=True)
change("mesh/nodes_x", -0.125)
change("moment_harmonics", 1)
reject("incompatible moment labels")
change("moment_harmonics", -1)
change("psi_quadrature_gs0", 0.125)
reject("inconsistent restart angular quadrature across writer files")
# An unlabeled legacy file has only one possible scalar moment order.
if comm.rank == 0:
    for rank in range(4):
        copyfile(f"state_{rank}.restart.h5", f"copy_{rank}.restart.h5")
        with h5py.File(f"copy_{rank}.restart.h5", "r+") as state:
            del state["moment_harmonics"]
comm.Barrier()
legacy = read()
np.testing.assert_array_equal(legacy.GetPhiNewLocal(), control.GetPhiNewLocal())
if comm.rank == 0:
    Log("RESTART_SHARDS_READ=1")
