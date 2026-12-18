# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Write the reflecting unit-flux square on four ranks for two readers."""

import numpy as np
from mpi4py import MPI
from pyopensn.context import Log
from restart_quadrature import make_solver, model

mesh, xs, q = model()
problem, solver = make_solver(mesh, xs, "AAH", q, restart_writes_enabled=True,
                              write_restart_path="state_")
solver.Initialize()
solver.Execute()
comm = MPI.COMM_WORLD
unit_flux = np.allclose(problem.GetPhiNewLocal(), 1.0, rtol=0, atol=1.e-10)
if not comm.allreduce(solver.IsConverged() and unit_flux, op=MPI.LAND):
    raise RuntimeError("The reflecting square should have unit flux.")
if comm.rank == 0:
    Log("RESTART_SHARDS_WRITE=1")
