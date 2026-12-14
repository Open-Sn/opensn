# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A critical eigenstate stays stationary when read as a transient initial condition."""

from pathlib import Path

import numpy as np
from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver, TransientSolver
from pyopensn.xs import MultiGroupXS


grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.25, 0.5, 0.75, 1.0]]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
folder = Path(__file__).resolve().parents[4] / "assets" / "xs"
xs.LoadFromOpenSn(str(folder / "xs1g_delayed_crit_2p.cxs"))


def problem(**restart):
    quad = GLProductQuadrature1DSlab(n_polar=2, scattering_order=0)
    return DiscreteOrdinatesProblem(
        mesh=grid, num_groups=1, time_dependent=False,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1.0e-13)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[dict(name=k, type="reflecting") for k in ("zmin", "zmax")],
        options=dict(use_precursors=True, save_angular_flux=True, verbose_inner_iterations=False,
                     **restart),
    )


writer = problem(restart_writes_enabled=True, write_restart_path="pi_equilibrium")
power = PowerIterationKEigenSolver(problem=writer, k_tol=1.0e-12)
power.Initialize()
power.Execute()
if not power.IsConverged():
    raise RuntimeError("Power iteration did not converge")

# The mirror slab has no leakage and nu Sigma_f = Sigma_a = 0.3. Its flux is
# stationary only if both delayed families start at their equilibrium values.
initial = np.array(writer.GetPhiNewLocal(), copy=True)
reader = problem(read_initial_condition_path="pi_equilibrium")
solver = TransientSolver(problem=reader, dt=0.25, stop_time=0.5, initial_state="existing",
                         verbose=False)
solver.Initialize()
error = abs(power.GetEigenvalue() - 1.0)
for _ in range(2):
    solver.Advance()
    if not solver.IsConverged():
        raise RuntimeError("Transient iteration did not converge")
    drift = np.asarray(reader.GetPhiNewLocal()) / initial - 1.0
    if not np.all(np.isfinite(drift)):
        raise ArithmeticError("Nonfinite relative flux change")
    error = max(error, float(np.max(np.abs(drift))))
error = MPI.COMM_WORLD.allreduce(error, op=MPI.MAX)
if MPI.COMM_WORLD.rank == 0:
    print(f"PI_EQUILIBRIUM_ERROR={error:.12e}")
