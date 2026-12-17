# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""BDF2 checkpoints must retain the axial current in both time levels."""

from tempfile import TemporaryDirectory

import h5py
import numpy as np
from mpi4py import MPI
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
grid = OrthogonalMeshGenerator(node_sets=[[0, 1], [0, 1], [0, 0.2, 0.5, 0.8, 1]]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.2, velocity=2.0)
dt = 0.125


def run(method, steps, read="", write=""):
    quad = GLCProductQuadrature3DXYZ(
        n_polar=4, n_azimuthal=8, scattering_order=1, operator_method=method
    )
    options = dict(save_angular_flux=True, verbose_inner_iterations=False)
    if write:
        options.update(restart_writes_enabled=True, write_restart_path=write)
    if read:
        options.update(read_restart_path=read)
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=1, time_dependent=True, sweep_type="CBC",
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad, l_abs_tol=1.0e-13)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[dict(name="zmin", type="isotropic", group_strength=[1.0])],
        options=options,
    )
    solver = TransientSolver(
        problem=problem, dt=dt, stop_time=steps * dt, time_scheme="bdf2",
        initial_state="existing" if read else "zero", verbose=False
    )
    solver.Initialize()
    solver.Execute()
    return problem, [(h.ell, h.m) for h in quad.GetMomentToHarmonicsIndexMap()]


work = TemporaryDirectory(dir=".") if comm.rank == 0 else None
base = comm.bcast(work.name if comm.rank == 0 else None)
before, after = base + "/before", base + "/after"
_, written = run("standard", 3, write=before)
# Write the state back before taking another step, so both time levels are observable.
_, restored = run("galerkin_three", 3, read=before, write=after)
resumed, _ = run("galerkin_three", 5, read=after)
direct, _ = run("galerkin_three", 5)
assert written.index((1, 0)) != restored.index((1, 0))
with h5py.File(f"{before}{comm.rank}.restart.h5") as src, \
        h5py.File(f"{after}{comm.rank}.restart.h5") as dst:
    for name in ("phi_old", "phi_new", "bdf2_phi_history"):
        data = src[name][:].reshape(-1, len(written))
        expected = data[:, [written.index(h) for h in restored]]
        np.testing.assert_array_equal(dst[name][:], expected.ravel())
    np.testing.assert_array_equal(src["bdf2_psi_history_gs0"][:], dst["bdf2_psi_history_gs0"][:])
np.testing.assert_allclose(resumed.GetPsi()[0], direct.GetPsi()[0], rtol=0, atol=2.0e-11)
comm.Barrier()
if comm.rank == 0:
    work.cleanup()
    print("RestartHarmonicsOK=1")
