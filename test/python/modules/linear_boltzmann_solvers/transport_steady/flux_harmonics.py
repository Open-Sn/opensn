# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Read a nonzero axial current with a different spherical-harmonic ordering."""

import numpy as np
from mpi4py import MPI
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
grid = OrthogonalMeshGenerator(node_sets=[[0, 1], [0, 1], [0, 0.2, 0.5, 0.8, 1]]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.2)


def build(method):
    quad = GLCProductQuadrature3DXYZ(
        n_polar=4, n_azimuthal=8, scattering_order=1, operator_method=method
    )
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad, l_abs_tol=1.0e-12)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[dict(name="zmin", type="isotropic", group_strength=[1.0])],
    )
    return problem, [(h.ell, h.m) for h in quad.GetMomentToHarmonicsIndexMap()]


base = "flux_harmonics_moments"
source, written = build("standard")
solver = SteadyStateSourceSolver(problem=source)
solver.Initialize()
solver.Execute()
assert solver.IsConverged()
source.WriteFluxMoments(base)
values = np.asarray(source.GetPhiNewLocal()).reshape(-1, len(written))
assert np.max(abs(values[:, written.index((1, 0))])) > 1.0e-4

target, requested = build("galerkin_three")
target.ReadFluxMoments(base, False)
assert written.index((1, 0)) != requested.index((1, 0))
expected = values[:, [written.index(h) for h in requested]].ravel()
# Every rank compares its own cells. The marker reports the result of all of them.
local_ok = bool(np.array_equal(np.asarray(target.GetPhiOldLocal()), expected))
ok = comm.allreduce(local_ok, op=MPI.LAND)
if comm.rank == 0:
    print(f"FluxHarmonicsOK={int(ok)}")
