# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Test the P1 moment layout at load, before a sweep can hide an indexing error.

On a vacuum cube the odd moments vary by node. A change from the standard
to the Galerkin rule permutes the P1 harmonics. Every coefficient must
follow its harmonic label without any arithmetic.
"""

import numpy as np
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

mesh = OrthogonalMeshGenerator(node_sets=[[0.0, 1.0]] * 3).Execute()
mesh.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(1.0, 0.0)


def setup(method="standard", **options):
    q = GLCProductQuadrature3DXYZ(
        n_polar=2, n_azimuthal=4, scattering_order=1, operator_method=method
    )
    problem = DiscreteOrdinatesProblem(
        mesh=mesh, num_groups=1, xs_map=[dict(block_ids=[0], xs=xs)],
        groupsets=[dict(groups_from_to=[0, 0], angular_quadrature=q, allow_cycles=True,
                        inner_linear_method="petsc_gmres", l_abs_tol=1.e-12)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        options=options)
    return problem, SteadyStateSourceSolver(problem=problem), q.GetMomentToHarmonicsIndexMap()


writer, solver, indices = setup(restart_writes_enabled=True, write_restart_path="state_")
solver.Initialize()
solver.Execute()
if not solver.IsConverged():
    raise RuntimeError("The reference solve did not converge.")
order = [(h.ell, h.m) for h in indices]
phi = np.array(writer.GetPhiNewLocal(), copy=True).reshape(-1, 4)
reader, solver, _ = setup(read_restart_path="state_")
solver.Initialize()
np.testing.assert_array_equal(np.asarray(reader.GetPhiNewLocal()).reshape(-1, 4), phi)
reader, solver, indices = setup("galerkin_three", read_restart_path="state_")
solver.Initialize()
permutation = [order.index((h.ell, h.m)) for h in indices]
if np.array_equal(phi, phi[:, permutation]):
    raise RuntimeError("The test cannot distinguish the two moment orders.")
restored = np.asarray(reader.GetPhiNewLocal()).reshape(-1, 4)
np.testing.assert_array_equal(restored, phi[:, permutation])
Log("RESTART_MOMENT_ORDER=1")
