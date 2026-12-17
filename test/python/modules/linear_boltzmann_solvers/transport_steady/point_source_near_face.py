# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A unit point source must produce one particle per second, even very near a face."""

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab, GLCProductQuadrature2DXY
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS


def production_error(dimension, offset):
    # Two cells, with the common face at z = 0.25 in 1D and x = 0.25 otherwise.
    nodes = [[0.0, 0.25, 0.5]] + [[0.0, 1.0]] * (dimension - 1)
    position = 0.25 + offset
    if dimension == 1:
        xyz = (0.0, 0.0, position)
        quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
    else:
        xyz = (position, 0.37, 0.43 if dimension == 3 else 0.0)
        rule = GLCProductQuadrature2DXY if dimension == 2 else GLCProductQuadrature3DXYZ
        quad = rule(n_polar=4, n_azimuthal=8, scattering_order=0)
    mesh = OrthogonalMeshGenerator(node_sets=nodes).Execute()
    mesh.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.0)
    problem = DiscreteOrdinatesProblem(
        mesh=mesh,
        num_groups=1,
        xs_map=[dict(block_ids=[0], xs=xs)],
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad, l_abs_tol=1.e-12)],
        point_sources=[PointSource(location=xyz, strength=[1.0])],
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    balance = solver.ComputeBalanceTable()
    assert solver.IsConverged() and abs(balance["balance"]) < 1.e-9
    return abs(balance["production_rate"] - 1.0)


# On the face both cells support the source. Very close to it, only one does.
error = max(production_error(dim, offset) for dim in (1, 2, 3) for offset in (0.0, 5.e-7))
if MPI.COMM_WORLD.rank == 0:
    print(f"MaxPointProductionError={error:.12e}")
