# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Restart directions matter even if two quadratures have the same size.

On this XY mesh the 4 x 12 and 6 x 8 product rules each store 24 directions.
The CBC sweep on this mesh accepts the same delayed layout for both rules.
The reader must refuse the mismatched rule on every rank.
"""

from mpi4py import MPI
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
rank = comm.rank
dt = 0.125
path = "restart_quadrature_pulse"


def make_case(n_polar, n_azimuthal, steps, read=False, write=False):
    grid = OrthogonalMeshGenerator(
        node_sets=[[0.0, 0.35, 0.83, 1.0, 1.65, 2.0], [0.0, 0.3, 0.9, 1.2, 1.64]]
    ).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.2, c=0.3, velocity=2.0)
    quad = GLCProductQuadrature2DXY(
        n_polar=n_polar, n_azimuthal=n_azimuthal, scattering_order=0
    )
    options = dict(save_angular_flux=True, verbose_inner_iterations=False)
    if write:
        options.update(restart_writes_enabled=True, write_restart_path=path)
    if read:
        options.update(read_restart_path=path)
    problem = DiscreteOrdinatesProblem(
        mesh=grid, time_dependent=True, sweep_type="CBC", num_groups=1,
        groupsets=[dict(groups_from_to=[0, 0], angular_quadrature=quad, l_abs_tol=1.e-13)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[dict(name="xmin", type="isotropic", group_strength=[1.0])],
        options=options,
    )
    solver = TransientSolver(problem=problem, dt=dt, stop_time=steps * dt, theta=0.75,
                             initial_state="existing" if read else "zero", verbose=False)
    return problem, solver


writer, first = make_case(4, 12, 2, write=True)
first.Initialize()
first.Execute()
comm.Barrier()

# The quadrature change gives a different rule on every rank.
bad, reader = make_case(6, 8, 3, read=True)
refused = 0
try:
    reader.Initialize()
except ValueError as error:
    refused = int("restart angular quadrature" in str(error))
refusals = comm.allreduce(refused, op=MPI.SUM)
if rank == 0:
    print(f"RESTART_QUAD_REFUSALS {refusals}")
