# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""An interior detector on a long, narrow face must recover the downstream current."""

from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory

from mpi4py import MPI
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.response import ResponseEvaluator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
rank = comm.rank
cut = 0.35
# The two cells list their common face vertices in opposite orders. Two vertices
# of the partner face lie within the location tolerance of each anchor vertex.
grid = OrthogonalMeshGenerator(
    node_sets=[[0.0, cut, 0.79], [0.0, 1.0], [0.0, 2.0e6]],
    partitioner=KBAGraphPartitioner(nx=2, ny=1, nz=1, xcuts=[cut]),
).Execute()
grid.SetUniformBlockID(0)
grid.SetOrthogonalBoundaries()


def solve(adjoint, prefix):
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(0.47, 0.0)
    quadrature = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quadrature)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[
            dict(name="xmax" if adjoint else "xmin", type="isotropic", group_strength=[1.0])
        ],
        options=dict(adjoint=adjoint, save_angular_flux=True),
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    problem.WriteSurfaceAngularFluxes(prefix, [], {"cut": ("x", cut)})
    return problem


with TemporaryDirectory(dir=".") if rank == 0 else nullcontext() as folder:
    path = Path(comm.bcast(folder, root=0))
    data = [
        dict(
            name=name,
            file_prefixes=dict(surface_angular_fluxes=str(path / name)),
            surfaces=["cut"],
        )
        for name in ("forward", "adjoint")
    ]
    forward = solve(False, str(path / "forward"))
    current = forward.ComputeLeakage(["xmax"])["xmax"][0]
    adjoint = solve(True, str(path / "adjoint"))
    evaluator = ResponseEvaluator(problem=adjoint)
    evaluator.SetOptions(data=data)
    response = evaluator.EvaluateSurfaceResponse("forward", "adjoint", ["cut"])["cut"]
    error = abs(response["total"] / current - 1.0)
    comm.Barrier()

if rank == 0:
    print(f"THIN_SURFACE_RESPONSE_ERROR={error:.12e}")
