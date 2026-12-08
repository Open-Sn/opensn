#!/usr/bin/env python3
"""Adjoint uncollided flux from ray tracing every cell against the material hull, on any number of
ranks.

With method="ray_trace" and ray_tracer="material_hull", each rank traces its own cells and rank 0
gathers the flux and writes the file, with the transport mode in which it was generated. The
problem is a 2 cm cube of 0.25 cm hexahedra, one group, sigma_t = 1 and isotropic scattering
ratio 0.5, with a point source inside a cell. The uncollided flux is generated in forward and in
adjoint mode, and each file is read by a collided problem in each mode.

With one group, isotropic scattering and an isotropic first-collision source, the adjoint
angular flux is the forward one in the opposite direction, so the scalar fluxes of the two
problems agree to the tolerance of the linear solver.

Prints:
  AdjointRayTraceAdjointFileInForwardRejected: 1 if a forward problem rejects the adjoint file.
  AdjointRayTraceForwardFileInAdjointRejected: 1 if an adjoint problem rejects the forward file.
  AdjointRayTraceAdjointFileAccepted: 1 if an adjoint problem accepts the adjoint file.
  AdjointRayTraceMaxRelDiff: the largest relative difference, over all ranks, between the scalar
    flux of the adjoint problem and that of the forward problem.
  AdjointRayTraceBalanceResidual: |balance| / production of the adjoint problem.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import (
        DiscreteOrdinatesProblem,
        SteadyStateSourceSolver,
        UncollidedProblem,
        UncollidedSolver,
    )
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

FORWARD_FILE_IN_ADJOINT = "was generated in forward mode, but the problem is in adjoint mode"
ADJOINT_FILE_IN_FORWARD = "was generated in adjoint mode, but the problem is in forward mode"
SOURCE = (0.83, 1.12, 0.97)


def generate(grid, xs, file_name, adjoint):
    if rank == 0 and os.path.exists(file_name):
        os.remove(file_name)
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        point_sources=[PointSource(location=list(SOURCE), strength=[1.0])],
        exact_near_source_leakage=True,
        scattering_order=0,
        method="ray_trace",
        ray_tracer="material_hull",
        options={"adjoint": adjoint},
    )
    solver = UncollidedSolver(problem=problem, file_name=file_name)
    solver.Initialize()
    solver.Execute()


def make_problem(grid, xs, file_name, adjoint):
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": [0, 0],
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=4, n_azimuthal=8, scattering_order=0
                ),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 100,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        uncollided_flux=file_name,
        options={"adjoint": adjoint, "verbose_inner_iterations": False},
    )


def rejected(action, expected):
    try:
        action()
    except ValueError as error:
        return expected in str(error)
    return False


def accepted(action):
    try:
        action()
    except ValueError:
        return False
    return True


if __name__ == "__main__":
    nodes = [0.25 * i for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.5)

    forward_file = f"uncollided_adjoint_ray_trace_forward_np{size}.h5"
    adjoint_file = f"uncollided_adjoint_ray_trace_adjoint_np{size}.h5"
    generate(grid, xs, forward_file, adjoint=False)
    generate(grid, xs, adjoint_file, adjoint=True)

    adjoint_in_forward = rejected(
        lambda: make_problem(grid, xs, adjoint_file, adjoint=False), ADJOINT_FILE_IN_FORWARD
    )
    forward_in_adjoint = rejected(
        lambda: make_problem(grid, xs, forward_file, adjoint=True), FORWARD_FILE_IN_ADJOINT
    )
    adjoint_accepted = accepted(lambda: make_problem(grid, xs, adjoint_file, adjoint=True))

    fluxes = []
    for file_name, adjoint in ((forward_file, False), (adjoint_file, True)):
        problem = make_problem(grid, xs, file_name, adjoint)
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
        fluxes.append(list(problem.GetPhiNewLocal()))
        if adjoint:
            balance = solver.ComputeBalanceTable()
            balance_residual = abs(balance["balance"]) / balance["production_rate"]

    forward_flux, adjoint_flux = fluxes
    if len(forward_flux) != len(adjoint_flux):
        raise RuntimeError("The forward and adjoint flux vectors have different sizes.")
    max_rel_diff = max(abs(a - f) / abs(f) for f, a in zip(forward_flux, adjoint_flux))
    max_rel_diff = MPI.COMM_WORLD.allreduce(max_rel_diff, op=MPI.MAX)

    if rank == 0:
        print(f"AdjointRayTraceAdjointFileInForwardRejected={int(adjoint_in_forward)}")
        print(f"AdjointRayTraceForwardFileInAdjointRejected={int(forward_in_adjoint)}")
        print(f"AdjointRayTraceAdjointFileAccepted={int(adjoint_accepted)}")
        print(f"AdjointRayTraceMaxRelDiff={max_rel_diff:.8e}")
        print(f"AdjointRayTraceBalanceResidual={balance_residual:.8e}")
        sys.stdout.flush()
        for file_name in (forward_file, adjoint_file):
            if os.path.exists(file_name):
                os.remove(file_name)
