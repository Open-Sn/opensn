#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Errors that occur on one rank are raised on every rank.

Each case below fails on the last rank only. The script catches the error on every rank and then
calls a collective, which would wait forever if any rank had not raised. Every rank must raise the
same error.

Checks:
  VOLUME_FUNCTION_ERRORS_AGREED: 1 if, for each of sum_func, avg_func, max_func and min_func, an
    operation function that raises or returns NaN on the last rank raised the same error on every
    rank, and a valid function then gave the same value on every rank.
  SOURCE_GROUP_COUNT_ERROR_AGREED: 1 if a volumetric source function that returns the wrong number
    of group values on the last rank raised the same error on every rank.
  PVTU_ERROR_AGREED: 1 if a PVTU export whose piece cannot be written on the last rank raised the
    same error on every rank.
"""

import math
import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank
size = comm.size
last_rank = size - 1

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.math import VectorSpatialFunction
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def caught(action):
    """Runs `action` and returns the error it raises, or None."""
    try:
        action()
    except Exception as error:
        return f"{type(error).__name__}: {error}"
    return None


def agreed(error):
    """1 if every rank raised the same error, 0 otherwise. Collective."""
    errors = comm.allgather(error)
    return int(errors[0] is not None and all(other == errors[0] for other in errors))


def make_problem(sources):
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": (0, 0),
                    "angular_quadrature": GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=4,
                                                                   scattering_order=0),
                    "inner_linear_method": "petsc_gmres",
                    "l_abs_tol": 1.0e-8}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=sources,
        options={"verbose_inner_iterations": False},
    )


if __name__ == "__main__":
    nodes = [i / 6.0 for i in range(7)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.5)

    problem = make_problem([VolumetricSource(block_ids=[0], group_strength=[1.0])])
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    flux = problem.GetScalarFluxFieldFunction()[0]

    def volume_value(operation, function):
        interpolator = FieldFunctionInterpolationVolume()
        interpolator.SetOperationType(operation)
        interpolator.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
        interpolator.AddFieldFunction(flux)
        interpolator.SetOperationFunction(function)
        interpolator.Execute()
        return interpolator.GetValue()

    def raises_on_last_rank(value, block_id):
        if rank == last_rank:
            raise KeyError(block_id)
        return value

    def nan_on_last_rank(value, block_id):
        return math.nan if rank == last_rank else value

    volume_agreed = 1
    for operation in ("sum_func", "avg_func", "max_func", "min_func"):
        for function in (raises_on_last_rank, nan_on_last_rank):
            volume_agreed &= agreed(caught(lambda: volume_value(operation, function)))
        value = volume_value(operation, lambda value, block_id: 2.0 * value)
        values = comm.allgather(value)
        volume_agreed &= int(math.isfinite(value) and all(other == value for other in values))

    def wrong_group_count(point, num_groups):
        return [1.0] * (num_groups + (1 if rank == last_rank else 0))

    source_agreed = agreed(caught(lambda: make_problem(
        [VolumetricSource(block_ids=[0], func=VectorSpatialFunction(wrong_group_count))])))

    # A directory of the piece's name keeps the last rank from writing its piece.
    piece = f"rank_local_errors_mesh_{last_rank}.vtu"
    if rank == 0:
        os.makedirs(piece, exist_ok=True)
    comm.Barrier()
    pvtu_agreed = agreed(caught(lambda: grid.ExportToPVTU("rank_local_errors_mesh")))
    comm.Barrier()

    if rank == 0:
        print(f"VOLUME_FUNCTION_ERRORS_AGREED {volume_agreed}")
        print(f"SOURCE_GROUP_COUNT_ERROR_AGREED {source_agreed}")
        print(f"PVTU_ERROR_AGREED {pvtu_agreed}")
