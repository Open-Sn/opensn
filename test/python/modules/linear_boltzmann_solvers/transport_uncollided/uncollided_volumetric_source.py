#!/usr/bin/env python3
"""Verify a volumetric uncollided source against its exact flux.

The unit cube [0, 1]^3 (block 1) emits 1 /cm^3/s in the octant [0, 3]^3 of a homogeneous absorber
(sigma_t = 0.5 /cm in blocks 0 and 1), with reflecting planes x = 0, y = 0, z = 0 and vacuum
elsewhere. Unfolded, the source is the cube [-1, 1]^3, and in this convex domain the flux is that
of an infinite medium: phi(r) = int_cube exp(-sigma |r - r'|) / (4 pi |r - r'|^2) dV', whose values
at the four points below were computed independently (pyramid quadrature with the point as
apex, converged to 1e-11). Two points are inside the source. The flux is computed cell by cell, so
it does not depend on the partitioning.

The problem is executed again with the source block listed twice, which must not change the flux.
It is then executed again with a point source added and the volumetric source removed:
its flux must be that of a new problem with the point source alone, with nothing left of the
volumetric source.
"""

import importlib
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.fieldfunc import (
        FieldFunctionInterpolationPoint,
        FieldFunctionInterpolationVolume,
    )
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.math import Vector3
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource, VolumetricSource
    from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
uncollided_utils = importlib.import_module("uncollided_unstructured_utils")
point_value = uncollided_utils.point_value
remove_file = uncollided_utils.remove_file
volume_integral = uncollided_utils.volume_integral

REFERENCE = [
    ((0.3, 0.4, 0.2), 8.5214700224e-01),
    ((0.85, 0.6, 0.35), 6.2293637195e-01),
    ((1.6, 0.6, 0.35), 1.0955507590e-01),
    ((2.6, 2.3, 2.45), 4.6946791471e-03),
]

if __name__ == "__main__":
    nodes = [0.5 * i for i in range(7)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=0.0, xmax=1.0, ymin=0.0, ymax=1.0, zmin=0.0, zmax=1.0), 1, True
    )
    grid.SetOrthogonalBoundaries()

    xs_map = []
    for block_id in (0, 1):
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=0.5, c=0.0)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    file_name = f"uncollided_volumetric_source_np{size}.h5"
    remove_file(file_name)
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        volumetric_sources=[VolumetricSource(block_ids=[1], group_strength=[1.0])],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
            {"name": "zmin", "type": "reflecting"},
        ],
        method="ray_trace",
        ray_tracer="material_hull",
        # Fewer directions than the default keep the test short.
        volumetric_source_directions=[12, 24, 8, 16],
        scattering_order=1,
    )
    solver = UncollidedSolver(problem=problem, file_name=file_name)
    solver.Initialize()
    solver.Execute()

    scalar_flux = problem.GetScalarFluxFieldFunction()[0]
    max_error = 0.0
    for point, reference in REFERENCE:
        value = point_value(scalar_flux, point, FieldFunctionInterpolationPoint, Vector3)
        max_error = max(max_error, abs(value / reference - 1.0))
    whole = RPPLogicalVolume(infx=True, infy=True, infz=True)
    flux_sum = volume_integral(scalar_flux, whole, FieldFunctionInterpolationVolume)

    # A block listed twice is one block of the source: the flux is the same.
    problem.SetVolumetricSources(
        clear_volumetric_sources=True,
        volumetric_sources=[VolumetricSource(block_ids=[1, 1], group_strength=[1.0])],
    )
    solver.Execute()
    repeated_sum = volume_integral(
        problem.GetScalarFluxFieldFunction()[0], whole, FieldFunctionInterpolationVolume
    )

    # Replace the volumetric source by a point source inside a cell and execute again.
    point_location = [2.2, 1.3, 0.7]
    problem.SetPointSources(point_sources=[PointSource(location=point_location, strength=[1.0])])
    problem.SetVolumetricSources(clear_volumetric_sources=True)
    solver.Execute()
    replaced_sum = volume_integral(
        problem.GetScalarFluxFieldFunction()[0], whole, FieldFunctionInterpolationVolume
    )

    point_only = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        point_sources=[PointSource(location=point_location, strength=[1.0])],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
            {"name": "zmin", "type": "reflecting"},
        ],
        method="ray_trace",
        ray_tracer="material_hull",
        scattering_order=1,
    )
    point_file_name = f"uncollided_volumetric_source_point_np{size}.h5"
    remove_file(point_file_name)
    point_solver = UncollidedSolver(problem=point_only, file_name=point_file_name)
    point_solver.Initialize()
    point_solver.Execute()
    point_sum = volume_integral(
        point_only.GetScalarFluxFieldFunction()[0], whole, FieldFunctionInterpolationVolume
    )

    if rank == 0:
        print(f"VolumetricSourceMaxRelativeError={max_error:.9f}")
        print(f"VolumetricSourceFluxSum={flux_sum:.15e}")
        print(f"VolumetricSourceRemovedMatchesPointSource={int(replaced_sum == point_sum)}")
        print(f"VolumetricSourceRepeatedBlockMatches={int(repeated_sum == flux_sum)}")
        sys.stdout.flush()
    remove_file(file_name)
    remove_file(point_file_name)
