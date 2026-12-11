#!/usr/bin/env python3
"""Uncollided flux in a non-convex domain with vacuum boundaries, ray tracing every cell.

The domain is an L-shaped prism: the square [0, 4] x [0, 4] without its corner [2, 4] x [2, 4],
extruded over z in [0, 2], of 0.5 cm hexahedra, filled with a pure absorber. A point source in
the upper arm sees part of the right arm only through the missing corner. The path from a
quadrature point there to the source leaves the mesh through a vacuum boundary, so the source
contributes no uncollided flux at that point. Both ray tracers give zero flux there, count such
paths, and warn with their number, summed over the ranks. Elsewhere the flux is the point
kernel. tests.json runs the material-hull tracer on 4 ranks, the fewest on which more than one
rank traces such paths.

The argument ray_tracer selects "material_hull" (the default) or "cell_walk". The material-hull
tracer runs on any number of ranks, the cell walk on one. With boundary_source=True the source
lies on the vacuum face x = 2 of the upper arm, which faces the missing corner. Every point of
the right arm then reaches the source from outside the mesh, through the missing corner, and has
zero flux, while the points with x < 2 reach it from inside and have the point kernel. With
reflecting=True, on one rank, the plane z = 0 is reflecting. The path to the image source of a
hidden point then leaves the mesh too, which is an error for both tracers; the script prints
whether the error was raised. With reentrant_reflecting=True the face x = 2 of the upper arm,
which faces the missing corner, is reflecting. It is planar, but the right arm lies beyond its
plane, so it is not a symmetry plane, and the problem rejects it on any number of ranks. The same
option checks that a symmetry plane far from the origin is accepted: the top of a triangular
prism mesh extruded to z = 1000000000.0000007, where the centroid of a triangular face rounds
1.2e-7 below the plane of its vertices, more than the tolerance of the check, and that a point
source given exactly on that plane is taken as on it, not as 1.2e-7 off it. It also checks that
a reflecting boundary covering only part of its plane, the rest being vacuum, is rejected.

Prints:
  NonConvexHiddenMaxFlux: the largest scalar flux at points of cells that the source cannot see
    at all, which must be exactly zero.
  NonConvexVisibleMaxRelativeError: the largest relative error against the point kernel at
    points of cells that the source sees entirely.
  NonConvexFluxSum: the sum of the scalar flux at all the sample points. The flux of a cell does
    not depend on the partition or, to round-off, on the tracer.
  NonConvexImagePathRejected (reflecting=True only): 1 if generation failed with the error for a
    path to an image source that leaves the mesh.
  NonConvexReentrantPlaneRejected (reentrant_reflecting=True only): 1 if the problem was
    rejected because the mesh extends beyond the reflecting plane.
  FarReflectingPlaneAccepted (reentrant_reflecting=True only): 1 if the problem with the
    reflecting top far from the origin, and a point source on it, was accepted.
  NonConvexPartialPlaneRejected (reentrant_reflecting=True only): 1 if the problem was rejected
    because its reflecting boundary, the part x < 1 of the bottom, shares the plane z = 0 with
    the vacuum faces of the rest of the bottom.
"""

import importlib
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.math import Vector3
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator
from pyopensn.solver import UncollidedProblem, UncollidedSolver
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
uncollided_utils = importlib.import_module("uncollided_unstructured_utils")
extruded_mesh = uncollided_utils.extruded_mesh
point_value = uncollided_utils.point_value
relative_error = uncollided_utils.relative_error
uncollided_3d = uncollided_utils.uncollided_3d

# Optional arguments.
if "ray_tracer" not in globals():
    ray_tracer = "material_hull"
if "reflecting" not in globals():
    reflecting = False
if "boundary_source" not in globals():
    boundary_source = False
if "reentrant_reflecting" not in globals():
    reentrant_reflecting = False


if __name__ == "__main__":
    # The cell walk with method="ray_trace" runs on one rank. A path to an image source that
    # leaves the mesh stops generation on the rank that traces it, so that case runs on one rank.
    if (ray_tracer == "cell_walk" or reflecting) and size != 1:
        raise RuntimeError(f"Expected one process, got {size}.")

    grid = extruded_mesh(
        ExtruderMeshGenerator, FromFileMeshGenerator, "l_shaped_quads.obj", num_layers=4
    )
    grid.SetUniformBlockID(0)
    grid.SetUniformBoundaryID("vacuum")
    boundary_conditions = []
    if reflecting:
        bottom = RPPLogicalVolume(infx=True, infy=True, zmin=-0.01, zmax=0.01)
        grid.SetBoundaryIDFromLogicalVolume(bottom, "zmin", True)
        boundary_conditions = [{"name": "zmin", "type": "reflecting"}]
    if reentrant_reflecting:
        # The faces x = 2 of the upper arm, for 2 < y < 4. The faces y = 2 of the right arm have
        # their centroids at x > 2.25, outside this volume.
        reentrant = RPPLogicalVolume(xmin=1.99, xmax=2.01, ymin=2.0, ymax=4.0, infz=True)
        grid.SetBoundaryIDFromLogicalVolume(reentrant, "reentrant", True)
        boundary_conditions = [{"name": "reentrant", "type": "reflecting"}]

    sigma_t = 0.5
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)

    # The source is in the upper arm. A point (x, y) of the right arm is hidden when it lies
    # above the line through the source and the corner (2, 2) of the missing square.
    source = (0.73, 3.41, 1.13)
    # Points of cells that are entirely hidden from the source.
    hidden_points = [(3.75, 1.25, 0.6), (3.6, 1.8, 1.7), (3.25, 1.6, 0.3), (3.9, 0.7, 1.2)]
    # Points of cells that the source sees entirely.
    visible_points = [(1.1, 0.9, 0.5), (2.6, 0.3, 1.4), (0.4, 3.8, 1.9), (1.7, 2.2, 0.2)]
    if boundary_source:
        # On the face x = 2 of the upper arm, inside one of its faces. The path from a point with
        # x > 2 keeps x > 2 up to the source, so it ends in the missing corner.
        source = (2.0, 3.37, 1.13)
        hidden_points = [(3.75, 1.25, 0.6), (2.6, 0.3, 1.4), (2.1, 1.9, 1.1), (3.9, 0.7, 1.2)]
        visible_points = [(1.1, 0.9, 0.5), (0.4, 3.8, 1.9), (1.7, 2.2, 0.2), (0.3, 0.4, 1.6)]

    variant = "_boundary" if boundary_source else ""
    file_name = f"uncollided_non_convex_vacuum{variant}_{ray_tracer}_np{size}.h5"
    if rank == 0 and os.path.exists(file_name):
        os.remove(file_name)
    if reentrant_reflecting:
        rejected = False
        partial_rejected = False
        try:
            UncollidedProblem(
                mesh=grid,
                num_groups=1,
                groupsets=[{"groups_from_to": [0, 0]}],
                xs_map=[{"block_ids": [0], "xs": xs}],
                point_sources=[PointSource(location=list(source), strength=[1.0])],
                boundary_conditions=boundary_conditions,
                scattering_order=0,
                method="ray_trace",
                ray_tracer=ray_tracer,
            )
        except Exception as error:
            rejected = 'reflecting boundary "reentrant" is not a symmetry plane' in str(error)

        # The part x < 1 of the bottom z = 0, reflecting, while the rest of the bottom is vacuum.
        half_bottom = RPPLogicalVolume(xmin=-0.01, xmax=1.0, infy=True, zmin=-0.01, zmax=0.01)
        grid.SetBoundaryIDFromLogicalVolume(half_bottom, "half_bottom", True)
        try:
            UncollidedProblem(
                mesh=grid,
                num_groups=1,
                groupsets=[{"groups_from_to": [0, 0]}],
                xs_map=[{"block_ids": [0], "xs": xs}],
                point_sources=[PointSource(location=list(source), strength=[1.0])],
                boundary_conditions=[{"name": "half_bottom", "type": "reflecting"}],
                scattering_order=0,
                method="ray_trace",
                ray_tracer=ray_tracer,
            )
        except Exception as error:
            partial_rejected = 'reflecting boundary "half_bottom" does not cover its plane' in str(
                error
            )

        top_z = 1000000000.0000007
        far_grid = extruded_mesh(
            ExtruderMeshGenerator,
            FromFileMeshGenerator,
            "triangle_mesh2x2.obj",
            height=top_z,
            num_layers=1,
        )
        far_grid.SetUniformBlockID(0)
        far_grid.SetUniformBoundaryID("vacuum")
        top = RPPLogicalVolume(infx=True, infy=True, zmin=top_z - 0.5, zmax=top_z + 0.5)
        far_grid.SetBoundaryIDFromLogicalVolume(top, "top", True)
        accepted = True
        try:
            UncollidedProblem(
                mesh=far_grid,
                num_groups=1,
                groupsets=[{"groups_from_to": [0, 0]}],
                xs_map=[{"block_ids": [0], "xs": xs}],
                point_sources=[
                    PointSource(location=[0.1234, 0.2718, 0.5e9], strength=[1.0]),
                    PointSource(location=[0.1234, 0.2718, top_z], strength=[1.0]),
                ],
                boundary_conditions=[{"name": "top", "type": "reflecting"}],
                scattering_order=0,
                method="ray_trace",
                ray_tracer=ray_tracer,
            )
        except Exception as error:
            accepted = False
            if rank == 0:
                print(f"Far reflecting plane rejected: {error}")

        if rank == 0:
            print(f"NonConvexReentrantPlaneRejected={int(rejected)}")
            print(f"FarReflectingPlaneAccepted={int(accepted)}")
            print(f"NonConvexPartialPlaneRejected={int(partial_rejected)}")
            sys.stdout.flush()
        if not rejected:
            raise RuntimeError("A reflecting boundary that the mesh extends beyond was accepted.")
        if not accepted:
            raise RuntimeError("A symmetry plane far from the origin was rejected.")
        if not partial_rejected:
            raise RuntimeError("A reflecting boundary sharing its plane with another was accepted.")
    else:
        problem = UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            point_sources=[PointSource(location=list(source), strength=[1.0])],
            boundary_conditions=boundary_conditions,
            exact_near_source_leakage=True,
            scattering_order=0,
            method="ray_trace",
            ray_tracer=ray_tracer,
        )
        solver = UncollidedSolver(problem=problem, file_name=file_name)
        solver.Initialize()

        if reflecting:
            rejected = False
            try:
                solver.Execute()
            except Exception as error:
                rejected = "leaves the mesh" in str(error) or "left the mesh" in str(error)
            if rank == 0:
                print(f"NonConvexImagePathRejected={int(rejected)}")
                sys.stdout.flush()
                if os.path.exists(file_name):
                    os.remove(file_name)
            if not rejected:
                raise RuntimeError("A path to an image source that leaves the mesh was accepted.")
        else:
            solver.Execute()

            scalar_flux = problem.GetScalarFluxFieldFunction()[0]
            hidden_max = 0.0
            visible_max_error = 0.0
            flux_sum = 0.0
            for point in hidden_points:
                value = point_value(scalar_flux, point, FieldFunctionInterpolationPoint, Vector3)
                hidden_max = max(hidden_max, abs(value))
                flux_sum += value
            for point in visible_points:
                value = point_value(scalar_flux, point, FieldFunctionInterpolationPoint, Vector3)
                exact = uncollided_3d(1.0, sigma_t, source, point)
                visible_max_error = max(visible_max_error, relative_error(value, exact))
                flux_sum += value

            if rank == 0:
                print(f"NonConvexHiddenMaxFlux={hidden_max:.8e}")
                print(f"NonConvexVisibleMaxRelativeError={visible_max_error:.8e}")
                print(f"NonConvexFluxSum={flux_sum:.14e}")
                sys.stdout.flush()
                if os.path.exists(file_name):
                    os.remove(file_name)

            if hidden_max != 0.0:
                raise RuntimeError(f"Hidden cells have a nonzero flux: {hidden_max}")
            if visible_max_error > 0.1:
                raise RuntimeError(f"Scalar-flux error is too large: {visible_max_error}")
