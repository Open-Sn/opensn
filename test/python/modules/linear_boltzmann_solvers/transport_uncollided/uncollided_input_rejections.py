#!/usr/bin/env python3
"""Verify common uncollided input-validation failures."""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import UncollidedProblem, UncollidedSolver
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    if size != 1:
        sys.exit(f"Expected one process, got {size}.")

    grid = OrthogonalMeshGenerator(node_sets=[[-1.0, 0.0, 1.0]] * 3).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.0)

    whole_domain = RPPLogicalVolume(
        xmin=-1.01,
        xmax=1.01,
        ymin=-1.01,
        ymax=1.01,
        infz=True,
    )

    missing_point_source_rejected = False
    try:
        UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[whole_domain],
        )
    except Exception as error:
        missing_point_source_rejected = (
            "at least one point source or volumetric source is required" in str(error)
        )

    near_source_mismatch_rejected = False
    try:
        UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            point_sources=[PointSource(location=[0.25, -0.2, 0.3], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[],
        )
    except Exception as error:
        near_source_mismatch_rejected = (
            "number of near-source logical volumes must match the number of point sources"
            in str(error)
        )

    face_or_vertex_source_rejected = False
    try:
        UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            point_sources=[PointSource(location=[0.0, 0.25, 0.3], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[whole_domain],
        )
    except Exception as error:
        face_or_vertex_source_rejected = (
            "not currently supported for uncollided generation" in str(error)
        )

    # A source on the internal face x = 0, 5e-7 above the boundary z = -1: the boundary face is
    # within the tolerance of the point-in-face test but the source is inside the domain, where
    # sources shared by several cells are not supported.
    near_boundary_shared_rejected = False
    try:
        UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            point_sources=[PointSource(location=[0.0, 0.25, -1.0 + 5.0e-7], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[whole_domain],
        )
    except Exception as error:
        near_boundary_shared_rejected = (
            "not currently supported for uncollided generation" in str(error)
        )

    # Generation is steady and traces the group strengths of a point source, so a source given by
    # a strength function, or on only part of the time, is rejected.
    steady_message = "must be given by strength only, without a strength_function"
    strength_function_rejected = False
    try:
        UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            point_sources=[
                PointSource(location=[0.25, -0.2, 0.3], strength_function=lambda group, time: 1.0)
            ],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[whole_domain],
        )
    except Exception as error:
        strength_function_rejected = steady_message in str(error)

    time_window_rejected = True
    for window in ({"start_time": 1.0}, {"end_time": 2.0}):
        rejected = False
        try:
            UncollidedProblem(
                mesh=grid,
                num_groups=1,
                groupsets=[{"groups_from_to": [0, 0]}],
                xs_map=[{"block_ids": [0], "xs": xs}],
                point_sources=[PointSource(location=[0.25, -0.2, 0.3], strength=[1.0], **window)],
                method="sweep",
                ray_tracer="cell_walk",
                near_source=[whole_domain],
            )
        except Exception as error:
            rejected = steady_message in str(error)
        time_window_rejected = time_window_rejected and rejected

    two_dimensional_rejected = False
    planar_grid = OrthogonalMeshGenerator(node_sets=[[-1.0, 0.0, 1.0]] * 2).Execute()
    planar_grid.SetUniformBlockID(0)
    try:
        UncollidedProblem(
            mesh=planar_grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            point_sources=[PointSource(location=[0.25, -0.2, 0.0], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[whole_domain],
        )
    except Exception as error:
        two_dimensional_rejected = "only three-dimensional meshes are supported" in str(error)

    # A source on the boundary may be shared by several cells, but the material-hull ray tracer
    # needs one material at the source. This source is on the boundary face x = -1, on the edge
    # between a cell of block 0 and a cell of block 1.
    two_block_grid = OrthogonalMeshGenerator(node_sets=[[-1.0, 0.0, 1.0]] * 3).Execute()
    two_block_grid.SetUniformBlockID(0)
    two_block_grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, ymin=0.0, ymax=2.0, infz=True), 1, True
    )
    hull_interface_source_rejected = False
    try:
        problem = UncollidedProblem(
            mesh=two_block_grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0, 1], "xs": xs}],
            point_sources=[PointSource(location=[-1.0, 0.0, 0.3], strength=[1.0])],
            method="ray_trace",
            ray_tracer="material_hull",
        )
        solver = UncollidedSolver(problem=problem, file_name="uncollided_input_rejections.h5")
        solver.Initialize()
        solver.Execute()
    except Exception as error:
        hull_interface_source_rejected = "interface between two materials" in str(error)

    # The bulk sweep takes the corrected leakage of the near-source cells as its inflow, so the
    # conservation correction can be turned off only when every cell is ray traced.
    uncorrected_sweep_rejected = False
    try:
        UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            point_sources=[PointSource(location=[0.25, -0.2, 0.3], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[whole_domain],
            conservation_correction=False,
        )
    except Exception as error:
        uncorrected_sweep_rejected = (
            'conservation_correction = false requires method = "ray_trace"' in str(error)
        )

    if rank == 0:
        print(f"UncollidedUncorrectedSweepRejected={int(uncorrected_sweep_rejected)}")
        print(f"UncollidedHullInterfaceSourceRejected={int(hull_interface_source_rejected)}")
        print(f"UncollidedMissingPointSourceRejected={int(missing_point_source_rejected)}")
        print(f"UncollidedNearSourceMismatchRejected={int(near_source_mismatch_rejected)}")
        print(f"UncollidedFaceOrVertexSourceRejected={int(face_or_vertex_source_rejected)}")
        print(f"UncollidedNearBoundarySharedSourceRejected={int(near_boundary_shared_rejected)}")
        print(f"UncollidedTwoDimensionalMeshRejected={int(two_dimensional_rejected)}")
        print(f"UncollidedStrengthFunctionSourceRejected={int(strength_function_rejected)}")
        print(f"UncollidedTimeWindowSourceRejected={int(time_window_rejected)}")
        sys.stdout.flush()

    if not uncorrected_sweep_rejected:
        raise RuntimeError(
            "Uncollided generation accepted conservation_correction=False with a bulk sweep."
        )
    if not missing_point_source_rejected:
        raise RuntimeError("Uncollided generation accepted an input with no point source.")
    if not near_source_mismatch_rejected:
        raise RuntimeError("Uncollided generation accepted a near-source count mismatch.")
    if not face_or_vertex_source_rejected:
        raise RuntimeError(
            "Uncollided generation accepted a point source on a face, edge, or vertex."
        )
    if not hull_interface_source_rejected:
        raise RuntimeError(
            "The material-hull ray tracer accepted a point source on a material interface."
        )
    if not near_boundary_shared_rejected:
        raise RuntimeError(
            "Uncollided generation accepted a point source shared by cells inside the domain."
        )
    if not two_dimensional_rejected:
        raise RuntimeError("Uncollided generation accepted a two-dimensional mesh.")
    if not strength_function_rejected:
        raise RuntimeError(
            "Uncollided generation accepted a point source with a strength function."
        )
    if not time_window_rejected:
        raise RuntimeError(
            "Uncollided generation accepted a point source with a start or end time."
        )
