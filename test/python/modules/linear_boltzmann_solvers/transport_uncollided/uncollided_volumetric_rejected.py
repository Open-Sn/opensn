#!/usr/bin/env python3
"""Verify that volumetric sources are rejected with method = "sweep", with a logical volume, and
with a start or end time, and that their angular quadrature is limited."""

import importlib
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator
from pyopensn.solver import UncollidedProblem
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
extruded_mesh = importlib.import_module("uncollided_unstructured_utils").extruded_mesh


if __name__ == "__main__":
    if size != 1:
        sys.exit(f"Expected one process, got {size}.")

    grid = extruded_mesh(
        ExtruderMeshGenerator, FromFileMeshGenerator, "triangle_mesh2x2.obj", num_layers=4
    )
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.0)

    def rejected_with(message, **options):
        try:
            UncollidedProblem(
                mesh=grid,
                num_groups=1,
                groupsets=[{"groups_from_to": [0, 0]}],
                xs_map=[{"block_ids": [0], "xs": xs}],
                **options,
            )
        except Exception as error:
            return message in str(error)
        return False

    # The sweep starts from a point; a volumetric source needs every cell ray traced.
    rejected = rejected_with(
        "volumetric sources require method",
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        method="sweep",
        ray_tracer="cell_walk",
    )
    # The emission must change only across hull triangles, so blocks only.
    rejected = rejected and rejected_with(
        "must be given by block_ids and group_strength only",
        volumetric_sources=[
            VolumetricSource(
                block_ids=[0],
                logical_volume=RPPLogicalVolume(infx=True, infy=True, infz=True),
                group_strength=[1.0],
            )
        ],
        method="ray_trace",
        ray_tracer="material_hull",
    )

    # Generation is steady, so a source that is on only part of the time is rejected.
    for window in ({"start_time": 1.0}, {"end_time": 2.0}):
        rejected = rejected and rejected_with(
            "without a logical volume, a function, or a start or end time",
            volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0], **window)],
            method="ray_trace",
            ray_tracer="material_hull",
        )

    # The polar quadrature is capped at 1024 points, near and far, for the cost of its roots.
    for directions in ([1025, 64, 16, 32], [32, 64, 1025, 32], [32, 64, 16]):
        rejected = rejected and rejected_with(
            "with polar numbers between 1 and 1024",
            volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
            method="ray_trace",
            ray_tracer="material_hull",
            volumetric_source_directions=directions,
        )

    if rank == 0:
        print(f"UncollidedVolumetricSourceRejected={int(rejected)}")
        sys.stdout.flush()

    if not rejected:
        raise RuntimeError("Uncollided generation accepted an unsupported volumetric source")
