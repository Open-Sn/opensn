# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check a vacuum crossing coincident with a reflection of a volumetric ray.

Unit emission fills [0, 1] x [-1, 0] x [0, 1] in a void. Three mirrors unfold it
to [-1, 1]^3. The 2 x 4 rule gives the eight body diagonals s/sqrt(3), s_i = +/-1.
For an outgoing direction the distance back through the unfolded cube from x is
sqrt(3) min_i(1 + s_i x_i). On each vacuum face the two triangles are split along
the line where the two tangential coordinates have equal magnitude, so each
direction's outflow integrand is affine on each triangle. The surface integral
is exact and the total leakage must equal the unit production.

Some rays reach the edge of a vacuum face exactly at a mirror. Missing this
crossing in both pieces of a folded ray incorrectly extends its emission path.
"""

import importlib
import os
import sys

from mpi4py import MPI

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import FromFileMeshGenerator
from pyopensn.solver import UncollidedProblem, UncollidedSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
utils = importlib.import_module("uncollided_unstructured_utils")

if __name__ == "__main__":
    grid = FromFileMeshGenerator(filename=utils.mesh_path("uncollided_octant.msh")).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(1)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=0.0, c=0.0)
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=[{"block_ids": [1], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[1], group_strength=[1.0])],
        boundary_conditions=[
            {"name": name, "type": "reflecting"} for name in ("xmin", "ymax", "zmin")
        ],
        method="ray_trace",
        ray_tracer="material_hull",
        volumetric_source_directions=[2, 4, 2, 4],
    )
    file_name = "uncollided_volumetric_corner.h5"
    solver = UncollidedSolver(problem=problem, file_name=file_name)
    solver.Initialize()
    solver.Execute()
    if MPI.COMM_WORLD.rank == 0:
        utils.remove_file(file_name)
