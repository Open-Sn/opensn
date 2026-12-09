#!/usr/bin/env python3
"""Verify the out-flow of a volumetric source whose rays fold back to their start face.

A uniform source fills the box [0, 1]^3 (domain="half") with a reflecting plane x = 0 and vacuum
elsewhere. Its mirror image is the box [-1, 1] x [0, 1]^2 with vacuum everywhere (domain="full"),
whose out-flow is twice that of the half box by symmetry. The rays that compute the out-flow of
the half box start on its vacuum faces; those from the face x = 1 that head nearly along -x fold
at x = 0 and come back to the face they started from, where they must leave the domain. With one
cell per half, they come back to the triangle they started on. The two entries of tests.json
check the out-flow of the balance table: the gold of the half box is half that of the full box.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import VolumetricSource
    from pyopensn.xs import MultiGroupXS

if "domain" not in globals():
    domain = "half"

if __name__ == "__main__":
    x_nodes = [0.0, 1.0] if domain == "half" else [-1.0, 0.0, 1.0]
    grid = OrthogonalMeshGenerator(node_sets=[x_nodes, [0.0, 1.0], [0.0, 1.0]]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetOrthogonalBoundaries()

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=0.5, c=0.0)

    boundary_conditions = [{"name": "xmin", "type": "reflecting"}] if domain == "half" else []
    file_name = f"uncollided_volumetric_folded_outflow_{domain}.h5"
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        boundary_conditions=boundary_conditions,
        method="ray_trace",
        ray_tracer="material_hull",
        volumetric_source_directions=[12, 24, 8, 16],
    )
    solver = UncollidedSolver(problem=problem, file_name=file_name)
    solver.Initialize()
    solver.Execute()
    if rank == 0 and os.path.exists(file_name):
        os.remove(file_name)
