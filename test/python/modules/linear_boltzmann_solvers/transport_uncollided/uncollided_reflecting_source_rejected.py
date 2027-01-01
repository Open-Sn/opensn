#!/usr/bin/env python3
"""Verify that reflecting uncollided setups reject face- and vertex-aligned sources inside the
domain, accept a source on a reflecting boundary, and reject a source within 1e-6 of a
reflecting boundary but not on it, where the mesh would place it on the boundary face while its
image would still be traced. The same holds for a mesh far from the origin, at x = 1e6: the
on-plane tolerance scales with the faces of the plane, not with its distance from the origin."""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import UncollidedProblem
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    if size != 1:
        sys.exit(f"Expected one process, got {size}.")

    grid = OrthogonalMeshGenerator(node_sets=[[-1.0, 0.0, 1.0]] * 3).Execute()
    grid.SetUniformBlockID(0)
    grid.SetOrthogonalBoundaries()

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.0)

    whole_domain = RPPLogicalVolume(
        xmin=-1.01,
        xmax=1.01,
        ymin=-1.01,
        ymax=1.01,
        infz=True,
    )

    rejected = False
    try:
        UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            boundary_conditions=[{"name": "xmin", "type": "reflecting"}],
            point_sources=[PointSource(location=[0.0, 0.25, 0.3], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[whole_domain],
        )
    except Exception as error:
        rejected = "not currently supported for uncollided generation" in str(error)

    # A source on the reflecting plane itself has one cell and no image across the plane.
    on_plane_accepted = True
    try:
        UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            boundary_conditions=[{"name": "xmin", "type": "reflecting"}],
            point_sources=[PointSource(location=[-1.0, 0.25, 0.3], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[whole_domain],
        )
    except Exception:
        on_plane_accepted = False

    # A source 5e-7 from the reflecting plane is in the band where it is neither on the plane nor
    # clear of the boundary face.
    near_plane_rejected = False
    try:
        UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            boundary_conditions=[{"name": "xmin", "type": "reflecting"}],
            point_sources=[PointSource(location=[-1.0 + 5.0e-7, 0.25, 0.3], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[whole_domain],
        )
    except Exception as error:
        near_plane_rejected = "from the reflecting boundary" in str(error)

    # The same two sources with the mesh moved to x = 1e6.
    far = 1.0e6
    far_grid = OrthogonalMeshGenerator(
        node_sets=[[far, far + 1.0, far + 2.0], [-1.0, 0.0, 1.0], [-1.0, 0.0, 1.0]]
    ).Execute()
    far_grid.SetUniformBlockID(0)
    far_grid.SetOrthogonalBoundaries()
    far_domain = RPPLogicalVolume(
        xmin=far - 0.01, xmax=far + 2.01, ymin=-1.01, ymax=1.01, infz=True
    )

    def far_problem(x):
        return UncollidedProblem(
            mesh=far_grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            boundary_conditions=[{"name": "xmin", "type": "reflecting"}],
            point_sources=[PointSource(location=[x, 0.25, 0.3], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[far_domain],
        )

    far_on_plane_accepted = True
    try:
        far_problem(far)
    except Exception:
        far_on_plane_accepted = False
    far_near_plane_rejected = False
    try:
        far_problem(far + 5.0e-7)
    except Exception as error:
        far_near_plane_rejected = "from the reflecting boundary" in str(error)

    if rank == 0:
        print(f"UncollidedReflectingFaceOrVertexSourceRejected={int(rejected)}")
        print(f"UncollidedReflectingPlaneSourceAccepted={int(on_plane_accepted)}")
        print(f"UncollidedReflectingNearPlaneSourceRejected={int(near_plane_rejected)}")
        print(f"UncollidedReflectingFarPlaneSourceAccepted={int(far_on_plane_accepted)}")
        print(f"UncollidedReflectingFarNearPlaneSourceRejected={int(far_near_plane_rejected)}")
        sys.stdout.flush()

    if not rejected:
        raise RuntimeError(
            "Reflecting uncollided generation accepted a point source on a face, edge, or vertex."
        )
    if not on_plane_accepted:
        raise RuntimeError(
            "Reflecting uncollided generation rejected a point source on a reflecting boundary."
        )
    if not (far_on_plane_accepted and far_near_plane_rejected):
        raise RuntimeError(
            "Far from the origin, a source on a reflecting plane was rejected or a source near it "
            "was accepted."
        )
    if not near_plane_rejected:
        raise RuntimeError(
            "Reflecting uncollided generation accepted a point source within 1e-6 of a reflecting "
            "boundary."
        )
