#!/usr/bin/env python3
"""Verify uncollided-file compatibility checks, including a later adjoint switch.

Also checks that generation rejects a diagnostics file that is the flux file, under the same
name or under another spelling of its path, before it writes either file.
"""

import importlib
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator
    from pyopensn.solver import DiscreteOrdinatesProblem, UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
uncollided_utils = importlib.import_module("uncollided_unstructured_utils")
extruded_mesh = uncollided_utils.extruded_mesh
remove_file = uncollided_utils.remove_file


def make_uncollided_file(grid, xs, scattering_order, file_name, diagnostics_file=""):
    whole_domain = RPPLogicalVolume(
        xmin=-1.01,
        xmax=1.01,
        ymin=-1.01,
        ymax=1.01,
        infz=True,
    )
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        point_sources=[PointSource(location=[0.13, -0.22, 1.05], strength=[1.0])],
        near_source=[whole_domain],
        scattering_order=scattering_order,
    )
    solver = UncollidedSolver(
        problem=problem, file_name=file_name, diagnostics_file=diagnostics_file
    )
    solver.Initialize()
    solver.Execute()


def make_collided_problem(grid, xs, scattering_order, file_name):
    quadrature = GLCProductQuadrature3DXYZ(
        n_polar=4,
        n_azimuthal=12,
        scattering_order=scattering_order,
    )
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": [0, 0],
                "angular_quadrature": quadrature,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        uncollided_flux=file_name,
    )


if __name__ == "__main__":
    if size != 1:
        sys.exit(f"Expected one process, got {size}.")

    grid = extruded_mesh(
        ExtruderMeshGenerator, FromFileMeshGenerator, "triangle_mesh2x2.obj", num_layers=4
    )
    grid.SetUniformBlockID(0)

    xs_reference = MultiGroupXS()
    xs_reference.CreateSimpleOneGroup(sigma_t=0.7, c=0.0)

    xs_mismatch = MultiGroupXS()
    xs_mismatch.CreateSimpleOneGroup(sigma_t=0.9, c=0.0)

    moment_file = "uncollided_file_reject_moment.h5"
    xs_file = "uncollided_file_reject_xs.h5"

    remove_file(moment_file)
    remove_file(xs_file)
    make_uncollided_file(grid, xs_reference, 0, moment_file)
    make_uncollided_file(grid, xs_reference, 0, xs_file)

    moment_order_rejected = False
    try:
        make_collided_problem(grid, xs_reference, 1, moment_file)
    except Exception as error:
        moment_order_rejected = (
            "moment order is lower than the collided scattering order" in str(error)
        )

    xs_mismatch_rejected = False
    try:
        make_collided_problem(grid, xs_mismatch, 0, xs_file)
    except Exception as error:
        xs_mismatch_rejected = "total cross-section mismatch" in str(error)

    # The file holds a forward uncollided flux, so a problem that loaded it must not be switchable
    # to adjoint mode.
    adjoint_switch_rejected = False
    problem = make_collided_problem(grid, xs_reference, 0, moment_file)
    try:
        problem.SetAdjoint(True)
    except Exception as error:
        adjoint_switch_rejected = (
            "transport mode cannot be changed after loading an uncollided flux file" in str(error)
        )

    remove_file(moment_file)
    remove_file(xs_file)

    # A diagnostics file that is the flux file, under the same name and under another spelling.
    same_file = "uncollided_file_reject_same.h5"
    same_file_rejected = False
    aliased_file_rejected = False
    for diagnostics_file in (same_file, os.path.join(".", "", same_file)):
        rejected = False
        try:
            make_uncollided_file(grid, xs_reference, 0, same_file, diagnostics_file)
        except Exception as error:
            rejected = "is the uncollided flux file" in str(error) and not os.path.exists(same_file)
        if diagnostics_file == same_file:
            same_file_rejected = rejected
        else:
            aliased_file_rejected = rejected
        remove_file(same_file)

    if rank == 0:
        print(f"UncollidedMomentOrderRejected={int(moment_order_rejected)}")
        print(f"UncollidedXSMismatchRejected={int(xs_mismatch_rejected)}")
        print(f"UncollidedAdjointSwitchRejected={int(adjoint_switch_rejected)}")
        print(f"UncollidedSameOutputFileRejected={int(same_file_rejected)}")
        print(f"UncollidedAliasedOutputFileRejected={int(aliased_file_rejected)}")
        sys.stdout.flush()

    if not moment_order_rejected:
        raise RuntimeError("Uncollided file with insufficient moment order was accepted.")
    if not xs_mismatch_rejected:
        raise RuntimeError("Uncollided file with mismatched total cross section was accepted.")
    if not (same_file_rejected and aliased_file_rejected):
        raise RuntimeError("A diagnostics file that is the flux file was accepted.")
    if not adjoint_switch_rejected:
        raise RuntimeError("Adjoint switch on a problem with an uncollided file was accepted.")
