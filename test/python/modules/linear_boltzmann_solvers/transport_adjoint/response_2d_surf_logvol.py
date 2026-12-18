#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D transport response test for logical-volume surfaces in surface angular-flux export.

The logical-volume surface "det" is the boundary of the cells whose centroids lie inside the box
[5.5, 8.5] x [3.5, 7.5]. It encloses the detector [6, 8] x [4, 7] and excludes the source
[0, 1] x [0, 1], and all exterior boundaries are vacuum, so the response is carried entirely
across the surface:

    QoI = int_S int_4pi (Omega . n) psi(r, Omega) psi^dagger(r, Omega) dOmega dA,

where n points from the source side into the enclosed region. That is the normal of the det_d
tag, written from the outside cells. The det_u tag, written from the inside cells, has the outward
normal, so the response measured along it must equal minus the QoI. For the upwind DFEM
discretization both identities are exact, as for the planar surface in
response_2d_surf.py.

The partition cuts the box at y = 5, so faces of the surface lie on both ranks and their inside or
outside cells are ghost cells on the rank that owns the other side.

The surface "open" comes from the box [5, 11] x [3, 8], which reaches past the exterior boundary
x = 10. The boundary faces of its inside cells have no outside cell, so they are not written and
the export logs a warning: open_u and open_d hold only the faces at x = 5, y = 3 and y = 8. The
omitted part lies on a vacuum boundary in both the forward and adjoint problems, where the forward
flux entering and the adjoint flux leaving are zero, so the response along open_d still equals the
QoI.
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.Get_size()
rank = MPI.COMM_WORLD.Get_rank()
barrier = MPI.COMM_WORLD.Barrier
global_sum = MPI.COMM_WORLD.allreduce
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.response import ResponseEvaluator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    num_procs = 2
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} processors but got {size}.")

    # Create mesh and assign material IDs.
    num_cells = 20
    length = 10.0
    cell_size = length / num_cells
    nodes = [i * cell_size for i in range(num_cells + 1)]
    meshgen = OrthogonalMeshGenerator(
        node_sets=[nodes, nodes],
        partitioner=KBAGraphPartitioner(nx=1, ny=2, nz=1, ycuts=[length / 2.0]),
    )
    grid = meshgen.Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)

    source_volume = RPPLogicalVolume(xmin=0.0, xmax=1.0, ymin=0.0, ymax=1.0, infz=True)
    grid.SetBlockIDFromLogicalVolume(source_volume, 1, True)

    detector_volume = RPPLogicalVolume(xmin=6.0, xmax=8.0, ymin=4.0, ymax=7.0, infz=True)
    grid.SetBlockIDFromLogicalVolume(detector_volume, 2, True)

    box = (5.5, 8.5, 3.5, 7.5)
    box_center = (0.5 * (box[0] + box[1]), 0.5 * (box[2] + box[3]))
    det_volume = RPPLogicalVolume(
        xmin=box[0], xmax=box[1], ymin=box[2], ymax=box[3], infz=True
    )
    # The box edges lie on cell faces, so the surface is the box boundary.
    expected_faces = int(round(2 * ((box[1] - box[0]) + (box[3] - box[2])) / cell_size))

    # A box reaching past the exterior boundary x = length. Only its edges inside the mesh, at
    # x = 5, y = 3 and y = 8, are written; its inside cells' faces on x = length are omitted.
    open_box = (5.0, length + 1.0, 3.0, 8.0)
    open_center = (0.5 * (open_box[0] + length), 0.5 * (open_box[2] + open_box[3]))
    open_volume = RPPLogicalVolume(
        xmin=open_box[0], xmax=open_box[1], ymin=open_box[2], ymax=open_box[3], infz=True
    )
    expected_open_faces = int(
        round(((open_box[3] - open_box[2]) + 2 * (length - open_box[0])) / cell_size)
    )

    # Define cross sections.
    xs_background = MultiGroupXS()
    xs_background.CreateSimpleOneGroup(0.1, 0.9)

    xs_source = MultiGroupXS()
    xs_source.CreateSimpleOneGroup(2.0, 1.0)

    detector_absorption = 0.8
    xs_detector = MultiGroupXS()
    xs_detector.CreateSimpleOneGroup(detector_absorption, 0.0)

    xs_map = [
        {"block_ids": [0], "xs": xs_background},
        {"block_ids": [1], "xs": xs_source},
        {"block_ids": [2], "xs": xs_detector},
    ]
    source_block_id = 1

    quadrature = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=32, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": quadrature,
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 500,
                "gmres_restart_interval": 100,
            },
        ],
        xs_map=xs_map,
        boundary_conditions=[
            {"name": "xmin", "type": "vacuum"},
            {"name": "xmax", "type": "vacuum"},
            {"name": "ymin", "type": "vacuum"},
            {"name": "ymax", "type": "vacuum"},
        ],
        options={"save_angular_flux": True},
    )

    source_strength = 1.0
    source_area = 1.0
    forward_source = VolumetricSource(
        block_ids=[source_block_id], group_strength=[source_strength / source_area]
    )
    problem.SetVolumetricSources(volumetric_sources=[forward_source])

    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    field_functions = problem.GetScalarFluxFieldFunction()
    interpolator = FieldFunctionInterpolationVolume()
    interpolator.SetOperationType("sum")
    interpolator.SetLogicalVolume(detector_volume)
    interpolator.AddFieldFunction(field_functions[0])
    interpolator.Execute()
    forward_qoi = detector_absorption * interpolator.GetValue()

    # Invalid logical-volume surface requests are rejected before any file is created.
    invalid_prefix = "InvalidLogVol_p"
    # Cell centroids lie at odd multiples of 0.25; this box contains none of them.
    no_cells = RPPLogicalVolume(xmin=3.3, xmax=3.4, ymin=3.3, ymax=3.4, infz=True)
    # Every cell is inside, so every face of an inside cell is a boundary face: nothing remains.
    whole_domain = RPPLogicalVolume(xmin=-1.0, xmax=11.0, ymin=-1.0, ymax=11.0, infz=True)
    invalid_logvol_cases = [
        ({"logvol_surfaces": {"empty": no_cells}}, "matches no mesh faces"),
        ({"logvol_surfaces": {"all": whole_domain}}, "matches no mesh faces"),
        (
            {"logvol_surfaces": {"det": det_volume}, "planar_surfaces": {"x": ("x", 5.5)}},
            "shares a face",
        ),
        (
            {"logvol_surfaces": {"det": det_volume, "twin": det_volume}},
            "shares a face",
        ),
        (
            {"boundary_surfaces": ["xmin"], "logvol_surfaces": {"xmin": det_volume}},
            "collides with a requested boundary name",
        ),
        (
            {"planar_surfaces": {"det_u": ("x", 3.0)}, "logvol_surfaces": {"det": det_volume}},
            "collides with a requested surface name",
        ),
        # An empty name would give the bare tags _u and _d.
        ({"logvol_surfaces": {"": det_volume}}, "must not be empty"),
        ({"planar_surfaces": {"": ("x", 3.0)}}, "must not be empty"),
    ]
    if size > 1:
        # Ranks that request different surfaces would reduce the face counts of different
        # surfaces, or, with different numbers of surfaces, enter different collectives.
        invalid_logvol_cases += [
            (
                {"logvol_surfaces": {"det": det_volume}}
                if rank == 0
                else {"logvol_surfaces": {"det": det_volume, "open": open_volume}},
                "same logical-volume surface names",
            ),
            (
                {"logvol_surfaces": {"det": det_volume}}
                if rank == 0
                else {"boundary_surfaces": ["xmin"]},
                "same logical-volume surface names",
            ),
            # The same name with a volume that differs by rank: each rank's box holds only the
            # cells on its own side of the partition at y = 5, so both ranks claim the faces on
            # y = 5 from inside cells, and no rank claims them from outside cells.
            (
                {
                    "logvol_surfaces": {
                        "split": RPPLogicalVolume(
                            xmin=2.0,
                            xmax=8.0,
                            ymin=2.0 if rank == 0 else 5.0,
                            ymax=5.0 if rank == 0 else 8.0,
                            infz=True,
                        )
                    }
                },
                "the ranks classify the cells at their partition boundaries differently",
            ),
        ]
    for arguments, expected_error in invalid_logvol_cases:
        rejected = False
        try:
            problem.WriteSurfaceAngularFluxes(invalid_prefix, **arguments)
        except ValueError as error:
            rejected = expected_error in str(error)
            if not rejected:
                raise
        if not rejected:
            raise RuntimeError(f"Invalid logical-volume surface {arguments} was not rejected")
        if os.path.exists(f"{invalid_prefix}{rank}.h5"):
            raise RuntimeError("Rejected logical-volume surface created an output file")

    forward_prefix = "LogVolSurf_Fwd_p"
    problem.WriteSurfaceAngularFluxes(
        forward_prefix,
        boundary_surfaces=["xmin", "xmax", "ymin", "ymax"],
        logvol_surfaces={"det": det_volume, "open": open_volume},
    )
    # Every rank reads every file below, so all files must be complete.
    barrier()

    # Geometry of the exported surfaces. Read every file of the set on each rank.
    def read_all_partitions(prefix, tag):
        return [
            problem.ReadSurfaceAngularFluxes(prefix, [tag], partition=p)[0] for p in range(size)
        ]

    # name: (box edges that may hold faces, box center, expected faces)
    surface_geometry = {
        "det": ((box[0], box[1]), (box[2], box[3]), box_center, expected_faces),
        # The open box has no face on x = length: those faces lie on the exterior boundary.
        "open": ((open_box[0],), (open_box[2], open_box[3]), open_center, expected_open_faces),
    }
    for name, (x_edges, y_edges, center, expected) in surface_geometry.items():
        local_faces = {}
        for tag, outward in ((name + "_u", True), (name + "_d", False)):
            surfaces = read_all_partitions(forward_prefix, tag)
            num_faces = 0
            for surface in surfaces:
                mapping = surface["mapping"]
                start = 0
                for face, num_nodes in enumerate(mapping["num_face_nodes"]):
                    cx = sum(mapping["nodes_x"][start : start + num_nodes]) / num_nodes
                    cy = sum(mapping["nodes_y"][start : start + num_nodes]) / num_nodes
                    start += num_nodes
                    normal = mapping["normals"][3 * face : 3 * face + 3]
                    on_box = min(abs(cx - x) for x in x_edges) < 1e-12 or min(
                        abs(cy - y) for y in y_edges
                    ) < 1e-12
                    if not on_box:
                        raise RuntimeError(f"{tag} face at ({cx}, {cy}) is not on the box boundary")
                    radial = normal[0] * (cx - center[0]) + normal[1] * (cy - center[1])
                    if (radial > 0.0) != outward:
                        raise RuntimeError(f"{tag} face at ({cx}, {cy}) has normal {normal}")
                num_faces += len(mapping["num_face_nodes"])
            if num_faces != expected:
                raise RuntimeError(f"{tag} has {num_faces} faces, expected {expected}")
            local_faces[tag] = len(surfaces[rank]["mapping"]["num_face_nodes"])
        if local_faces[name + "_u"] == 0 or local_faces[name + "_d"] == 0:
            raise RuntimeError(f"The partition does not split surface {name} across ranks")

    # Adjoint solve and response evaluation.
    problem.SetAdjoint(True)
    adjoint_source = VolumetricSource(
        logical_volume=detector_volume, group_strength=[detector_absorption]
    )
    problem.SetVolumetricSources(volumetric_sources=[adjoint_source])
    solver.Execute()

    adjoint_flux_prefix = "LogVolSurf_AdjFluxMoments_p"
    adjoint_prefix = "LogVolSurf_Adj_p"
    problem.WriteFluxMoments(adjoint_flux_prefix)
    problem.WriteSurfaceAngularFluxes(
        adjoint_prefix, logvol_surfaces={"det": det_volume, "open": open_volume}
    )

    evaluator = ResponseEvaluator(problem=problem)
    evaluator.SetOptions(
        data=[
            {"name": "detector", "file_prefixes": {"flux_moments": adjoint_flux_prefix}},
            {
                "name": "forward_logvol",
                "file_prefixes": {"surface_angular_fluxes": forward_prefix},
                "surfaces": ["det", "open"],
            },
            {
                "name": "adjoint_logvol",
                "file_prefixes": {"surface_angular_fluxes": adjoint_prefix},
                "surfaces": ["det", "open"],
            },
        ],
        sources={
            "material": [
                {"block_id": source_block_id, "strength": [source_strength / source_area]}
            ]
        },
    )
    adjoint_qoi = evaluator.EvaluateResponse("detector")

    inward = evaluator.EvaluateSurfaceResponse(
        "forward_logvol", "adjoint_logvol", surfaces=["det_d"]
    )["det_d"]
    outward = evaluator.EvaluateSurfaceResponse(
        "forward_logvol", "adjoint_logvol", surfaces=["det"]
    )["det"]
    if (
        outward["outgoing"] != -inward["incoming"]
        or outward["incoming"] != -inward["outgoing"]
        or outward["total"] != outward["outgoing"] + outward["incoming"]
    ):
        raise RuntimeError("Inconsistent outgoing and incoming parts of det")

    # The open surface omits its faces on the vacuum boundary, which carry no response.
    open_inward = evaluator.EvaluateSurfaceResponse(
        "forward_logvol", "adjoint_logvol", surfaces=["open_d"]
    )["open_d"]

    if rank == 0:
        print(f"Det faces={expected_faces}")
        print(f"Open faces={expected_open_faces}")
        print(f"Open inward surface QoI={open_inward['total']:.8e}")
        print(f"Open inward identity error={abs(open_inward['total'] / forward_qoi - 1.0):.3e}")
        print(f"Forward QoI={forward_qoi:.8e}")
        print(f"Adjoint QoI={adjoint_qoi:.8e}")
        print(f"Inward surface QoI={inward['total']:.8e}")
        print(f"Adjoint identity error={abs(adjoint_qoi / forward_qoi - 1.0):.3e}")
        # Along the inward normal the surface QoI equals the forward QoI.
        print(f"Inward identity error={abs(inward['total'] / forward_qoi - 1.0):.3e}")
        # Along the outward normal it equals minus the forward QoI.
        print(f"Outward identity error={abs(outward['total'] / forward_qoi + 1.0):.3e}")
        print("LOGVOL_SURFACE_CHECKS_PASSED=1")

    barrier()
    for file_prefix in (forward_prefix, adjoint_flux_prefix, adjoint_prefix):
        os.remove(f"{file_prefix}{rank}.h5")
