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

The surface "hollow" comes from a BooleanLogicalVolume, the det box minus the detector. A logical
volume tests cell centroids only, so the det box contains the detector's cells and its surface is
the box boundary alone; the hollow volume leaves the detector's cells outside, so its surface has
two parts under one name: the 28 faces of the box boundary and the 20 faces of the detector
boundary, where the hollow_u normal points into the detector. The response sums both parts. The
ring holds neither the forward source nor the detector (the adjoint source), so the response along
it is zero, exactly for the upwind DFEM: the box part carries minus the QoI and the detector part
the QoI. The hollow volume shares faces with det, so a request for both in one call is rejected.
Adjoint data written under the same name "hollow" from the box alone hold only the outer faces;
evaluating the forward hollow surface against them is rejected, because the forward and adjoint
data must hold the same faces: the evaluator does not reduce a surface to the faces the two data
sets have in common.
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
from pyopensn.logvol import BooleanLogicalVolume, RPPLogicalVolume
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

    detector = (6.0, 8.0, 4.0, 7.0)
    detector_volume = RPPLogicalVolume(
        xmin=detector[0], xmax=detector[1], ymin=detector[2], ymax=detector[3], infz=True
    )
    grid.SetBlockIDFromLogicalVolume(detector_volume, 2, True)

    box = (5.5, 8.5, 3.5, 7.5)
    box_center = (0.5 * (box[0] + box[1]), 0.5 * (box[2] + box[3]))
    det_volume = RPPLogicalVolume(
        xmin=box[0], xmax=box[1], ymin=box[2], ymax=box[3], infz=True
    )
    # The box edges lie on cell faces, so the surface is the box boundary.
    expected_faces = int(round(2 * ((box[1] - box[0]) + (box[3] - box[2])) / cell_size))

    # The det box minus the detector: a ring one cell thick about the detector. Its surface is the
    # box boundary plus the detector boundary, which also lies on cell faces. Both rectangles are
    # centered at box_center and cross the partition cut at y = 5.
    hollow_volume = BooleanLogicalVolume(
        parts=[{"op": True, "lv": det_volume}, {"op": False, "lv": detector_volume}]
    )
    expected_inner_faces = int(
        round(2 * ((detector[1] - detector[0]) + (detector[3] - detector[2])) / cell_size)
    )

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
        # The hollow surface's outer part is det's surface.
        (
            {"logvol_surfaces": {"det": det_volume, "hollow": hollow_volume}},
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
        # Each tag becomes an HDF5 group mesh/<tag>: a '/' would nest groups, and HDF5 would end
        # the name at a NUL, so det\0x_u and det\0x_d would both be written as mesh/det.
        ({"logvol_surfaces": {"det\0x": det_volume}}, "must not contain '/' or NUL"),
        ({"logvol_surfaces": {"a/b": det_volume}}, "must not contain '/' or NUL"),
        ({"planar_surfaces": {"": ("x", 3.0)}}, "must not be empty"),
    ]
    # Planar requests may differ by rank, so a logical-volume name can collide on one rank only.
    # Every rank must report the error instead of waiting for the rank that failed.
    one_rank_collision = {"logvol_surfaces": {"det": det_volume}}
    if rank == 0:
        one_rank_collision["planar_surfaces"] = {"det_u": ("x", 3.0)}
    invalid_logvol_cases.append((one_rank_collision, "collides with a requested surface name"))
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
    # The hollow surface shares faces with det, so it is written in a call of its own.
    forward_hollow_prefix = "LogVolSurf_FwdHollow_p"
    problem.WriteSurfaceAngularFluxes(
        forward_hollow_prefix, logvol_surfaces={"hollow": hollow_volume}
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
    # Measured face counts per tag; the printed counts come from here, not from the expectations.
    measured = {}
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
            measured[tag] = num_faces
            if num_faces != expected:
                raise RuntimeError(f"{tag} has {num_faces} faces, expected {expected}")
            local_faces[tag] = len(surfaces[rank]["mapping"]["num_face_nodes"])
        if local_faces[name + "_u"] == 0 or local_faces[name + "_d"] == 0:
            raise RuntimeError(f"The partition does not split surface {name} across ranks")

    # The hollow surface: the box boundary, where the hollow_u normal points out of the box, and
    # the detector boundary, where it points into the detector. Both rectangles are centered at
    # box_center, so the sign of the normal's radial component tells the two parts apart.
    outer_edges = ((box[0], box[1]), (box[2], box[3]))
    inner_edges = ((detector[0], detector[1]), (detector[2], detector[3]))

    def on_rectangle(cx, cy, edges):
        return min(abs(cx - x) for x in edges[0]) < 1e-12 or min(
            abs(cy - y) for y in edges[1]
        ) < 1e-12

    for tag, sign in (("hollow_u", 1.0), ("hollow_d", -1.0)):
        num_outer = 0
        num_inner = 0
        for surface in read_all_partitions(forward_hollow_prefix, tag):
            mapping = surface["mapping"]
            start = 0
            for face, num_nodes in enumerate(mapping["num_face_nodes"]):
                cx = sum(mapping["nodes_x"][start : start + num_nodes]) / num_nodes
                cy = sum(mapping["nodes_y"][start : start + num_nodes]) / num_nodes
                start += num_nodes
                normal = mapping["normals"][3 * face : 3 * face + 3]
                radial = sign * (
                    normal[0] * (cx - box_center[0]) + normal[1] * (cy - box_center[1])
                )
                if on_rectangle(cx, cy, outer_edges) and radial > 0.0:
                    num_outer += 1
                elif on_rectangle(cx, cy, inner_edges) and radial < 0.0:
                    num_inner += 1
                else:
                    raise RuntimeError(f"{tag} face at ({cx}, {cy}) with normal {normal} is on "
                                       "neither part of the hollow surface")
        if num_outer != expected_faces or num_inner != expected_inner_faces:
            raise RuntimeError(f"{tag} has {num_outer} outer and {num_inner} inner faces, expected "
                               f"{expected_faces} and {expected_inner_faces}")
    hollow_faces = num_outer + num_inner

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
    adjoint_hollow_prefix = "LogVolSurf_AdjHollow_p"
    problem.WriteSurfaceAngularFluxes(
        adjoint_hollow_prefix, logvol_surfaces={"hollow": hollow_volume}
    )
    # The name "hollow" for the box alone: these adjoint data hold only the outer faces of the
    # forward hollow surface.
    adjoint_box_prefix = "LogVolSurf_AdjBoxAsHollow_p"
    problem.WriteSurfaceAngularFluxes(adjoint_box_prefix, logvol_surfaces={"hollow": det_volume})
    # The evaluator reads every file of each set on every rank.
    barrier()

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
            {
                "name": "forward_hollow",
                "file_prefixes": {"surface_angular_fluxes": forward_hollow_prefix},
                "surfaces": ["hollow"],
            },
            {
                "name": "adjoint_hollow",
                "file_prefixes": {"surface_angular_fluxes": adjoint_hollow_prefix},
                "surfaces": ["hollow"],
            },
            {
                "name": "adjoint_box_as_hollow",
                "file_prefixes": {"surface_angular_fluxes": adjoint_box_prefix},
                "surfaces": ["hollow"],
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

    # Both parts of the hollow surface are summed: the box part carries minus the QoI and the
    # detector part the QoI, so the total is zero. Either part alone would give magnitude QoI.
    hollow = evaluator.EvaluateSurfaceResponse(
        "forward_hollow", "adjoint_hollow", surfaces=["hollow"]
    )["hollow"]

    # The same name with fewer adjoint faces is rejected, not evaluated on the common faces.
    try:
        evaluator.EvaluateSurfaceResponse(
            "forward_hollow", "adjoint_box_as_hollow", surfaces=["hollow"]
        )
        raise RuntimeError("Adjoint data without the inner hollow faces were not rejected")
    except RuntimeError as error:
        if "do not cover the same faces" not in str(error):
            raise

    if rank == 0:
        print(f"Det faces={measured['det_u']}")
        print(f"Open faces={measured['open_u']}")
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
        print(f"Hollow faces={hollow_faces}")
        # The hollow ring holds neither source, so its response is zero.
        print(f"Hollow identity error={abs(hollow['total'] / forward_qoi):.3e}")
        print("LOGVOL_SURFACE_CHECKS_PASSED=1")

    barrier()
    for file_prefix in (
        forward_prefix,
        forward_hollow_prefix,
        adjoint_flux_prefix,
        adjoint_prefix,
        adjoint_hollow_prefix,
        adjoint_box_prefix,
    ):
        os.remove(f"{file_prefix}{rank}.h5")
