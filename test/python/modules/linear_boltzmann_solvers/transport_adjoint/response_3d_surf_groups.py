#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
3D transport response test for group and logical-volume surfaces read from gmsh files.

The test writes the same mesh of 4 x 4 x 4 unit hexahedra on [0, 4]^3 as MSH 2.2, MSH 4.1 ASCII,
and MSH 4.1 binary, and runs the checks below on each. The mesh has quadrilateral groups:

* "Wall": the plane x = 2, each element ordered (2, j, k), (2, j + 1, k), (2, j + 1, k + 1),
  (2, j, k + 1). Its reference normal (v1 - v0) x (v2 - v0) = (0, 1, 0) x (0, 1, 1) is +x, so
  Wall_u and Wall_d must equal the planar surfaces ("x", 2)_u and _d face by face (16 faces each).
* "Floor": the plane z = 2, each element ordered (i, j, 2), (i, j + 1, 2), (i + 1, j + 1, 2),
  (i + 1, j, 2). Its reference normal (0, 1, 0) x (1, 1, 0) is -z, so Floor_u must equal
  ("z", 2)_d and Floor_d must equal ("z", 2)_u.
* "WallAlias": the elements of Wall, in a second group. MSH 2.2 lists each element once per group.
  MSH 4.1 gives groups to entities, so the Wall entity carries both groups, Wall first. A face keeps
  every group it belongs to, so WallAlias_u must hold the 16 faces of Wall_u in all three files.
* "xmin", "xmax", "ymin", "ymax", "zmin", "zmax": the exterior boundaries.

The logical volume [1, 3]^3 contains the 8 cells with centroids at 1.5 and 2.5 on each axis, so its
surface has 6 x 4 = 24 faces, with box_u normals pointing out of the box.

Wall separates the source [0, 1]^3 from the detector [3, 4]^3, and every boundary is vacuum, so the
surface response across Wall equals the forward QoI. For the upwind DFEM discretization the
discrete identity is exact up to iteration and round-off error, as in response_2d_surf.py. The
three files describe the same mesh, so their forward QoIs must agree to round-off.

The partition cuts the mesh at y = 2, so every surface lies on both ranks.
"""

import os
import struct
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.Get_size()
rank = MPI.COMM_WORLD.Get_rank()
barrier = MPI.COMM_WORLD.Barrier
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.response import ResponseEvaluator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

n = 4
boundary_names = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
# Groups that MSH 4.1 files give to the entity of another group, after that group.
aliases = {"WallAlias": "Wall"}


def node(i, j, k):
    return (k * (n + 1) + j) * (n + 1) + i + 1


def x_quad(i, j, k):
    return (node(i, j, k), node(i, j + 1, k), node(i, j + 1, k + 1), node(i, j, k + 1))


def y_quad(i, j, k):
    return (node(i, j, k), node(i + 1, j, k), node(i + 1, j, k + 1), node(i, j, k + 1))


def z_quad(i, j, k):
    return (node(i, j, k), node(i, j + 1, k), node(i + 1, j + 1, k), node(i + 1, j, k))


def mesh_data():
    """Nodes, quadrilateral groups, and hexahedra of the mesh in the module docstring."""
    nodes = [
        (node(i, j, k), float(i), float(j), float(k))
        for k in range(n + 1)
        for j in range(n + 1)
        for i in range(n + 1)
    ]
    cells = range(n)
    quad_groups = {
        "Wall": [x_quad(n // 2, j, k) for j in cells for k in cells],
        "Floor": [z_quad(i, j, n // 2) for i in cells for j in cells],
        "WallAlias": [x_quad(n // 2, j, k) for j in cells for k in cells],
        "xmin": [x_quad(0, j, k) for j in cells for k in cells],
        "xmax": [x_quad(n, j, k) for j in cells for k in cells],
        "ymin": [y_quad(i, 0, k) for i in cells for k in cells],
        "ymax": [y_quad(i, n, k) for i in cells for k in cells],
        "zmin": [z_quad(i, j, 0) for i in cells for j in cells],
        "zmax": [z_quad(i, j, n) for i in cells for j in cells],
    }
    hexes = [
        (
            node(i, j, k),
            node(i + 1, j, k),
            node(i + 1, j + 1, k),
            node(i, j + 1, k),
            node(i, j, k + 1),
            node(i + 1, j, k + 1),
            node(i + 1, j + 1, k + 1),
            node(i, j + 1, k + 1),
        )
        for k in cells
        for j in cells
        for i in cells
    ]
    return nodes, quad_groups, hexes


def physical_names(quad_groups):
    """The $PhysicalNames section: surface groups 10, 11, ... and the volume group 1."""
    lines = ["$PhysicalNames", str(len(quad_groups) + 1)]
    lines += [f'2 {g + 10} "{name}"' for g, name in enumerate(quad_groups)]
    lines += ['3 1 "Domain"', "$EndPhysicalNames"]
    return "\n".join(lines) + "\n"


def write_msh22(file_name):
    nodes, quad_groups, hexes = mesh_data()
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat"]
    text = "\n".join(lines) + "\n" + physical_names(quad_groups)
    lines = ["$Nodes", str(len(nodes))]
    lines += [f"{tag} {x} {y} {z}" for tag, x, y, z in nodes]
    elements = []
    for g, name in enumerate(quad_groups):
        elements += [f"3 2 {g + 10} {g + 10} " + " ".join(map(str, q)) for q in quad_groups[name]]
    elements += ["5 2 1 1 " + " ".join(map(str, h)) for h in hexes]
    lines += ["$EndNodes", "$Elements", str(len(elements))]
    lines += [f"{e + 1} {element}" for e, element in enumerate(elements)]
    lines.append("$EndElements")
    with open(file_name, "w") as output:
        output.write(text + "\n".join(lines) + "\n")


def write_msh41(file_name, binary):
    """MSH 4.1, one surface entity per quadrilateral group except the aliases, and one volume."""
    nodes, quad_groups, hexes = mesh_data()
    group_ids = {name: g + 10 for g, name in enumerate(quad_groups)}
    entity_groups = [name for name in quad_groups if name not in aliases]
    # Physical tags of each surface entity: its group, then the groups that alias it.
    entity_tags = [
        [group_ids[name]] + [group_ids[alias] for alias in aliases if aliases[alias] == name]
        for name in entity_groups
    ]
    # Element blocks: (entity dimension, entity tag, element type, elements).
    blocks = [(2, e + 1, 3, quad_groups[name]) for e, name in enumerate(entity_groups)]
    blocks.append((3, 1, 5, hexes))
    num_elements = sum(len(block[3]) for block in blocks)
    bounds = (0.0, 0.0, 0.0, float(n), float(n), float(n))

    if not binary:
        lines = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat"]
        text = "\n".join(lines) + "\n" + physical_names(quad_groups)
        lines = ["$Entities", f"0 0 {len(entity_groups)} 1"]
        box = " ".join(map(str, bounds))
        lines += [
            f"{e + 1} {box} {len(tags)} " + " ".join(map(str, tags)) + " 0"
            for e, tags in enumerate(entity_tags)
        ]
        lines += [f"1 {box} 1 1 0", "$EndEntities"]
        lines += ["$Nodes", f"1 {len(nodes)} 1 {len(nodes)}", f"3 1 0 {len(nodes)}"]
        lines += [str(tag) for tag, _, _, _ in nodes]
        lines += [f"{x} {y} {z}" for _, x, y, z in nodes]
        lines += ["$EndNodes", "$Elements", f"{len(blocks)} {num_elements} 1 {num_elements}"]
        tag = 1
        for dim, entity, element_type, elements in blocks:
            lines.append(f"{dim} {entity} {element_type} {len(elements)}")
            for element in elements:
                lines.append(f"{tag} " + " ".join(map(str, element)))
                tag += 1
        lines.append("$EndElements")
        with open(file_name, "w") as output:
            output.write(text + "\n".join(lines) + "\n")
        return

    # Binary: int is 4 bytes, size_t 8 bytes, little endian, as gmsh writes with data size 8.
    # $PhysicalNames stays ASCII, as gmsh writes it.
    data = b"$MeshFormat\n4.1 1 8\n" + struct.pack("<i", 1) + b"\n$EndMeshFormat\n"
    data += physical_names(quad_groups).encode()
    data += b"$Entities\n" + struct.pack("<4Q", 0, 0, len(entity_groups), 1)
    for e, tags in enumerate(entity_tags):
        data += struct.pack(f"<i6dQ{len(tags)}iQ", e + 1, *bounds, len(tags), *tags, 0)
    data += struct.pack("<i6dQiQ", 1, *bounds, 1, 1, 0)
    data += b"\n$EndEntities\n"
    data += b"$Nodes\n" + struct.pack("<4Q", 1, len(nodes), 1, len(nodes))
    data += struct.pack("<iiiQ", 3, 1, 0, len(nodes))
    data += b"".join(struct.pack("<Q", tag) for tag, _, _, _ in nodes)
    data += b"".join(struct.pack("<3d", x, y, z) for _, x, y, z in nodes)
    data += b"\n$EndNodes\n"
    data += b"$Elements\n" + struct.pack("<4Q", len(blocks), num_elements, 1, num_elements)
    tag = 1
    for dim, entity, element_type, elements in blocks:
        data += struct.pack("<iiiQ", dim, entity, element_type, len(elements))
        for element in elements:
            data += struct.pack(f"<{len(element) + 1}Q", tag, *element)
            tag += 1
    data += b"\n$EndElements\n"
    with open(file_name, "wb") as output:
        output.write(data)


def run_case(label, write):
    """Runs the checks on one mesh file and returns the printed results."""
    mesh_file = f"response_3d_surf_groups_{label}.msh"
    if rank == 0:
        write(mesh_file)
    barrier()
    meshgen = FromFileMeshGenerator(
        filename=mesh_file,
        partitioner=KBAGraphPartitioner(nx=1, ny=2, nz=1, ycuts=[n / 2.0]),
    )
    grid = meshgen.Execute()
    barrier()
    if rank == 0:
        os.remove(mesh_file)
    grid.SetUniformBlockID(0)

    source_volume = RPPLogicalVolume(xmin=0.0, xmax=1.0, ymin=0.0, ymax=1.0, zmin=0.0, zmax=1.0)
    grid.SetBlockIDFromLogicalVolume(source_volume, 1, True)
    detector_volume = RPPLogicalVolume(xmin=3.0, xmax=4.0, ymin=3.0, ymax=4.0, zmin=3.0, zmax=4.0)
    grid.SetBlockIDFromLogicalVolume(detector_volume, 2, True)
    box_volume = RPPLogicalVolume(xmin=1.0, xmax=3.0, ymin=1.0, ymax=3.0, zmin=1.0, zmax=3.0)

    xs_background = MultiGroupXS()
    xs_background.CreateSimpleOneGroup(0.1, 0.9)
    xs_source = MultiGroupXS()
    xs_source.CreateSimpleOneGroup(2.0, 1.0)
    detector_absorption = 0.8
    xs_detector = MultiGroupXS()
    xs_detector.CreateSimpleOneGroup(detector_absorption, 0.0)

    # With 2 or 4 polar angles, ray effects give a negative flux in parts of the detector on this
    # coarse mesh. With 8, the flux is positive in every cell.
    quadrature = GLCProductQuadrature3DXYZ(n_polar=8, n_azimuthal=16, scattering_order=0)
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
        xs_map=[
            {"block_ids": [0], "xs": xs_background},
            {"block_ids": [1], "xs": xs_source},
            {"block_ids": [2], "xs": xs_detector},
        ],
        boundary_conditions=[{"name": name, "type": "vacuum"} for name in boundary_names],
        options={"save_angular_flux": True},
    )
    problem.SetVolumetricSources(
        volumetric_sources=[VolumetricSource(block_ids=[1], group_strength=[1.0])]
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    interpolator = FieldFunctionInterpolationVolume()
    interpolator.SetOperationType("sum")
    interpolator.SetLogicalVolume(detector_volume)
    interpolator.AddFieldFunction(problem.GetScalarFluxFieldFunction()[0])
    interpolator.Execute()
    forward_qoi = detector_absorption * interpolator.GetValue()
    if forward_qoi <= 0.0:
        raise RuntimeError(f"{label}: forward QoI {forward_qoi} is not positive")

    groups_prefix = f"Groups3D_{label}_Fwd_p"
    plane_prefix = f"Planes3D_{label}_Fwd_p"
    problem.WriteSurfaceAngularFluxes(
        groups_prefix, group_surfaces=["Wall", "Floor"], logvol_surfaces={"box": box_volume}
    )
    problem.WriteSurfaceAngularFluxes(
        plane_prefix, planar_surfaces={"x2": ("x", 2.0), "z2": ("z", 2.0)}
    )
    # Every rank reads every file below, so all files must be complete.
    barrier()

    def read_faces(prefix, tag):
        """Face centroids and normals of a tag from every file of a set."""
        faces = []
        for partition in range(size):
            (surface,) = problem.ReadSurfaceAngularFluxes(prefix, [tag], partition=partition)
            mapping = surface["mapping"]
            start = 0
            for face, num_nodes in enumerate(mapping["num_face_nodes"]):
                centroid = tuple(
                    round(sum(mapping[axis][start : start + num_nodes]) / num_nodes, 12)
                    for axis in ("nodes_x", "nodes_y", "nodes_z")
                )
                start += num_nodes
                normal = tuple(round(c, 12) for c in mapping["normals"][3 * face : 3 * face + 3])
                faces.append((centroid, normal))
        return sorted(faces)

    # Group surfaces against planar surfaces, face by face and normal by normal.
    for group_tag, plane_tag in (
        ("Wall_u", "x2_u"),
        ("Wall_d", "x2_d"),
        ("Floor_u", "z2_d"),
        ("Floor_d", "z2_u"),
    ):
        group_faces = read_faces(groups_prefix, group_tag)
        plane_faces = read_faces(plane_prefix, plane_tag)
        if group_faces != plane_faces or len(group_faces) != n * n:
            raise RuntimeError(f"{label}: {group_tag} differs from {plane_tag}")
    wall_faces = len(read_faces(groups_prefix, "Wall_u"))

    # WallAlias shares every face with Wall, so it is written in a call of its own.
    alias_prefix = f"Alias3D_{label}_Fwd_p"
    problem.WriteSurfaceAngularFluxes(alias_prefix, group_surfaces=["WallAlias"])
    barrier()
    alias_faces = 0
    for alias_tag, wall_tag in (("WallAlias_u", "Wall_u"), ("WallAlias_d", "Wall_d")):
        faces = read_faces(alias_prefix, alias_tag)
        if faces != read_faces(groups_prefix, wall_tag):
            raise RuntimeError(f"{label}: {alias_tag} differs from {wall_tag}")
        alias_faces += len(faces)
    local_wall = problem.ReadSurfaceAngularFluxes(groups_prefix, ["Wall_u"])[0]
    if not local_wall["mapping"]["num_face_nodes"]:
        raise RuntimeError(f"{label}: the partition does not split the Wall group across ranks")

    # Every box face lies on the box boundary, with box_u normals pointing out of the box.
    box_faces = 0
    for tag, outward in (("box_u", True), ("box_d", False)):
        faces = read_faces(groups_prefix, tag)
        for centroid, normal in faces:
            offset = [c - 2.0 for c in centroid]
            axis = max(range(3), key=lambda a: abs(offset[a]))
            on_box = abs(abs(offset[axis]) - 1.0) < 1e-12 and all(
                abs(offset[a]) < 1.0 for a in range(3) if a != axis
            )
            radial = sum(normal[a] * offset[a] for a in range(3))
            if not on_box or (radial > 0.0) != outward:
                raise RuntimeError(f"{label}: {tag} face at {centroid} has normal {normal}")
        if len(faces) != 24:
            raise RuntimeError(f"{label}: {tag} has {len(faces)} faces, expected 24")
        box_faces += len(faces)

    # Adjoint solve and response across the Wall group.
    problem.SetAdjoint(True)
    problem.SetVolumetricSources(
        volumetric_sources=[
            VolumetricSource(logical_volume=detector_volume, group_strength=[detector_absorption])
        ]
    )
    solver.Execute()
    adjoint_prefix = f"Groups3D_{label}_Adj_p"
    problem.WriteSurfaceAngularFluxes(adjoint_prefix, group_surfaces=["Wall"])

    evaluator = ResponseEvaluator(problem=problem)
    evaluator.SetOptions(
        data=[
            {
                "name": "forward",
                "file_prefixes": {"surface_angular_fluxes": groups_prefix},
                "surfaces": ["Wall"],
            },
            {
                "name": "adjoint",
                "file_prefixes": {"surface_angular_fluxes": adjoint_prefix},
                "surfaces": ["Wall"],
            },
        ]
    )
    wall = evaluator.EvaluateSurfaceResponse("forward", "adjoint", surfaces=["Wall"])["Wall"]

    barrier()
    for prefix in (groups_prefix, plane_prefix, alias_prefix, adjoint_prefix):
        os.remove(f"{prefix}{rank}.h5")
    return wall_faces, alias_faces, box_faces, forward_qoi, abs(wall["total"] / forward_qoi - 1.0)


if __name__ == "__main__":
    num_procs = 2
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} processors but got {size}.")

    cases = {
        "msh22": write_msh22,
        "msh41a": lambda file_name: write_msh41(file_name, binary=False),
        "msh41b": lambda file_name: write_msh41(file_name, binary=True),
    }
    results = {label: run_case(label, write) for label, write in cases.items()}

    qois = [result[3] for result in results.values()]
    if rank == 0:
        for label, (wall_faces, alias_faces, box_faces, _, identity_error) in results.items():
            print(f"Wall {label} faces={wall_faces}")
            print(f"WallAlias {label} faces={alias_faces}")
            print(f"Box {label} faces={box_faces}")
            print(f"Identity {label} error={identity_error:.3e}")
        print(f"Forward QoI={qois[0]:.8e}")
        print(f"Format QoI spread={(max(qois) - min(qois)) / qois[0]:.3e}")
        print("SURFACE_3D_GROUP_CHECKS_PASSED=1")
