# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Classify points against triangle, vertex-only, polygon and mixed OBJ skins."""
from pathlib import Path
from tempfile import TemporaryDirectory

if "opensn_console" not in globals():
    from pyopensn.logvol import SurfaceMeshLogicalVolume
    from pyopensn.math import Vector3
    from pyopensn.mesh import SurfaceMesh

with TemporaryDirectory(dir=".") as folder:
    mesh_file = Path(folder) / "tetrahedron.obj"
    mesh_file.write_text(
        "v 0 0 0\nv 3 0 0\nv 0 3 0\nv 0 0 3\n"
        "vn 0 0 -1\nvn 0 -1 0\nvn -1 0 0\nvn 1 1 1\n"
        "f 1//1 3//1 2//1\nf 1//2 2//2 4//2\nf 1//3 4//3 3//3\nf 2//4 3//4 4//4\n",
        encoding="ascii",
    )
    surface = SurfaceMesh()
    surface.ImportFromOBJFile(str(mesh_file), False, Vector3(0, 0, 0))

    vertex_only = Path(folder) / "vertex-only.obj"
    vertex_only.write_text(
        "v 0 0 0\nv 3 0 0\nv 0 3 0\nv 0 0 3\n\n"
        "  f 1 3 2  # bottom\n\tf -4 -3 -1\nf 1 4 3\nf 2 3 4\n",
        encoding="ascii",
    )
    plain_surface = SurfaceMesh()
    plain_surface.ImportFromOBJFile(str(vertex_only), False, Vector3(0, 0, 0))

    polygon_surface = SurfaceMesh()
    polygon_surface.ImportFromOBJFile(str(vertex_only), True, Vector3(0, 0, 0))

    mixed_file = Path(folder) / "mixed-cube.obj"
    mixed_file.write_text(
        "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 0 0 1\nv 1 0 1\nv 1 1 1\nv 0 1 1\n"
        "f 4 3 2 1\nf 5 6 7\nf 5 7 8\nf 1 2 6\nf 1 6 5\nf 2 3 7\nf 2 7 6\n"
        "f 3 4 8\nf 3 8 7\nf 4 1 5\nf 4 5 8\n",
        encoding="ascii",
    )
    mixed = SurfaceMesh()
    mixed.ImportFromOBJFile(str(mixed_file), False, Vector3(0, 0, 0))

volume = SurfaceMeshLogicalVolume(surface_mesh=surface)
assert volume.Inside(Vector3(1, 1, 0))
assert volume.Inside(Vector3(0.3, 0.5, 0.4))
assert not volume.Inside(Vector3(2, 2, 2))
plain_volume = SurfaceMeshLogicalVolume(surface_mesh=plain_surface)
assert plain_volume.Inside(Vector3(0.3, 0.5, 0.4))
assert not plain_volume.Inside(Vector3(2, 2, 2))
polygon_volume = SurfaceMeshLogicalVolume(surface_mesh=polygon_surface)
assert polygon_volume.Inside(Vector3(0.3, 0.5, 0.4))
assert not polygon_volume.Inside(Vector3(2, 2, 2))
assert polygon_volume.Inside(Vector3(1, 1, 1))
assert not polygon_volume.Inside(Vector3(1, 1, 1 + 1e-9))
mixed_volume = SurfaceMeshLogicalVolume(surface_mesh=mixed)
assert mixed_volume.Inside(Vector3(0.4, 0.65, 0.7))
assert not mixed_volume.Inside(Vector3(0.4, 0.65, 1.2))
print("Surface mesh logical volumes classify points correctly")
