# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Import an EnSight Gold case whose block IDs come from a per-element variable.

The input writes a binary case with one part of two tetrahedra, of volumes 1/6 and 1/3, and a
per-element variable "material" with the values 3 and 7. With block_id_fieldname="material" each
block must have the volume of its own tetrahedron. With the default "BlockID" the part index gives
one block that holds the whole volume.
"""

import struct

if "opensn_console" not in globals():
    from pyopensn.mesh import FromFileMeshGenerator


def line(text):
    """An 80-character EnSight Gold binary record."""
    return text.encode("ascii").ljust(80, b"\0")


points = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (1.0, 1.0, 1.0)]
tetrahedra = [(1, 2, 3, 4), (2, 3, 4, 5)]
materials = [3.0, 7.0]

geometry = line("C Binary") + line("two tetrahedra") + line("for block IDs")
geometry += line("node id off") + line("element id off")
geometry += line("part") + struct.pack("<i", 1) + line("body") + line("coordinates")
geometry += struct.pack("<i", len(points))
for axis in range(3):
    geometry += struct.pack(f"<{len(points)}f", *(point[axis] for point in points))
geometry += line("tetra4") + struct.pack("<i", len(tetrahedra))
for tetrahedron in tetrahedra:
    geometry += struct.pack("<4i", *tetrahedron)

variable = line("material") + line("part") + struct.pack("<i", 1) + line("tetra4")
variable += struct.pack(f"<{len(materials)}f", *materials)

with open("ensight_block_id_field.geo", "wb") as file:
    file.write(geometry)
with open("ensight_block_id_field.material", "wb") as file:
    file.write(variable)
with open("ensight_block_id_field.case", "w", encoding="ascii") as file:
    file.write("FORMAT\ntype: ensight gold\n\nGEOMETRY\nmodel: ensight_block_id_field.geo\n\n"
               "VARIABLE\nscalar per element: material ensight_block_id_field.material\n")

mesh = FromFileMeshGenerator(filename="ensight_block_id_field.case",
                             block_id_fieldname="material").Execute()
volumes = mesh.ComputeVolumePerBlockID()
assert set(volumes) == {3, 7}, volumes
assert abs(volumes[3] - 1.0 / 6.0) < 1e-12 and abs(volumes[7] - 1.0 / 3.0) < 1e-12, volumes

mesh = FromFileMeshGenerator(filename="ensight_block_id_field.case").Execute()
volumes = mesh.ComputeVolumePerBlockID()
assert set(volumes) == {0}, volumes
assert abs(volumes[0] - 0.5) < 1e-12, volumes
print("EnSight import took the block IDs from the material variable")
