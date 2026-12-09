# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

if "opensn_console" not in globals():
    from pyopensn.mesh import FromFileMeshGenerator, OrthogonalMeshGenerator

mesh = OrthogonalMeshGenerator(node_sets=[[0, 1, 2, 3], [0, 2, 4]]).Execute()
mesh.SetUniformBlockID(0)
with tempfile.TemporaryDirectory(dir=".") as directory:
    path = Path(directory) / "mesh"
    mesh.ExportToPVTU(str(path))
    piece = ET.parse(path.with_name("mesh_0.vtu")).find("./UnstructuredGrid/Piece")
    assert int(piece.attrib["NumberOfCells"]) == 6
    assert int(piece.attrib["NumberOfPoints"]) == 12
    restored = FromFileMeshGenerator(filename=str(path.with_suffix(".pvtu")),
                                     block_id_fieldname="Block").Execute()
    assert restored.ComputeVolumePerBlockID() == {0: 12.0}
print("Continuous mesh export shares vertices and reloads with its original area")
