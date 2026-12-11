# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Import a VTU with an Int64 material array and sparse, unordered global cell IDs.

The two triangles have areas 1.0 and 1.5. Each material must keep the area of its own cell. The
global IDs are stored once as Int64 and once as Int32, which VTK reads into different array types.
"""

if "opensn_console" not in globals():
    from pyopensn.mesh import FromFileMeshGenerator

fixture_template = """<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
  <UnstructuredGrid>
    <Piece NumberOfPoints="4" NumberOfCells="2">
      <CellData GlobalIds="original_cells">
        <DataArray type="ID_TYPE" Name="original_cells" format="ascii">29 10</DataArray>
        <DataArray type="Int64" Name="medium" format="ascii">7 19</DataArray>
      </CellData>
      <PointData GlobalIds="original_nodes">
        <DataArray type="ID_TYPE" Name="original_nodes" format="ascii">105 107 114 235</DataArray>
      </PointData>
      <Points>
        <DataArray type="Float64" NumberOfComponents="3" format="ascii">
          0 0 0  2 0 0  3 1 0  0 1 0
        </DataArray>
      </Points>
      <Cells>
        <DataArray type="Int32" Name="connectivity" format="ascii">0 1 2  0 2 3</DataArray>
        <DataArray type="Int32" Name="offsets" format="ascii">3 6</DataArray>
        <DataArray type="UInt8" Name="types" format="ascii">5 5</DataArray>
      </Cells>
    </Piece>
  </UnstructuredGrid>
</VTKFile>
"""
for id_type in ("Int64", "Int32"):
    file_name = f"vtu_import_ids_{id_type}.vtu"
    with open(file_name, "w", encoding="ascii") as file:
        file.write(fixture_template.replace("ID_TYPE", id_type))

    mesh = FromFileMeshGenerator(filename=file_name, block_id_fieldname="medium").Execute()
    areas = mesh.ComputeVolumePerBlockID()
    assert set(areas) == {7, 19}, (id_type, areas)
    assert abs(areas[7] - 1.0) < 1e-12 and abs(areas[19] - 1.5) < 1e-12, (id_type, areas)
print("VTU import kept the Int64 material IDs with sparse global IDs")
