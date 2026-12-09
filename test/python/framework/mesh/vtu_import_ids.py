# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Import a VTU with an Int64 material array and sparse, unordered global cell IDs.

The two triangles have areas 1.0 and 1.5. Each material must keep the area of its own cell.
"""

if "opensn_console" not in globals():
    from pyopensn.mesh import FromFileMeshGenerator

fixture = """<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
  <UnstructuredGrid>
    <Piece NumberOfPoints="4" NumberOfCells="2">
      <CellData GlobalIds="original_cells">
        <DataArray type="Int64" Name="original_cells" format="ascii">29 10</DataArray>
        <DataArray type="Int64" Name="medium" format="ascii">7 19</DataArray>
      </CellData>
      <PointData GlobalIds="original_nodes">
        <DataArray type="Int64" Name="original_nodes" format="ascii">105 107 114 235</DataArray>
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
with open("vtu_import_ids.vtu", "w", encoding="ascii") as file:
    file.write(fixture)

mesh = FromFileMeshGenerator(filename="vtu_import_ids.vtu", block_id_fieldname="medium").Execute()
areas = mesh.ComputeVolumePerBlockID()
assert set(areas) == {7, 19}, areas
assert abs(areas[7] - 1.0) < 1e-12 and abs(areas[19] - 1.5) < 1e-12, areas
print("VTU import kept the Int64 material IDs with sparse global IDs")
