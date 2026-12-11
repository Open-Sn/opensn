# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

import math
import tempfile
from contextlib import nullcontext
from pathlib import Path

from mpi4py import MPI

if "opensn_console" not in globals():
    from pyopensn.mesh import OrthogonalMeshGenerator, FromFileMeshGenerator

comm = MPI.COMM_WORLD
mesh = OrthogonalMeshGenerator(node_sets=[[0, 0.3, 0.8, 1.5], [0, 1.1, 2]]).Execute()
mesh.SetBlockIDFromFunction(lambda point, old: 7 if point.x < 0.3 else 18)
temporary_directory = tempfile.TemporaryDirectory(dir=".") if comm.rank == 0 else nullcontext()
with temporary_directory as directory:
    path = Path(comm.bcast(directory, root=0)) / "mesh"
    mesh.ExportToPVTU(str(path))
    restored = FromFileMeshGenerator(filename=str(path.with_suffix(".pvtu")),
                                     block_id_fieldname="Block").Execute()
    assert restored.GetGlobalNumberOfCells() == 6
    # The import merges the vertices that the pieces share. Unmerged vertices would leave the
    # faces between pieces as boundary faces, which the orthogonal boundary setter rejects.
    restored.SetOrthogonalBoundaries()
    volumes = restored.ComputeVolumePerBlockID()
    assert set(volumes) == {7, 18}
    assert math.isclose(volumes[7], 0.6, abs_tol=1e-12)
    assert math.isclose(volumes[18], 2.4, abs_tol=1e-12)
    comm.Barrier()

if comm.rank == 0:
    print("PVTU import preserved the explicitly named material array")
