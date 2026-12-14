# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

from pyopensn.context import SetVerbosityLevel
from pyopensn.mesh import OrthogonalMeshGenerator

# A connected 4 x 3 mesh distributed over two ranks has ghost copies.
# Only the twelve owned cells count, and reassigning the same id changes none.
grid = OrthogonalMeshGenerator(node_sets=[[0., 1., 2., 3., 4.], [0., 1., 2., 3.]]).Execute()
grid.SetUniformBlockID(0)
SetVerbosityLevel(1)
grid.SetBlockIDFromFunction(lambda point, old: 9)
grid.SetBlockIDFromFunction(lambda point, old: 9)
assert grid.ComputeVolumePerBlockID() == {9: 12.0}
