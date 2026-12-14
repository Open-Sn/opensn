# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""GPU setup must reject a cell with 11 nodes, one more than the limit."""

# The expected rejection follows from the limit of 10 spatial degrees of freedom per cell.

from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.context import Log
from pyopensn.mesh import FromFileMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem
from pyopensn.xs import MultiGroupXS


grid = FromFileMeshGenerator(
    filename="../../../../assets/mesh/triangle_and_11_gon.obj",
).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(1.0, 0.0)
quad = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=4, scattering_order=0)
rejected = False
try:
    DiscreteOrdinatesProblem(
        mesh=grid, num_groups=1, use_gpus=True, sweep_type="CBC",
        groupsets=[{"groups_from_to": (0, 0), "angular_quadrature": quad}],
        xs_map=[{"block_ids": [0], "xs": xs}],
    )
except RuntimeError as error:
    message = str(error)
    rejected = (
        "has 11 DOFs" in message
        and "maximum supported DOFs per cell on GPU: 10" in message
    )

Log(f"GPU_DOF_LIMIT_REJECTED={int(rejected)}")
