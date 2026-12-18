# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""GPU setup must reject the 11-node cell on both ranks, including the triangle's owner."""

# The expected rejection follows from the input constraints. This check has no host AAH flux gold.

from mpi4py import MPI

from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.context import Log
from pyopensn.mesh import FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.solver import DiscreteOrdinatesProblem
from pyopensn.xs import MultiGroupXS


grid = FromFileMeshGenerator(
    filename="../../../../assets/mesh/triangle_and_11_gon.obj",
    partitioner=KBAGraphPartitioner(nx=2, ny=1, nz=1, xcuts=[4.0]),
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
        "GPU mesh has a cell with 11 DOFs" in message
        and "maximum supported per cell is 10" in message
    )

rejected_ranks = MPI.COMM_WORLD.allreduce(int(rejected), op=MPI.SUM)
if MPI.COMM_WORLD.rank == 0:
    Log(f"GPU_DOF_LIMIT_REJECTED_RANKS={rejected_ranks}")
