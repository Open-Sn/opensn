# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Scattering out of the modeled energy interval in a uniform unit slab.

The incident angular flux and sources sustain a scalar flux of 2 per group.
With group 0 alone, the source produces 2, absorption removes 1 and the
transfer 0 -> 1 removes 1. With both groups the transfer is internal.
"""

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def solve(num_groups):
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.25, 0.75, 1.0]]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/inactive_transfer.cxs")
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": (0, num_groups - 1),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                "l_abs_tol": 1.0e-12,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": name, "type": "isotropic", "group_strength": [2.0] * num_groups}
            for name in ("zmin", "zmax")
        ],
        volumetric_sources=[
            VolumetricSource(block_ids=[0], group_strength=[2.0, 0.5][:num_groups])
        ],
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return solver.ComputeBalanceTable()


if __name__ == "__main__":
    truncated = solve(1)
    complete = solve(2)
    if MPI.COMM_WORLD.rank == 0:
        print(f"ACTIVE_ABSORPTION= {truncated['absorption_rate']:.12e}")
        print(f"INACTIVE_TRANSFER= {truncated['inactive_transfer_rate']:.12e}")
        print(f"ACTIVE_BALANCE= {truncated['balance']:.12e}")
        print(f"FULL_BALANCE= {complete['balance']:.12e}")
        print(f"FULL_HAS_INACTIVE= {int('inactive_transfer_rate' in complete)}")
