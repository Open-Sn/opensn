# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A transfer from omitted group 2 cannot supply either active group.

With reflecting ends, the two-group balance equations are
1.125 phi_0 - 0.0625 phi_1 = 2.1875 and -0.25 phi_0 + 0.75 phi_1 = 0.25.
"""

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import VolumePostprocessor
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.25, 0.75, 1.0]]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/inactive_source.cxs")
    quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (g, g),
                "angular_quadrature": quad,
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
            }
            for g in range(2)
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[{"name": name, "type": "reflecting"} for name in ("zmin", "zmax")],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[2.1875, 0.25])],
    )
    solver = SteadyStateSourceSolver(problem=problem, max_ags_iterations=100, ags_tolerance=1.0e-11)
    solver.Initialize()
    solver.Execute()
    pp = VolumePostprocessor(problem=problem, value_type="integral")
    pp.Execute()
    phi = pp.GetValue().reshape(-1)
    if MPI.COMM_WORLD.rank == 0:
        print(f"ACTIVE_PHI_0= {phi[0]:.12e}")
        print(f"ACTIVE_PHI_1= {phi[1]:.12e}")
