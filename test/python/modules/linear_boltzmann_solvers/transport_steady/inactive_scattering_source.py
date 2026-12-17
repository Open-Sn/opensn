# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Simulate two groups of a three-group library.

In inactive_downscatter.cxs, groups 0 and 1 scatter into group 2, but group 2 scatters only
into itself. Omitting group 2 is then exact in both modes. With reflecting ends the flux is
uniform. The forward equations are
1.125 phi_0 - 0.0625 phi_1 = q_0 and -0.25 phi_0 + 0.75 phi_1 = q_1.
The adjoint equations use the transposed transfers,
1.125 phi_0 - 0.25 phi_1 = q_0 and -0.0625 phi_0 + 0.75 phi_1 = q_1.
The sources below give phi = (2, 1) in both modes. The adjoint sweep of group 0 reads the
transfer into omitted group 2.

In inactive_source.cxs, group 2 scatters into groups 0 and 1. An omitted group cannot supply
that source, so the problem is rejected.
"""

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import VolumePostprocessor
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def make_problem(xs_file, strength, adjoint=False):
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/" + xs_file)
    quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
    return DiscreteOrdinatesProblem(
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
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=strength)],
        options={"adjoint": adjoint},
    )


def solve(problem):
    solver = SteadyStateSourceSolver(problem=problem, max_ags_iterations=100,
                                     ags_tolerance=1.0e-11)
    solver.Initialize()
    solver.Execute()
    pp = VolumePostprocessor(problem=problem, value_type="integral")
    pp.Execute()
    return pp.GetValue().reshape(-1)


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.25, 0.75, 1.0]]).Execute()
    grid.SetUniformBlockID(0)

    forward = solve(make_problem("inactive_downscatter.cxs", [2.1875, 0.25]))
    adjoint = solve(make_problem("inactive_downscatter.cxs", [2.0, 0.625], adjoint=True))

    rejected = 0
    try:
        make_problem("inactive_source.cxs", [2.1875, 0.25])
    except ValueError as error:
        rejected = int("which the simulation omits" in str(error))

    if MPI.COMM_WORLD.rank == 0:
        print(f"FORWARD_PHI_0= {forward[0]:.12e}")
        print(f"FORWARD_PHI_1= {forward[1]:.12e}")
        print(f"ADJOINT_PHI_0= {adjoint[0]:.12e}")
        print(f"ADJOINT_PHI_1= {adjoint[1]:.12e}")
        print(f"OMITTED_SOURCE_REJECTED= {rejected}")
