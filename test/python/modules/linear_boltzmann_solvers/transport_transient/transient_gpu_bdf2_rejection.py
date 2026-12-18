# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check that a GPU transient solver rejects theta with BDF2 during initialization."""

from bdf2_checks import check_theta_rejected

if "opensn_console" not in globals():
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.context import Log
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
    from pyopensn.xs import MultiGroupXS

grid = OrthogonalMeshGenerator(node_sets=[[0.0, 1.0]] * 3).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(1.0, 0.0, 1.0)
problem = DiscreteOrdinatesProblem(
    mesh=grid,
    num_groups=1,
    time_dependent=True,
    use_gpus=True,
    groupsets=[{
        "groups_from_to": [0, 0],
        "angular_quadrature": GLCProductQuadrature3DXYZ(
            n_polar=2, n_azimuthal=4, scattering_order=0
        ),
    }],
    xs_map=[{"block_ids": [0], "xs": xs}],
    options={"save_angular_flux": True},
)
solver = TransientSolver(problem=problem, time_scheme="bdf2", theta=0.5)
check_theta_rejected(solver)
Log("GPU_BDF2_THETA_REJECTED")
