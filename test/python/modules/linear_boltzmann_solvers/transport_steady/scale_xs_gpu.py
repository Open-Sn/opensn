# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A uniform isotropic slab solution stays constant after the cross sections double.

The slab weights sum to one. Set both incident angular fluxes to phi = q / (sigma_t - sigma_s)
for the scaled material. Streaming then vanishes and PWLD represents this solution exactly.
"""

import numpy as np

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

mesh = OrthogonalMeshGenerator(node_sets=[[i * 0.25 for i in range(9)]]).Execute()
mesh.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(0.65, 0.4)
source = 0.7
exact = source / (2.0 * 0.65 * (1.0 - 0.4))
problem = DiscreteOrdinatesProblem(
    mesh=mesh,
    num_groups=1,
    use_gpus=True,
    groupsets=[{
        "groups_from_to": (0, 0),
        "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
        "inner_linear_method": "petsc_gmres",
        "l_abs_tol": 1.0e-13,
    }],
    xs_map=[{"block_ids": [0], "xs": xs}],
    volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[source])],
    boundary_conditions=[
        {"name": name, "type": "isotropic", "group_strength": [exact]}
        for name in ("zmin", "zmax")
    ],
)
solver = SteadyStateSourceSolver(problem=problem)
solver.Initialize()
xs.Scale(2.0)
solver.Execute()

# Allow for the iterative tolerance and roundoff in the sweep and reductions.
error = np.max(np.abs(np.asarray(problem.GetPhiNewLocal()) - exact))
Log(f"ScaledXSMaxError={error:.12e}")
assert error < 1.0e-11
