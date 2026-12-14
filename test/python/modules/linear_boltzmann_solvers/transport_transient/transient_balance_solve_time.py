# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A balance report must sample a pulsed source at exactly the solve time.

The second Crank-Nicolson midpoint is 0.1 + 0.2 / 2 = 0.2. Recovering it
from the end time instead gives (0.1 + 0.2) - 0.2 / 2 > 0.2. The pulse is
then absent from the report even though it was present in the solve.
"""

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def pulse(group, time):
    return 1.0 if time <= 0.2 else 0.0


grid = OrthogonalMeshGenerator(node_sets=[[i / 4 for i in range(9)]]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(sigma_t=2.0, c=0.3, velocity=1.0)
problem = DiscreteOrdinatesProblem(
    mesh=grid, num_groups=1, time_dependent=True,
    groupsets=[{
        "groups_from_to": [0, 0],
        "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
        "inner_linear_method": "petsc_gmres",
        "l_abs_tol": 1.e-13,
    }],
    xs_map=[{"block_ids": [0], "xs": xs}],
    boundary_conditions=[{"name": face, "type": "reflecting"} for face in ("zmin", "zmax")],
    volumetric_sources=[VolumetricSource(block_ids=[0], strength_function=pulse)],
    options={"save_angular_flux": True, "verbose_inner_iterations": False, "use_precursors": False},
)
solver = TransientSolver(problem=problem, dt=0.1, theta=0.5, initial_state="zero", verbose=False)
solver.Initialize()
solver.Advance()
solver.SetTimeStep(0.2)
solver.Advance()
if not solver.IsConverged():
    raise RuntimeError("Transport iteration did not converge")

# The source is unity throughout the two-centimeter slab. The closed boundaries
# cancel, so production minus absorption must equal the inventory growth rate.
table = solver.ComputeBalanceTable()
if MPI.COMM_WORLD.rank == 0:
    print(f"CALLBACK_PRODUCTION={table['production_rate']:.12e}")
    print(f"CALLBACK_INVENTORY_RESIDUAL={table['inventory_residual']:.12e}")
