# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""The net leakage of the uniform isotropic field psi(t) = t vanishes at every time."""

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.math import AngularFluxTimeFunction
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


grid = OrthogonalMeshGenerator(node_sets=[[i / 4 for i in range(9)]]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(sigma_t=2.0, c=0.3, velocity=1.0)
# With no gradient, q = (1/v) dpsi/dt + sigma_a psi = 1 + 1.4 t.
problem = DiscreteOrdinatesProblem(
    mesh=grid, num_groups=1, time_dependent=True,
    groupsets=[{
        "groups_from_to": [0, 0],
        "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
        "inner_linear_method": "petsc_gmres",
        "l_abs_tol": 1.e-13,
    }],
    xs_map=[{"block_ids": [0], "xs": xs}],
    boundary_conditions=[
        {"name": "zmin", "type": "arbitrary",
         "time_function": AngularFluxTimeFunction(lambda group, direction, t: t)},
        {"name": "zmax", "type": "reflecting"},
    ],
    volumetric_sources=[
        VolumetricSource(block_ids=[0], strength_function=lambda g, t: 1.0 + 1.4 * t),
    ],
    options={"save_angular_flux": True, "verbose_inner_iterations": False},
)
solver = TransientSolver(problem=problem, dt=0.4, theta=0.5, initial_state="zero", verbose=False)
solver.Initialize()
solver.Advance()
flux_error = max(abs(value - 0.4) for value in problem.GetPhiNewLocal())
flux_error = MPI.COMM_WORLD.allreduce(flux_error, op=MPI.MAX)
if not solver.IsConverged() or flux_error > 1.e-11:
    raise RuntimeError(f"Expected a uniform flux of 0.4, maximum error {flux_error}")

# The stored outflow is at t=0.2, the midpoint of the step. Subtracting
# the prescribed inflow at the end of the step would give a false current.
leakage = problem.ComputeLeakage(["zmin", "zmax"])
if MPI.COMM_WORLD.rank == 0:
    print(f"STAGE_LEAKAGE={max(abs(leakage[face][0]) for face in leakage):.12e}")
