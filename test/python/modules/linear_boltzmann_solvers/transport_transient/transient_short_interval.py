# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Execute must resolve short time intervals even when expressed in seconds.

In a uniform reflecting slab the angular flux is isotropic, has no streaming loss, and
satisfies phi' = v*(q - sigma_a*phi). Backward Euler started at zero gives the closed
form below. At a 2 fs timestep an absolute stopping tolerance of 64 machine epsilons
skips all four steps of the first run and the last seven steps of the second.
"""

import math

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


grid = OrthogonalMeshGenerator(node_sets=[[i / 4 for i in range(9)]]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(sigma_t=2.0, c=0.3, velocity=1.e8)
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
    volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.e6])],
    options={"save_angular_flux": True, "verbose_inner_iterations": False},
)

dt = 2.e-15
max_error = 0.0
for steps in (4, 20):
    solver = TransientSolver(problem=problem, dt=dt, stop_time=steps * dt, theta=1.0,
                             initial_state="zero", verbose=False)
    times = []
    solver.Initialize()
    solver.SetPostAdvanceCallback(lambda: times.append(problem.GetTime()))
    solver.Execute()
    if len(times) != steps or not solver.IsConverged():
        raise RuntimeError(f"Expected {steps} converged steps, recorded {len(times)} steps")
    expected = -(1.e6 / 1.4) * math.expm1(-steps * math.log1p(1.4 * 1.e8 * dt))
    max_error = max(max_error, max(abs(x - expected) for x in problem.GetPhiNewLocal()))

# The end time differs from 1 by exactly 20 ulps. The 16-ulp nominal step
# must be followed by the final 4-ulp step, even with a large time origin.
start = TransientSolver(problem=problem, dt=1.0, stop_time=1.0, theta=1.0,
                        initial_state="zero", verbose=False)
start.Initialize()
start.Execute()
dt = 2.0 ** -48
solver = TransientSolver(problem=problem, dt=dt, stop_time=1.0 + 1.25 * dt, theta=1.0,
                         initial_state="existing", verbose=False)
solver.Initialize()
times = []
solver.SetPostAdvanceCallback(lambda: times.append(problem.GetTime()))
solver.Execute()
if times != [1.0 + dt, 1.0 + 1.25 * dt] or not solver.IsConverged():
    raise RuntimeError(f"Expected a full step and a quarter step, recorded {times}")

# The origin, dt and total interval are exact binary numbers. Rounding the
# clock after each addition used to add a 17th step or clip the 16th one.
origin = 4096.0
problem.SetVolumetricSources(clear_volumetric_sources=True, volumetric_sources=[
    VolumetricSource(block_ids=[0], strength_function=lambda g, t: 1.6 if t > origin else 0.0)
])
for units in (1024.25, 1024.75):
    start = TransientSolver(problem=problem, dt=origin, stop_time=origin, theta=1.0,
                            initial_state="zero", verbose=False)
    start.Initialize()
    start.Execute()
    dt = units * math.ulp(origin)
    solver = TransientSolver(problem=problem, dt=dt, stop_time=origin + 16 * dt, theta=1.0,
                             initial_state="existing", verbose=False)
    solver.Initialize()
    times = []
    solver.SetPostAdvanceCallback(lambda: times.append(problem.GetTime()))
    solver.Execute()
    if times != [origin + i * dt for i in range(1, 17)] or not solver.IsConverged():
        raise RuntimeError(f"Expected 16 evenly spaced steps, recorded {times}")
    expected = -(1.6 / 1.4) * math.expm1(-16 * math.log1p(1.4 * 1.e8 * dt))
    max_error = max(max_error, max(abs(x - expected) for x in problem.GetPhiNewLocal()))

max_error = MPI.COMM_WORLD.allreduce(max_error, op=MPI.MAX)
if MPI.COMM_WORLD.rank == 0:
    print(f"SHORT_INTERVAL_FLUX_ERROR={max_error:.12e}")
