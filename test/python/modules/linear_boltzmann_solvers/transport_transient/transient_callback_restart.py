# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""An adaptive timestep survives Execute and its final checkpoint.

In this uniform reflecting slab, phi' = v (1 - phi). From zero, a backward-Euler
step of length dt multiplies 1 - phi by 1/(1 + v dt). The writer takes two
steps of h and a clipped half step. The reader should take three more of h.
"""

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


v = 2.0**20
h = 0.25 / v
mesh = OrthogonalMeshGenerator(node_sets=[[0.0, 1.0]]).Execute()
mesh.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.0, velocity=v)


def problem(**restart):
    quad = GLProductQuadrature1DSlab(n_polar=2, scattering_order=0)
    return DiscreteOrdinatesProblem(
        mesh=mesh, num_groups=1, time_dependent=True,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1.e-13)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[dict(name=k, type="reflecting") for k in ("zmin", "zmax")],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        options=dict(save_angular_flux=True, verbose_inner_iterations=False, **restart),
    )


writer = problem(restart_writes_enabled=True, write_restart_path="adaptive")
first = TransientSolver(problem=writer, dt=2 * h, theta=1.0, stop_time=2.5 * h,
                        initial_state="zero", verbose=False)
first.Initialize()


def adapt():
    if writer.GetTime() == 0.0:
        first.SetTimeStep(h)


first.SetPreAdvanceCallback(adapt)
first.Execute()
reader = problem(read_restart_path="adaptive")
second = TransientSolver(problem=reader, dt=0.75 * h, theta=1.0, stop_time=5.5 * h, verbose=False)
second.Initialize()
restored = reader.GetTimeStep()
second.Execute()
if not first.IsConverged() or not second.IsConverged():
    raise RuntimeError("Transport solve did not converge")

expected = 1.0 - (1.0 + v * h)**-5 / (1.0 + 0.5 * v * h)
error = max(abs(value - expected) for value in reader.GetPhiNewLocal())
print(f"ADAPTIVE_FLUX_ERROR={error:.12e}")
print(f"ADAPTIVE_STEP_ERROR={max(abs(restored / h - 1), abs(writer.GetTimeStep() / h - 1))}")
