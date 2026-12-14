# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Source-moment solves omit prescribed inflow from the sweep and its diagnostics."""

from pathlib import Path

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


comm = MPI.COMM_WORLD
base = "transient_moment_inflow_q"
grid = OrthogonalMeshGenerator(node_sets=[[i / 4 for i in range(9)]]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(sigma_t=2.0, c=0.3, velocity=1.0)


def model(write=False, transient=False):
    faces = [{"name": face, "type": "reflecting"} for face in ("zmin", "zmax")]
    if not write:
        faces = [{"name": "zmin", "type": "isotropic", "group_strength": [1.7]}]
    return DiscreteOrdinatesProblem(
        mesh=grid, num_groups=1, time_dependent=transient,
        groupsets=[{
            "groups_from_to": [0, 0],
            "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.e-13,
        }],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=faces,
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.4])] if write else [],
        options={"save_angular_flux": transient, "use_source_moments": not write,
                 "verbose_inner_iterations": False},
    )


# The writer's reflecting slab has phi = 1, giving a scattering source
# of 0.6 per unit length, integrated production 1.2 for each reader.
writer = model(write=True)
steady = SteadyStateSourceSolver(problem=writer)
steady.Initialize()
steady.Execute()
writer.CreateAndWriteSourceMoments(base)
errors = []
for transient in (False, True):
    reader = model(transient=transient)
    reader.ReadSourceMoments(base, False)
    if transient:
        solver = TransientSolver(problem=reader, dt=0.4, theta=1.0,
                                 initial_state="zero", verbose=False)
        solver.Initialize()
        solver.Advance()
    else:
        solver = SteadyStateSourceSolver(problem=reader)
        solver.Initialize()
        solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("Transport did not converge")
    table = solver.ComputeBalanceTable()
    leak = reader.ComputeLeakage(["zmin", "zmax"])
    errors.extend([abs(table["inflow_rate"]), abs(table["production_rate"] - 1.2),
                   abs(table["inventory_residual"] if transient else table["balance"]),
                   abs(leak["zmin"][0] - leak["zmax"][0])])
Path(f"{base}{comm.rank}.h5").unlink()
if comm.rank == 0:
    print(f"MOMENT_INFLOW_ERROR={max(errors):.12e}")
