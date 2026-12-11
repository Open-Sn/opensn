# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Strong circulating currents must cancel before calculating net particle rate."""
from mpi4py import MPI

if "opensn_console" not in globals():
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
    from pyopensn.source import VolumetricSource
    from pyopensn.xs import MultiGroupXS

mesh = OrthogonalMeshGenerator(node_sets=[[0.0, 0.5, 1.0]]).Execute()
mesh.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(0.0, 0.0, velocity=1.0)
problem = DiscreteOrdinatesProblem(
    mesh=mesh, num_groups=1, time_dependent=True,
    groupsets=[{
        "groups_from_to": (0, 0),
        "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
        "inner_linear_method": "petsc_gmres", "l_abs_tol": 1e-12, "l_max_its": 100,
    }],
    xs_map=[{"block_ids": [0], "xs": xs}],
    volumetric_sources=[VolumetricSource(
        block_ids=[0], strength_function=lambda group, t: 1e18 if t < 1.5 else 1.0)],
    boundary_conditions=[{"name": side, "type": "reflecting"} for side in ("zmin", "zmax")],
    options={"save_angular_flux": True, "verbose_inner_iterations": False},
)
solver = TransientSolver(problem=problem, initial_state="zero", dt=1.0, theta=1.0, stop_time=2.0)
solver.Initialize()
solver.Advance()
solver.Advance()
report = solver.ComputeBalanceTable()
assert report["production_rate"] == 1.0, report
assert report["absorption_rate"] == 0.0, report
assert report["inflow_rate"] == report["outflow_rate"] and report["inflow_rate"] > 1e17, report
assert report["balance"] == report["predicted_inventory_change"] == 1.0, report
if MPI.COMM_WORLD.rank == 0:
    print("Reflecting currents cancel before computing particle balance")
