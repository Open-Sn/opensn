#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Surface angular-flux export after a time step accepts only boundaries whose record is at the time
of the angular flux.

WriteSurfaceAngularFluxes writes, for a boundary tag, the angular flux and the values that enter
through the boundary. A time step stores psi^{n+1} but evaluates the boundaries at t^{n+theta}:
the entering values of a boundary source are at t^{n+theta}, and those of a reflecting boundary,
recorded as the reflection of psi^{n+1}, are not what the sweeps used. For theta = 1 the two times
are the same. A vacuum boundary enters zero at every time.

The model is a 1D slab with a reflecting boundary at zmin and a vacuum boundary at zmax, one group,
and a unit source. After a Crank-Nicolson step (theta = 0.5):

* exporting zmin must raise ValueError, and must create no file;
* exporting zmax must succeed;
* with rank 0 requesting zmin and the other ranks zmax, every rank must raise ValueError, so no
  rank waits for the others in the collective calls of the export.

The record belongs to the step, not to the current boundary options, so changing the boundaries
without a new step must not change what the export accepts. With zmin set to vacuum and zmax to an
isotropic source after that step, exporting zmin must still raise ValueError (its record is the
reflection of psi^{n+1}), and exporting zmax must still succeed (its record is zero). After a
second Crank-Nicolson step with these boundaries, setting zmax back to vacuum must not make its
export succeed (its record holds the source at t^{n+theta}), and zmin, vacuum in that step, must
export.

After a backward Euler step (theta = 1), exporting both boundaries must succeed.

SURFACE_EXPORT_THETA_PASS is 1 if every call behaved as stated on every rank.
"""

import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver


def raises(func, exc_type):
    try:
        func()
    except exc_type:
        return True
    return False


def files_exist(prefix):
    local = os.path.exists(f"{prefix}{rank}.h5")
    return comm.allreduce(1 if local else 0, op=MPI.MAX) == 1


if __name__ == "__main__":
    nodes = [i * 0.4 for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.5, velocity=1.0)

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        time_dependent=True,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-10,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        boundary_conditions=[
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "vacuum"},
        ],
        options={"save_angular_flux": True},
    )
    solver = TransientSolver(problem=problem, dt=0.1, theta=0.5, initial_state="zero",
                             verbose=False)
    solver.Initialize()
    solver.Advance()

    ok = raises(lambda: problem.WriteSurfaceAngularFluxes(
        "surface_theta_refl_", boundary_surfaces=["zmin"]), ValueError)
    ok = not files_exist("surface_theta_refl_") and ok
    ok = not raises(lambda: problem.WriteSurfaceAngularFluxes(
        "surface_theta_vac_", boundary_surfaces=["zmax"]), ValueError) and ok
    ok = files_exist("surface_theta_vac_") and ok

    # Different selections by rank: rank 0 requests the reflecting boundary.
    selection = ["zmin"] if rank == 0 else ["zmax"]
    ok = raises(lambda: problem.WriteSurfaceAngularFluxes(
        "surface_theta_mixed_", boundary_surfaces=selection), ValueError) and ok

    # Reflecting -> vacuum and vacuum -> source, without a new step.
    problem.SetBoundaryOptions(boundary_conditions=[
        {"name": "zmin", "type": "vacuum"},
        {"name": "zmax", "type": "isotropic", "group_strength": [1.0]},
    ])
    ok = raises(lambda: problem.WriteSurfaceAngularFluxes(
        "surface_theta_refl_to_vac_", boundary_surfaces=["zmin"]), ValueError) and ok
    ok = not files_exist("surface_theta_refl_to_vac_") and ok
    ok = not raises(lambda: problem.WriteSurfaceAngularFluxes(
        "surface_theta_vac_to_src_", boundary_surfaces=["zmax"]), ValueError) and ok
    ok = files_exist("surface_theta_vac_to_src_") and ok

    # A step with the source at zmax, then source -> vacuum without a new step.
    solver.Advance()
    problem.SetBoundaryOptions(boundary_conditions=[{"name": "zmax", "type": "vacuum"}])
    ok = raises(lambda: problem.WriteSurfaceAngularFluxes(
        "surface_theta_src_to_vac_", boundary_surfaces=["zmax"]), ValueError) and ok
    ok = not files_exist("surface_theta_src_to_vac_") and ok
    ok = not raises(lambda: problem.WriteSurfaceAngularFluxes(
        "surface_theta_vac_zmin_", boundary_surfaces=["zmin"]), ValueError) and ok
    ok = files_exist("surface_theta_vac_zmin_") and ok

    solver.SetTheta(1.0)
    solver.Advance()
    ok = not raises(lambda: problem.WriteSurfaceAngularFluxes(
        "surface_theta_be_", boundary_surfaces=["zmin", "zmax"]), ValueError) and ok
    ok = files_exist("surface_theta_be_") and ok

    ok = comm.allreduce(1 if ok else 0, op=MPI.MIN) == 1
    if rank == 0:
        print(f"SURFACE_EXPORT_THETA_PASS {1 if ok else 0}")
