#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""A steady restart that does not supply the angular flux replaces a stale one.

An infinite medium (reflecting on every side) with sigma_t = 1, c = 0.5, and source q = 1 has the
exact solution phi = q / sigma_a = 2. A writer solves it and writes a steady restart. A reader
first solves with q = 2, so that it holds the angular flux of phi = 4, then restores q = 1 and
starts a transient from the restart. The restart supplies no angular flux that the reader can
use: once because it was written without it, once because the reader has another partition. The
reader must reconstruct the angular flux from the loaded phi = 2 instead of keeping the flux of
phi = 4. The transient then stays at phi = 2.
"""

import os

import numpy as np
from mpi4py import MPI

from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
xs = MultiGroupXS()
xs.CreateSimpleOneGroup(1.0, 0.5, 1.0)
quadrature = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=4, scattering_order=0)
exact_phi = 2.0


def make_grid(nx, ny):
    nodes = [i / 4.0 for i in range(5)]
    partitioner = KBAGraphPartitioner(
        nx=nx, ny=ny, nz=1, xcuts=[0.5] if nx == 2 else [], ycuts=[0.5] if ny == 2 else []
    )
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes], partitioner=partitioner).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    return grid


def source(strength):
    return VolumetricSource(block_ids=[0], group_strength=[strength])


def make_problem(grid, strength, options):
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": quadrature,
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 200,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[source(strength)],
        boundary_conditions=[
            {"name": name, "type": "reflecting"} for name in ("xmin", "xmax", "ymin", "ymax")
        ],
        options={
            "save_angular_flux": True,
            "use_precursors": False,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
            **options,
        },
    )


def solve_steady(problem):
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()


def run_case(name, writer_grid, reader_grid, write_angular_flux):
    restart = f"stale_psi_{name}"
    solve_steady(
        make_problem(
            writer_grid,
            1.0,
            {
                "restart_writes_enabled": True,
                "write_angular_flux_to_restart": write_angular_flux,
                "write_restart_path": restart,
            },
        )
    )
    comm.Barrier()

    reader = make_problem(reader_grid, 2.0, {"read_initial_condition_path": restart})
    solve_steady(reader)
    reader.SetVolumetricSources(clear_volumetric_sources=True, volumetric_sources=[source(1.0)])
    transient = TransientSolver(
        problem=reader, dt=0.1, theta=1.0, stop_time=0.2, initial_state="existing"
    )
    transient.Initialize()
    transient.Execute()

    local_error = float(np.max(np.abs(np.asarray(reader.GetPhiNewLocal()) - exact_phi)))
    error = comm.allreduce(local_error, op=MPI.MAX) / exact_phi
    comm.Barrier()
    restart_file = f"{restart}{comm.rank}.restart.h5"
    if os.path.exists(restart_file):
        os.remove(restart_file)
    return error


if __name__ == "__main__":
    x_grid = make_grid(2, 1)
    y_grid = make_grid(1, 2)
    errors = {
        "same_partition": run_case("same", x_grid, x_grid, False),
        "repartitioned": run_case("repartitioned", x_grid, y_grid, True),
    }
    if comm.rank == 0:
        for name, error in errors.items():
            print(f"StalePsi_{name}_MaxRelativeError={error:.6e}")
        print(f"StalePsiOK={int(all(error < 1.0e-8 for error in errors.values()))}")
