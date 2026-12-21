# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Reading a steady-state restart keeps the stored scalar flux exactly.

The restart comes from a reflecting absorber with unit source and unit absorption, so its flux is
one. GMRES stops at 1e-12, which leaves two orders of magnitude for the flux error. Problems with
the same directions, with as many other directions, and with more directions read the restart in
Initialize. They do not solve.
"""

from pathlib import Path

import numpy as np
from mpi4py import MPI
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def make_solver(mesh, xs, sweep, quadrature, **restart_options):
    problem = DiscreteOrdinatesProblem(
        mesh=mesh,
        num_groups=1,
        sweep_type=sweep,
        groupsets=[{
            "groups_from_to": (0, 0),
            "angular_quadrature": quadrature,
            "allow_cycles": sweep == "AAH",
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.0e-12,
            "l_max_its": 100,
        }],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        boundary_conditions=[
            {"name": face, "type": "reflecting"}
            for face in ("xmin", "xmax", "ymin", "ymax")
        ],
        options={
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
            "save_angular_flux": True,
            "write_angular_flux_to_restart": True,
            **restart_options,
        },
    )
    return problem, SteadyStateSourceSolver(problem=problem)


def model():
    nodes = [0.0, 0.25, 0.5, 0.75, 1.0]
    mesh = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    mesh.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.0)
    original = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8, scattering_order=0)
    return mesh, xs, original


def check():
    comm = MPI.COMM_WORLD
    sweep = globals().get("sweep_type", "AAH")
    mesh, xs, original = model()
    stem = "restart_quadrature_"
    try:
        writer, solver = make_solver(
            mesh, xs, sweep, original, restart_writes_enabled=True, write_restart_path=stem
        )
        solver.Initialize()
        solver.Execute()
        phi = np.array(writer.GetPhiNewLocal(), copy=True)
        error = comm.allreduce(float(np.max(np.abs(phi - 1.0))), op=MPI.MAX)
        if not solver.IsConverged() or not np.isfinite(error) or error > 1.0e-10:
            raise RuntimeError(f"The absorbing square did not produce unit flux: {error:.8e}.")

        for quadrature in (original,
                           GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=4, scattering_order=0),
                           GLCProductQuadrature2DXY(n_polar=16, n_azimuthal=8, scattering_order=0)):
            reader, solver = make_solver(mesh, xs, sweep, quadrature, read_restart_path=stem)
            solver.Initialize()
            same = np.array_equal(reader.GetPhiNewLocal(), phi)
            if not comm.allreduce(same, op=MPI.LAND):
                raise RuntimeError("The steady checkpoint changed the scalar flux.")

        if comm.rank == 0:
            Log("RESTART_QUADRATURE_PASS=1")
    finally:
        Path(f"{stem}{comm.rank}.restart.h5").unlink(missing_ok=True)


if __name__ == "__main__":
    check()
