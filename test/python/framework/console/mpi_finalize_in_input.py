#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
An input that calls MPI.Finalize() stops with an error that names the call (2 ranks).

The console and the module finalize OpenSn, PETSc, and MPI themselves, after the input's objects
are destroyed. Here a groupset solved with PETSc GMRES is still alive when the input finalizes MPI,
and the input logs a message after the call. Both would call MPI after it is finalized and abort
with an unrelated message. Instead, MPI_Finalize stops the run when it begins: the console and the
module abort every rank with an error that tells the user to remove the call. The MPI launcher
chooses the exit code after an abort, so the test accepts any nonzero code. The input reports that
it reached the call before it makes it.
"""

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

if __name__ == "__main__":
    mesh = OrthogonalMeshGenerator(node_sets=[[0.1 * i for i in range(21)]]).Execute()
    mesh.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.5)
    problem = DiscreteOrdinatesProblem(
        mesh=mesh,
        num_groups=1,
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
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    Log("MPI_FINALIZE_INPUT_SOLVED 1")
    MPI.Finalize()
    Log("MPI_FINALIZE_INPUT_CONTINUED 1")
