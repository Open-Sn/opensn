# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A BDF2 restart remains readable when the final callback adds a family."""

import os

import numpy as np
from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


h = 0.25
stop = 3 * h
grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.25, 0.5, 0.75, 1.0]]).Execute()
grid.SetUniformBlockID(0)


def material(count):
    folder = os.path.join(os.path.dirname(__file__), "../../../../assets/xs")
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(os.path.join(folder, f"xs1g_delayed_crit_{count}p.cxs"))
    return [dict(block_ids=[0], xs=xs)]


def problem(mapping, **restart):
    quad = GLProductQuadrature1DSlab(n_polar=2, scattering_order=0)
    return DiscreteOrdinatesProblem(
        mesh=grid, num_groups=1, time_dependent=True,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1.0e-13)],
        xs_map=mapping,
        boundary_conditions=[dict(name=k, type="reflecting") for k in ("zmin", "zmax")],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        options=dict(use_precursors=True, save_angular_flux=True, verbose_inner_iterations=False,
                     **restart),
    )


def solver(phys, final_time):
    obj = TransientSolver(problem=phys, dt=h, stop_time=final_time, time_scheme="bdf2",
                          initial_state="existing", verbose=False)
    obj.Initialize()
    return obj


new_map = material(2)
writer = problem(material(1), restart_writes_enabled=True, write_restart_path="families")
original = solver(writer, stop)


def add_family():
    if writer.GetTime() == stop:
        writer.SetXSMap(xs_map=new_map)


original.SetPostAdvanceCallback(add_family)
original.Execute()
# Restart in memory with a fresh solver. Its first step uses backward Euler.
fresh = solver(writer, stop + 2 * h)
reader = problem(new_map, read_restart_path="families")
resumed = solver(reader, stop + 2 * h)
error = 0.0
for i in range(2):
    fresh.Advance()
    resumed.Advance()
    difference = np.asarray(writer.GetPhiNewLocal()) - np.asarray(reader.GetPhiNewLocal())
    time_error = abs(reader.GetTime() - stop - (i + 1) * h)
    error = max(error, float(np.max(np.abs(difference))), time_error)
if not all(s.IsConverged() for s in (original, fresh, resumed)):
    raise RuntimeError("Transport iteration did not converge")
error = MPI.COMM_WORLD.allreduce(error, op=MPI.MAX)
if MPI.COMM_WORLD.rank == 0:
    print(f"FAMILY_RESTART_ERROR={error:.12e}")
