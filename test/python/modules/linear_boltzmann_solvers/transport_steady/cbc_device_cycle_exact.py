# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check an exact affine solution through split ordinary and lagged face messages.

For unit total cross section, phi = a + b*x and psi = phi - b*omega_x.
The volumetric source equals phi. Inflow and reflecting faces preserve the
exact angular solution at each node.
"""

import os
from pathlib import Path
import re
from tempfile import TemporaryFile

import numpy as np

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank


def MPIBarrier():
    MPI.COMM_WORLD.Barrier()


def MPIAllReduce(value, op="sum"):
    return MPI.COMM_WORLD.allreduce(value, op={"sum": MPI.SUM, "max": MPI.MAX}[op])


from pyopensn.context import Log
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.math import AngularFluxFunction, Vector3, VectorSpatialFunction
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def point_value(field, xyz):
    point = FieldFunctionInterpolationPoint()
    point.SetPointOfInterest(Vector3(*xyz))
    point.AddFieldFunction(field)
    point.Execute()
    return point.GetPointValue()


SPLIT_GROUPS = 48
# Absorption damps lagged and reflected flux. Opposing reflecting faces are 0.25 apart, so each
# iteration multiplies the change by at most exp(-0.25) = 0.78. The changes after the last one,
# 1e-12, add up to less than 5e-12.
# The limit also allows for the lagged faces inside the cell pairs and for round-off.
SPLIT_TOL = 1e-10


def split_grid():
    # Each polygon pair has two shared faces. The lower pair crosses the rank boundary.
    vertices = [(0.5, 0.5), (0.75, 0.5), (0.625, 0.6), (0.75, 0.75), (0.5, 0.75)]
    mesh = Path("cbc_split_cycles.obj")
    if rank == 0:
        lines = ["o SplitCycles"]
        for shift in (0.0, 1.0):
            lines.extend(f"v {x} {y + shift} 0" for x, y in vertices)
        lines.extend(("f 2 3 1", "f 1 3 2 4 5", "f 7 8 6", "f 6 8 7 9 10"))
        mesh.write_text("\n".join(lines) + "\n")
    MPIBarrier()
    grid = ExtruderMeshGenerator(
        inputs=[FromFileMeshGenerator(filename=str(mesh))],
        layers=[dict(z=0.25, n=1)],
        partitioner=KBAGraphPartitioner(ny=2, ycuts=[0.6]),
    ).Execute()
    grid.SetUniformBlockID(0)
    return grid


def split_solver(grid, xs, quad, boundaries=(), sources=(), probe=False):
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=SPLIT_GROUPS, sweep_type="CBC", use_gpus=True,
        groupsets=[dict(groups_from_to=(0, SPLIT_GROUPS - 1), angular_quadrature=quad,
                        angle_aggregation_type="single", allow_cycles=True,
                        inner_linear_method="classic_richardson", l_abs_tol=1e-12,
                        l_max_its=1 if probe else 200)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=list(sources), boundary_conditions=list(boundaries),
        options=dict(save_angular_flux=not probe, max_mpi_message_size=1024,
                     verbose_inner_iterations=probe),
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    return problem, solver


def spatial_lag_count(solver):
    count = 0
    if rank == 0:
        with TemporaryFile() as log, os.fdopen(os.dup(1), "wb") as stdout:
            os.dup2(log.fileno(), 1)
            try:
                solver.Execute()
            finally:
                os.dup2(stdout.fileno(), 1)
            log.seek(0)
            output = log.read()
            stdout.write(output)
        counts = re.findall(rb"lagged_unknowns\s*=\s*(\d+)", output)
        count = int(counts[0]) if len(counts) == 1 else -1
    else:
        solver.Execute()
    return MPIAllReduce(count, "sum")


def solve_split():
    if size != 2:
        raise RuntimeError("This two-partition fixture requires two ranks")
    grid = split_grid()
    xs_path = Path("cbc_split_absorber.xs")
    if rank == 0:
        totals = "\n".join(f"{g} 1" for g in range(SPLIT_GROUPS))
        xs_path.write_text(f"NUM_GROUPS {SPLIT_GROUPS}\nNUM_MOMENTS 1\n"
                           f"SIGMA_T_BEGIN\n{totals}\nSIGMA_T_END\n")
    MPIBarrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(str(xs_path))
    quad = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=16, scattering_order=0)
    omegas = np.array([(w.x, w.y, w.z) for w in quad.omegas])
    weights = np.asarray(quad.weights)
    if not (abs(weights.sum() - 1) < 2e-14 and np.max(np.abs(weights @ omegas)) < 2e-14):
        raise RuntimeError("Expected unit quadrature weight and zero first moment")

    # Opposite signs on the two shared faces give one cut in each pair.
    normals = np.array([[0.1, 0.125, 0.0], [-0.1, 0.125, 0.0]])
    signs = omegas @ normals.T
    directions_with_cuts = np.count_nonzero(signs[:, 0] * signs[:, 1] < 0)
    expected_lag = 2 * 4 * SPLIT_GROUPS * directions_with_cuts
    probe_problem, probe_solver = split_solver(grid, xs, quad, probe=True)
    lag = spatial_lag_count(probe_solver)
    if lag != expected_lag or lag <= 0:
        raise RuntimeError(f"Expected {expected_lag} positive lagged DOFs, got {lag}")
    del probe_solver, probe_problem

    # With unit absorption, psi = a + b*x - b*omega_x and Q = a + b*x.
    # Reflection on the other planes preserves omega_x.
    groups = np.arange(SPLIT_GROUPS)
    intercept = 1.0 + 0.02 * groups
    slope = 0.3 + 0.01 * groups
    boundaries = []
    planes = {"x": (0.5, 0.75), "y": (0.5, 0.75, 1.5, 1.75), "z": (0.0, 0.25)}
    for axis, positions in planes.items():
        for i, position in enumerate(positions):
            name = f"{axis}{i}"
            bounds = {f"inf{other}": True for other in planes if other != axis}
            bounds.update({f"{axis}min": position - 1e-9, f"{axis}max": position + 1e-9})
            grid.SetBoundaryIDFromLogicalVolume(RPPLogicalVolume(**bounds), name)
            if axis == "x":
                def incoming(g, angle, x=position):
                    return intercept[g] + slope[g] * (x - omegas[angle, 0])
                boundaries.append(dict(name=name, type="arbitrary",
                                       function=AngularFluxFunction(incoming)))
            else:
                boundaries.append(dict(name=name, type="reflecting"))

    def source(position, components):
        return list(intercept + slope * position.x)

    sources = [VolumetricSource(block_ids=[0], func=VectorSpatialFunction(source))]
    problem, solver = split_solver(grid, xs, quad, boundaries, sources)
    solver.Execute()

    # The two extruded pairs have 12, 8 and 12 nodes at these x coordinates.
    exact_phi = intercept + np.array([0.5, 0.625, 0.75])[:, None] * slope
    scalar = np.asarray(problem.GetPhiNewLocal())
    num_groups, remainder = divmod(MPIAllReduce(int(scalar.size), "sum"), 32)
    if num_groups != SPLIT_GROUPS or remainder != 0:
        raise RuntimeError("Unexpected split scalar flux dimensions")
    phi = scalar.reshape(-1, num_groups)
    psi, = problem.GetPsi()
    psi = psi.reshape(len(phi), len(omegas), num_groups)
    node_x = np.argmin(np.abs(phi[:, :1] - exact_phi[:, 0]), axis=1)
    counts = [MPIAllReduce(int(np.count_nonzero(node_x == i)), "sum") for i in range(3)]
    expected_phi = exact_phi[node_x]
    expected_psi = expected_phi[:, None, :] - omegas[None, :, :1] * slope
    delta = np.maximum(np.max(np.abs(phi - expected_phi)), np.max(np.abs(psi - expected_psi)))
    fields = problem.GetScalarFluxFieldFunction()
    for y in (0.53, 0.70, 1.53, 1.70):
        x = 0.63
        for g in (0, num_groups - 1):
            expected = intercept[g] + slope[g] * x
            delta = np.maximum(delta, abs(point_value(fields[g], (x, y, 0.1)) - expected))
    error = MPIAllReduce(float(delta) if np.isfinite(delta) else float("inf"), "max")
    if rank == 0:
        Log(f"CBC_SPLIT_GROUPS {num_groups}")
        Log(f"CBC_SPLIT_SPATIAL_LAG {lag}")
        Log(f"CBC_SPLIT_FLUX_ERROR {error:.12e}")
    if not error < SPLIT_TOL:
        raise RuntimeError(f"Split flux error {error} exceeds tolerance")
    if counts != [12, 8, 12]:
        raise RuntimeError(f"Unexpected split node counts {counts}")
    if not solver.IsConverged():
        raise RuntimeError("Split CBC solve did not converge")


if __name__ == "__main__":
    solve_split()
