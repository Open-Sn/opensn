# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check GPU CBC restart and rebuild with nonzero lagged flux in two groupsets."""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The uniform
# solution fixes the converged flux. A restart or rebuild must recover the uninterrupted second
# pass.

import os
from pathlib import Path

import numpy as np

from mpi4py import MPI

rank, size = MPI.COMM_WORLD.rank, MPI.COMM_WORLD.size


def MPIAllReduce(value, op):
    assert op == "max"
    return MPI.COMM_WORLD.allreduce(value, op=MPI.MAX)


from pyopensn.context import Log
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.mesh import (
    ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner, OrthogonalMeshGenerator
)
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


HERE = Path(__file__).resolve().parent
FLUX = (1.0, 2.0)
TOL = 5e-10


def run(grid, reflecting, read="", write="", lagged=True, rebuild=False, passes=None):
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(str(HERE.parents[3] / "assets/xs/cbc_cycles_2g.xs"))
    quad = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=8, scattering_order=0)
    boundaries = [
        ({"name": name, "type": "reflecting"} if reflecting and name.startswith("x")
         else {"name": name, "type": "isotropic", "group_strength": list(FLUX)})
        for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    ]
    options = {
        "save_angular_flux": True,
        "verbose_inner_iterations": False,
        "verbose_outer_iterations": False,
    }
    if read:
        options["read_restart_path"] = read
    if write:
        options.update(
            restart_writes_enabled=True,
            write_restart_path=write,
            write_delayed_psi_to_restart=lagged,
        )
    xs_map = [{"block_ids": [0], "xs": xs}]
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2, sweep_type="CBC", use_gpus=True,
        groupsets=[
            {"groups_from_to": (g, g), "angular_quadrature": quad, "allow_cycles": True,
             "inner_linear_method": "classic_richardson", "l_abs_tol": 1e-12,
             "l_max_its": 100 if passes is None else 1}
            for g in range(2)
        ],
        xs_map=xs_map,
        # The fixed source is total minus in-scatter for the constant isotropic solution.
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[0.6, 2.2])],
        boundary_conditions=boundaries,
        options=options,
    )
    solver = SteadyStateSourceSolver(problem=problem,
                                     max_ags_iterations=120 if passes is None else passes,
                                     ags_tolerance=1e-12)
    solver.Initialize()
    if rebuild:
        solver.Execute()
        problem.SetXSMap(xs_map=xs_map)
    solver.Execute()
    return np.array(problem.GetPhiNewLocal(), copy=True).reshape(-1, 2), problem.GetPsi()


def group_errors(state, reference):
    phi, psi = state
    ref_phi, ref_psi = reference
    errors = []
    for g in range(2):
        delta_phi = np.max(np.abs(phi[:, g] - ref_phi[:, g]))
        delta_psi = np.max(np.abs(psi[g] - ref_psi[g]))
        error = float(np.maximum(delta_phi, delta_psi))
        errors.append(MPIAllReduce(error if np.isfinite(error) else np.inf, "max"))
    return errors


def exact_error(state):
    phi, psi = state
    exact = np.broadcast_to(FLUX, phi.shape), [np.full_like(psi[g], FLUX[g]) for g in range(2)]
    return group_errors(state, exact)


def reflecting_grid():
    grid = OrthogonalMeshGenerator(
        node_sets=[[0.0, 0.5, 1.0], [0.0, 1.0], [0.0, 1.0]],
        partitioner=KBAGraphPartitioner(nx=2, xcuts=[0.5]),
    ).Execute()
    grid.SetUniformBlockID(0)
    return grid


if __name__ == "__main__":
    # Use the fixture's source revision to regenerate it with device CBC.
    if os.environ.get("CBC_WRITE_LEGACY_FIXTURE") == "1":
        errors = exact_error(run(reflecting_grid(), True, write="reflecting"))
        assert all(error < TOL for error in errors), errors
    else:
        assert size in (1, 2)
        partitioner = (KBAGraphPartitioner() if size == 1
                       else KBAGraphPartitioner(ny=2, ycuts=[0.6]))
        grid = ExtruderMeshGenerator(
            inputs=[FromFileMeshGenerator(filename=str(HERE / "cbc_distributed_cycle.obj"))],
            layers=[{"z": 0.25, "n": 1}],
            partitioner=partitioner,
        ).Execute()
        grid.SetOrthogonalBoundaries()
        grid.SetUniformBlockID(0)

        errors = exact_error(run(grid, False))
        assert all(error < TOL for error in errors), errors
        max_error = max(errors)

        # Two across-groupset passes give the reference for a stop after the first pass.
        reference = run(grid, False, passes=2)
        run(grid, False, write="cyclic", passes=1)
        resumed = run(grid, False, read="cyclic", passes=1)
        errors = group_errors(resumed, reference)
        if rank == 0:
            Log(f"One-pass restart max error: {max(errors):.6e}")
        assert all(error < TOL for error in errors), ("checkpoint", errors)
        max_error = max(max_error, max(errors))

        # Rebuild the live problem after its first pass. Advance without reading a file.
        rebuilt = run(grid, False, rebuild=True, passes=1)
        errors = group_errors(rebuilt, reference)
        if rank == 0:
            Log(f"One-pass rebuild max error: {max(errors):.6e}")
        assert all(error < TOL for error in errors), ("full rebuild", errors)
        max_error = max(max_error, max(errors))

        run(grid, False, write="no_lag", lagged=False, passes=1)
        missing = group_errors(run(grid, False, read="no_lag", passes=1), reference)
        assert all(error > 1e-3 for error in missing), missing

        if size == 2:
            legacy = HERE / "cbc_device_restart_legacy" / "reflecting"
            errors = exact_error(run(reflecting_grid(), True, read=str(legacy), passes=1))
            assert all(error < TOL for error in errors), errors
            max_error = max(max_error, max(errors))

        if rank == 0:
            Log(f"CBC_RESTART_MAX_ERROR={max_error:.16e}")
