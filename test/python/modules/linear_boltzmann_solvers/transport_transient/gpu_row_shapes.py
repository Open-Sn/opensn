# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check collision and streaming terms in GPU sweeps on uniform meshes.

An absorber with constant sources and matching incident flux has zero streaming
residual. Its scalar flux is Q/sigma in steady state. With zero initial flux,
one theta step has stage flux Q/(sigma + 1/(v*theta*dt)) and endpoint flux
phi_stage/theta. The incident isotropic flux is prescribed at the stage.

With vacuum boundaries, a localized source and scattering give spatially and
angularly varying fluxes. Compare both nodal fluxes against the host AAH sweep
using the same mesh, quadrature, and time discretization.
"""

# The meshes have no cell cycles and the input runs on one rank, so no sweep lags flux and the
# solves differ only by the solver tolerance and round-off. The uniform solution is exact and checks
# both sweeps independently of their comparison.

from pathlib import Path

import numpy as np
from mpi4py import MPI

from pyopensn.aquad import GLCProductQuadrature2DXY, GLCProductQuadrature3DXYZ
from pyopensn.context import Log, SetVerbosityLevel
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import FromFileMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def load_xs(sigma, inv_v, scattering):
    path = Path("row_shapes_generated.xs")
    try:
        with path.open("w") as stream:
            stream.write(f"NUM_GROUPS {len(sigma)}\nNUM_MOMENTS 1\n")
            for name, values in (("SIGMA_T", sigma), ("INV_VELOCITY", inv_v)):
                stream.write(f"{name}_BEGIN\n")
                for g, value in enumerate(values):
                    stream.write(f"{g} {value:.17g}\n")
                stream.write(f"{name}_END\n")
            if scattering:
                stream.write("TRANSFER_MOMENTS_BEGIN\n")
                for g in range(len(sigma)):
                    stream.write(f"M_GFROM_GTO_VAL 0 {g} {g} 0.15\n")
                    if g + 1 < len(sigma):
                        stream.write(f"M_GFROM_GTO_VAL 0 {g} {g + 1} 0.05\n")
                stream.write("TRANSFER_MOMENTS_END\n")
        xs = MultiGroupXS()
        xs.LoadFromOpenSn(str(path))
        return xs
    finally:
        path.unlink(missing_ok=True)


def solve(shape, groups, transient, use_gpus, sweep, fused, spatially_varying):
    sigma = np.linspace(1.0, 2.0, groups)
    inv_v = np.linspace(0.5, 2.0, groups)
    source = np.linspace(0.25, 1.0, groups)
    theta, dt = 0.5, 0.1
    tau = inv_v / (theta * dt) if transient else 0.0
    stage = source / (sigma + tau)
    expected = stage / theta if transient else stage

    meshes = {"triangle": "cbcd_arrival_strip.obj", "wedge": "fuel_wedge.e",
              "pyramid": "fuel_pyramid.e"}
    grid = FromFileMeshGenerator(filename=f"../../../../assets/mesh/{meshes[shape]}").Execute()
    grid.SetUniformBlockID(0)
    grid.SetUniformBoundaryID("outside")
    xs = load_xs(sigma, inv_v, spatially_varying)
    xs_blocks = [0]
    source_block = 0
    boundaries = [dict(name="outside", type="isotropic", group_strength=stage.tolist())]
    if spatially_varying:
        xmax = 1.5 if shape == "triangle" else 0.0
        grid.SetBlockIDFromLogicalVolume(
            RPPLogicalVolume(xmin=-1.0, xmax=xmax, infy=True, infz=True), 1, True
        )
        xs_blocks.append(1)
        source_block = 1
        boundaries = [dict(name="outside", type="vacuum")]

    quad_type = GLCProductQuadrature2DXY if shape == "triangle" else GLCProductQuadrature3DXYZ
    quad = quad_type(n_polar=2, n_azimuthal=4, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=groups, use_gpus=use_gpus, sweep_type=sweep, time_dependent=transient,
        groupsets=[dict(groups_from_to=(0, groups - 1), angular_quadrature=quad,
                        allow_cycles=sweep == "AAH", inner_linear_method="petsc_gmres",
                        l_abs_tol=1e-14, l_max_its=100)],
        xs_map=[dict(block_ids=xs_blocks, xs=xs)],
        volumetric_sources=[
            VolumetricSource(block_ids=[source_block], group_strength=source.tolist())
        ],
        boundary_conditions=boundaries,
        options=dict(fused_aao_sweep=fused, save_angular_flux=True, verbose_inner_iterations=False,
                     verbose_outer_iterations=False),
    )
    if transient:
        solver = TransientSolver(problem=problem, dt=dt, theta=theta, initial_state="zero",
                                 ags_tolerance=1e-14, verbose=False)
        solver.Initialize()
        solver.Advance()
        if not solver.IsConverged():
            raise RuntimeError("The transient row-shape solve did not converge.")
    else:
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
        if not solver.IsConverged():
            raise RuntimeError("The steady row-shape solve did not converge.")

    phi = np.array(problem.GetPhiNewLocal()).reshape(-1, groups)
    psi = np.array(problem.GetPsi()[0]).reshape(-1, groups)
    if spatially_varying:
        return phi, psi

    balance = solver.ComputeBalanceTable()
    if transient:
        relative_balance = abs(balance["inventory_residual"] / balance["actual_inventory_change"])
    else:
        total_source = balance["production_rate"] + balance["inflow_rate"]
        relative_balance = abs(balance["balance"]) / total_source
    errors = (np.max(np.abs(phi / expected - 1.0)),
              np.max(np.abs(psi * sum(quad.weights) / expected - 1.0)),
              relative_balance)
    if not np.isfinite(errors).all():
        raise RuntimeError("The row-shape solve produced nonfinite results.")
    return max(errors)


def check():
    shape = globals()["shape"]
    sweep = globals()["sweep_type"]
    fused = globals().get("fused_aao_sweep", False)
    transient = globals()["transient"]
    groups = globals()["groups"]
    SetVerbosityLevel(1)
    constant_error = solve(shape, groups, transient, True, sweep, fused, False)
    if MPI.COMM_WORLD.rank == 0:
        Log(f"GPU_ROW_SHAPE_RELERR {constant_error:.12e}")

    # The 64-group case allows full rows, while 63 groups require padding.
    # Keep one group for fixed 5-DOF CBC dispatch.
    group_counts = (groups,) if groups == 1 else (64, 63)
    for count in group_counts:
        reference = solve(shape, count, transient, False, "AAH", False, True)
        actual = solve(shape, count, transient, True, sweep, fused, True)
        scale = np.max(np.abs(reference[0]), axis=0)
        if np.any(np.ptp(reference[0], axis=0) < 0.01 * scale) or np.any(scale == 0.0):
            raise RuntimeError("The host reference must vary spatially in every group.")

        # Normalize each group's nodal infinity norm by its peak flux so
        # nodes near vacuum do not amplify round-off. The 1e-14 absolute
        # solve tolerance leaves room for the different sweep arithmetic
        # and the smaller transient fluxes at a relative tolerance of 1e-10.
        errors = [
            np.max(np.max(np.abs(gpu - cpu), axis=0) / np.max(np.abs(cpu), axis=0))
            for cpu, gpu in zip(reference, actual)
        ]
        if not np.isfinite(errors).all():
            raise RuntimeError("The host/device flux comparison produced nonfinite results.")
        if MPI.COMM_WORLD.rank == 0:
            Log(f"GPU_ROW_SHAPE_SPATIAL_{count} {max(errors):.12e}")


if __name__ == "__main__":
    check()
