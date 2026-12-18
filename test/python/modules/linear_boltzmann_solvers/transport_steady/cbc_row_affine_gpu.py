#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check every direction and node of an exact affine flux in device AAH and CBC.

With absorption only, let phi_g = a_g + b_g*x and Q_g = sigma_g*phi_g.
Then psi_g = phi_g - b_g*omega_x/sigma_g solves the transport equation.
The flux is affine in space, so the PWLD basis represents it exactly.
Reflection on the transverse faces preserves omega_x and the exact trace.

The flux metrics use maximum pointwise relative error over both ranks.
The balance metric divides the absolute defect by production plus inflow.
The scattering ratio is zero. The 1e-13 residual tolerance allows
about 1e-10 after conversion from the global residual norm.
The 1e-9 limit permits another 8e-10 for transport of reflected errors
and 1e-10 for double-precision arithmetic and MPI reductions.
"""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The affine
# solution fixes the angular flux at every node.

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size


def MPIAllReduce(value, op):
    return MPI.COMM_WORLD.allreduce(value, op=MPI.MAX)


from pyopensn.aquad import GLCProductQuadrature2DXY, GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.math import AngularFluxFunction, VectorSpatialFunction
from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def make_xs(total):
    with TemporaryDirectory(dir=".") as directory:
        path = Path(directory) / "absorption.xs"
        lines = [f"NUM_GROUPS {len(total)}", "NUM_MOMENTS 1", "SIGMA_T_BEGIN"]
        lines.extend(f"{g} {sigma}" for g, sigma in enumerate(total))
        lines.append("SIGMA_T_END")
        path.write_text("\n".join(lines) + "\n")
        xs = MultiGroupXS()
        xs.LoadFromOpenSn(str(path))
    return xs


if __name__ == "__main__":
    if size != 2:
        raise RuntimeError("The affine row test requires two ranks.")

    quadrilateral = globals().get("quadrilaterals", False)
    node_sets = [[0.0, 1.0], [0.0, 0.5, 1.0]]
    if not quadrilateral:
        node_sets.append([0.0, 1.0])
    grid = OrthogonalMeshGenerator(
        node_sets=node_sets, partitioner=KBAGraphPartitioner(ny=2, ycuts=[0.5])
    ).Execute()
    grid.SetUniformBlockID(0)

    # Each rank owns one cell. Each plane lists its four nodes in mesh order.
    node_x = np.tile([0.0, 1.0, 1.0, 0.0], 1 if quadrilateral else 2)
    quadrature_type = GLCProductQuadrature2DXY if quadrilateral else GLCProductQuadrature3DXYZ
    quadrature = quadrature_type(n_polar=4, n_azimuthal=8, scattering_order=0)
    omega_x = np.asarray([omega.x for omega in quadrature.omegas])
    weights = np.asarray(quadrature.weights)
    if abs(weights.sum() - 1.0) > 2e-14 or abs(weights @ omega_x) > 2e-14:
        raise RuntimeError("The reference requires unit weight and zero mean omega_x.")

    groups = np.arange(7)
    intercept = 1.0 + groups / 4
    slope = 0.5 + groups / 16
    total = 3.0 + groups / 8

    def source(position, components):
        return list(total * (intercept + slope * position.x))

    boundaries = []
    for name, x in (("xmin", 0.0), ("xmax", 1.0)):
        def incoming(group, angle, position=x):
            return intercept[group] + slope[group] * (position - omega_x[angle] / total[group])

        boundaries.append(dict(name=name, type="arbitrary", function=AngularFluxFunction(incoming)))
    transverse = ("ymin", "ymax") if quadrilateral else ("ymin", "ymax", "zmin", "zmax")
    boundaries.extend(dict(name=name, type="reflecting") for name in transverse)

    sweep_type = globals().get("sweep_type", "CBC")
    options = {"save_angular_flux": True}
    if sweep_type == "AAH":
        options["fused_aao_sweep"] = globals().get("fused", False)
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=len(groups), sweep_type=sweep_type, use_gpus=True,
        groupsets=[dict(groups_from_to=(0, len(groups) - 1), angular_quadrature=quadrature,
                        angle_aggregation_type="polar", allow_cycles=sweep_type == "AAH",
                        inner_linear_method="petsc_gmres", l_abs_tol=1e-13, l_max_its=100)],
        xs_map=[dict(block_ids=[0], xs=make_xs(total))],
        volumetric_sources=[VolumetricSource(block_ids=[0], func=VectorSpatialFunction(source))],
        boundary_conditions=boundaries,
        options=options,
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    exact_phi = intercept + node_x[:, None] * slope
    exact_psi = exact_phi[:, None, :] - omega_x[None, :, None] * slope / total
    phi = np.asarray(problem.GetPhiNewLocal()).reshape(exact_phi.shape)
    psi, = problem.GetPsi()
    psi = psi.reshape(exact_psi.shape)
    table = solver.ComputeBalanceTable()
    total_in = table["production_rate"] + table["inflow_rate"]
    metrics = (np.max(np.abs(phi / exact_phi - 1)), np.max(np.abs(psi / exact_psi - 1)),
               abs(table["balance"]) / total_in)
    errors = [MPIAllReduce(float(value) if np.isfinite(value) else float("inf"), "max")
              for value in metrics]
    if rank == 0:
        for name, error in zip(("PHI", "PSI", "BALANCE"), errors):
            Log(f"{sweep_type}_AFFINE_{name}_ERROR={error:.16e}")
    if not solver.IsConverged() or max(errors) > 1e-9:
        raise RuntimeError("The row sweep differs from the exact affine solution.")
