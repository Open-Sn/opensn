#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check group-dependent isotropic equilibrium on a hex, tet, or quad mesh.

Each flux metric is the maximum pointwise relative error over all ranks.
The balance metric divides the absolute defect by the inflow rate.
The scattering ratios are 0.99 for the default data and 0.25 for generated data.
A scaled residual of 1e-12 gives an iteration scale of 1e-12/(1-c).
This scale is 1e-10 at c = 0.99 and about 1.4e-12 at c = 0.25.
The 1e-9 threshold also covers norm conversion and lagged flux where applicable.
It reserves 4e-10 for double-precision assembly, flux sums, and MPI reductions.
"""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. At equilibrium
# the prescribed incident flux sustains the uniform solution.

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size


def MPIAllReduce(value, op):
    return MPI.COMM_WORLD.allreduce(value, op=MPI.MAX)


from pyopensn.context import Log
from pyopensn.aquad import GLCProductQuadrature2DXY, GLCProductQuadrature3DXYZ
from pyopensn.mesh import FromFileMeshGenerator, KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def load_xs(groups):
    xs = MultiGroupXS()
    if groups is None:
        xs.LoadFromOpenSn("../../../../assets/xs/diag_XS_64g_1mom_c0.99.xs")
        return xs

    # Use different total and scattering cross sections in each group.
    totals = 1 + np.arange(groups) / groups
    with TemporaryDirectory(dir=".") as directory:
        path = Path(directory) / "equilibrium.xs"
        data = [f"NUM_GROUPS {groups}", "NUM_MOMENTS 1", "SIGMA_T_BEGIN"]
        data.extend(f"{g} {sigma:.17g}" for g, sigma in enumerate(totals))
        data.extend(("SIGMA_T_END", "TRANSFER_MOMENTS_BEGIN"))
        data.extend(f"M_GFROM_GTO_VAL 0 {g} {g} {0.25 * sigma:.17g}"
                    for g, sigma in enumerate(totals))
        data.append("TRANSFER_MOMENTS_END")
        path.write_text("\n".join(data) + "\n")
        xs.LoadFromOpenSn(str(path))
    return xs


if __name__ == "__main__":
    sweep_type = globals().get("sweep_type", "CBC")
    sweep_options = ({"fused_aao_sweep": globals().get("fused", False)} if sweep_type == "AAH"
                     else {"gpu_cbc_sweep_workers": globals().get("gpu_cbc_sweep_workers", 1)})
    tetrahedra = globals().get("tetrahedra", False)
    quadrilaterals = globals().get("quadrilaterals", False)
    mesh_file = globals().get("mesh_file")
    boundaries = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    if mesh_file is not None:
        grid = FromFileMeshGenerator(filename=mesh_file).Execute()
        boundaries = ("exterior",)
    elif tetrahedra:
        grid = FromFileMeshGenerator(
            filename="../../../../assets/mesh/uncollided_cube_coarse.msh",
        ).Execute()
        grid.SetOrthogonalBoundaries()
    else:
        nodes = [0.0, 0.2, 0.5, 0.75, 1.0]
        grid = OrthogonalMeshGenerator(
            node_sets=[nodes] * (2 if quadrilaterals else 3),
            partitioner=KBAGraphPartitioner(nx=size, xcuts=[i / size for i in range(1, size)]),
        ).Execute()
    if quadrilaterals:
        boundaries = boundaries[:4]
    reflecting_boundary = globals().get("reflecting_boundary")
    if reflecting_boundary is None and globals().get("reflecting", False):
        reflecting_boundary = "ymin"
    grid.SetUniformBlockID(0)
    xs = load_xs(globals().get("groups"))
    # The cross sections include only within-group scattering. The source
    # Q_g = sigma_a,g * phi_g and isotropic inflow give uniform flux in each group.
    flux = np.arange(1, xs.num_groups + 1, dtype=float)
    split = globals().get("split")
    ranges = [(0, xs.num_groups - 1)] if split is None else [
        (0, split - 1), (split, xs.num_groups - 1)]
    quadrature_type = GLCProductQuadrature2DXY if quadrilaterals else GLCProductQuadrature3DXYZ
    quadrature = quadrature_type(n_polar=4, n_azimuthal=8, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=xs.num_groups,
        groupsets=[dict(groups_from_to=group_range, angular_quadrature=quadrature,
                        angle_aggregation_type="single" if tetrahedra else "polar",
                        inner_linear_method="petsc_gmres",
                        allow_cycles=globals().get("cycles", sweep_type == "AAH"),
                        l_abs_tol=1.e-12, l_max_its=100)
                   for group_range in ranges],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0],
                                             group_strength=(xs.sigma_a * flux).tolist())],
        boundary_conditions=[dict(name=name, type="reflecting") if name == reflecting_boundary
                             else dict(name=name, type="isotropic", group_strength=flux.tolist())
                             for name in boundaries],
        use_gpus=True, sweep_type=sweep_type,
        options=dict(save_angular_flux=True,
                     deterministic_sweeps=globals().get("deterministic", False),
                     **sweep_options),
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    shape = "TET" if tetrahedra else ("QUAD" if quadrilaterals else "HEX")
    phi_error = np.max(np.abs(np.asarray(problem.GetPhiNewLocal()).reshape(-1, xs.num_groups)
                              / flux - 1))
    errors = []
    angular_flux = problem.GetPsi()
    if len(angular_flux) != len(ranges):
        raise RuntimeError("An angular flux array is required for each groupset.")
    for data, (first, last) in zip(angular_flux, ranges):
        expected = flux[first:last + 1]
        errors.append(np.max(np.abs(np.asarray(data).reshape(-1, expected.size) / expected - 1)))
    for name, error in (("PHI", phi_error), ("PSI", np.max(errors))):
        error = MPIAllReduce(float(error) if np.isfinite(error) else float("inf"), op="max")
        if rank == 0:
            Log(f"{shape}_{name}_ERROR={error:.16e}")
    table = solver.ComputeBalanceTable()
    if rank == 0:
        Log(f"{shape}_BALANCE_ERROR={abs(table['balance']) / table['inflow_rate']:.16e}")
