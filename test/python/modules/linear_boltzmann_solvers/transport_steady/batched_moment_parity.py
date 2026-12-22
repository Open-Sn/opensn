#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Compare every P3 flux moment and saved angular flux with CPU AAH, and check balance.

The two-group case exercises a second groupset with a nonzero base. The 3D case
has anisotropic scattering, so higher moments feed back into the source. A
reflecting face and vacuum leakage break isotropy in all three problems. The
charged-particle problem also transfers flux across a partial energy tile.
With GMRES converged to 1e-12, the 1e-9 tolerance
allows for iterative error and differences in summation order.
"""

from pathlib import Path
import sys

from mpi4py import MPI
import numpy as np

sys.path.append(str(Path(__file__).absolute().parents[5]))
from pyopensn.aquad import GLCProductQuadrature2DXY, GLCProductQuadrature3DXYZ
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def solve(grid, xs, quadrature, ranges, csda, gpu):
    groups = ranges[-1][1] + 1
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=groups,
        groupsets=[
            {"groups_from_to": span, "angular_quadrature": quadrature,
             "angle_aggregation_type": "single", "inner_linear_method": "petsc_gmres",
             "l_abs_tol": 1.0e-12, "l_max_its": 200}
            for span in ranges
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[
            VolumetricSource(block_ids=[0], group_strength=[1.0] + [0.0] * (groups - 1))
        ],
        boundary_conditions=[{"name": "xmin", "type": "reflecting"}],
        use_gpus=gpu,
        options={"csda_enabled": csda, "fused_aao_sweep": gpu, "save_angular_flux": True},
    )
    solver = SteadyStateSourceSolver(problem=problem, compute_balance=True)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("The transport solve did not converge.")
    balance = solver.ComputeBalanceTable()
    residual = (max(abs(balance["csda_particle_balance"]), abs(balance["csda_energy_balance"]))
                if csda else abs(balance["balance"]))
    phi = np.array(problem.GetPhiNewLocal())
    psi = np.concatenate(problem.GetPsi())
    if not np.isfinite(residual):
        raise RuntimeError("Nonfinite balance residual.")
    return phi, psi, residual


def relative_error(reference, value):
    comm = MPI.COMM_WORLD
    valid = (reference.shape == value.shape and np.isfinite(value).all()
             and np.isfinite(reference).all())
    if not comm.allreduce(bool(valid), op=MPI.LAND):
        raise RuntimeError("Mismatched or nonfinite fluxes.")
    scale = comm.allreduce(float(np.max(np.abs(reference), initial=0.0)), op=MPI.MAX)
    if scale == 0.0:
        raise RuntimeError("Unexpected zero flux.")
    diff = float(np.max(np.abs(reference - value), initial=0.0))
    return comm.allreduce(diff, op=MPI.MAX) / scale


if __name__ == "__main__":
    assets = Path(__file__).absolute().parents[4] / "assets" / "xs"
    for label, dim, length, ranges, library in (
        ("SPLIT", 2, 1.0, [(0, 0), (1, 1)], "simple_2g_downscatter_td.cxs"),
        ("P3", 3, 0.006, [(0, 0)], "xs1g_forward_peaked_p3.xs"),
        ("CSDA", 2, 1.0, [(0, 2)], "cepxs_synthetic_csda_3g.bxslib"),
    ):
        nodes = [length * i / 4.0 for i in range(5)]
        mesh = OrthogonalMeshGenerator(node_sets=[nodes] * dim).Execute()
        mesh.SetUniformBlockID(0)
        material = MultiGroupXS()
        charged = label == "CSDA"
        if charged:
            material.LoadFromCEPXS(str(assets / library), material_id=0, csda_format=True)
        else:
            material.LoadFromOpenSn(str(assets / library))
        quad_type = GLCProductQuadrature2DXY if dim == 2 else GLCProductQuadrature3DXYZ
        quad = quad_type(n_polar=4, n_azimuthal=8, scattering_order=3)
        cpu = solve(mesh, material, quad, ranges, charged, False)
        device = solve(mesh, material, quad, ranges, charged, True)
        phi_error = relative_error(cpu[0], device[0])
        psi_error = relative_error(cpu[1], device[1])
        if MPI.COMM_WORLD.rank == 0:
            print(f"{label}_PHI_ERROR={phi_error:.12e}")
            print(f"{label}_PSI_ERROR={psi_error:.12e}")
            print(f"{label}_BALANCE={max(cpu[2], device[2]):.12e}")
