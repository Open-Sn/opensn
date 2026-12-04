#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D one-group WGDSA test of one void material that fills disconnected regions of different sizes.
SDM: PWLD.

A 40 cm square of a material with sigma_t = 1/cm and scattering ratio 0.9999 holds a 12 cm square
void cavity at its center and twelve void slits, 10 cm long and 0.1 cm wide, to its right. Every
void cell uses the same material, and every boundary is vacuum. The cavity has V / S = 3 cm and
each slit 1 / 20.2 cm. Taken over the whole material, V / S is 0.54 cm, too small for the cavity:
source iteration with WGDSA then diverges. WGDSA uses the largest V / S of the material's connected
regions, 3 cm, in every region of the material, and converges in 20 to 25 iterations on 1 to 8
ranks.

On 4 ranks the cavity is split between partitions, so its region is joined across ranks.

Checks:
  WGS status: converged within the within-group iteration limit (parameter wgs_max_its).
  BALANCE_REL: |production - absorption - net outflow| / production.
"""

import os
import sys

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLCProductQuadrature2DXY
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
    from pyopensn.logvol import RPPLogicalVolume

if __name__ == "__main__":

    wgs_max_its = globals().get("wgs_max_its", 1000)

    slit_y = [2.0 + 3.0 * j for j in range(12)]
    nodes = sorted({0.5 * i for i in range(81)} | {y + 0.1 for y in slit_y})
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=14.0, xmax=26.0, ymin=14.0, ymax=26.0, infz=True), 1, True
    )
    for y in slit_y:
        grid.SetBlockIDFromLogicalVolume(
            RPPLogicalVolume(xmin=28.0, xmax=38.0, ymin=y, ymax=y + 0.1, infz=True), 1, True
        )

    scatterer = MultiGroupXS()
    scatterer.CreateSimpleOneGroup(1.0, 0.9999)
    void = MultiGroupXS()
    void.CreateSimpleOneGroup(0.0, 0.0)

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DXY(
                    n_polar=2, n_azimuthal=8, scattering_order=0
                ),
                "inner_linear_method": "classic_richardson",
                "l_abs_tol": 1.0e-8,
                "l_max_its": wgs_max_its,
                "apply_wgdsa": True,
                "wgdsa_l_abs_tol": 1.0e-8,
                "wgdsa_l_max_its": 500,
            },
        ],
        xs_map=[{"block_ids": [0], "xs": scatterer}, {"block_ids": [1], "xs": void}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    table = solver.ComputeBalanceTable()
    if rank == 0:
        net_outflow = table["outflow_rate"] - table["inflow_rate"]
        residual = table["production_rate"] - table["absorption_rate"] - net_outflow
        print(f"BALANCE_REL={abs(residual) / table['production_rate']:.6e}")
