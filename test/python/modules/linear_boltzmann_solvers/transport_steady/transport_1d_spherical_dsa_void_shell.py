#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
1D spherical one-group WGDSA test of a void shell between two scattering regions.
SDM: PWLD.

A sphere of radius 30 cm holds a scatterer with sigma_t = 1/cm and scattering ratio 0.9999, except
for a void shell between r = 12 cm and r = 18 cm. The source is in the inner scatterer, and the
outer boundary is vacuum. Both walls of the shell border the scatterer, so its volume-to-surface
ratio is V / S = (18^3 - 12^3) / (3 (12^2 + 18^2)) = 2.92308 cm. WGDSA uses this diffusion
coefficient in the void, and source iteration converges in 12 iterations on 1 to 4 ranks. Measured
with the slab length of the shell over the area of its spherical walls, V / S would be 1/length
(0.0011 for a 1 cm shell), and the iteration diverges. With dsa_void_sigma_tr = 0, the bounded
coefficient 1/(3e-12) takes 18 iterations.

On 2 ranks the shell is split between partitions, so its region is joined across ranks.

Checks:
  WGS status: converged within the within-group iteration limit (parameter wgs_max_its).
  BALANCE_REL: |production - absorption - net outflow| / production.
"""

import os
import sys

from mpi4py import MPI
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLProductQuadrature1DSpherical
    from pyopensn.solver import DiscreteOrdinatesCurvilinearProblem, SteadyStateSourceSolver
    from pyopensn.logvol import RPPLogicalVolume

if __name__ == "__main__":

    wgs_max_its = globals().get("wgs_max_its", 1000)

    nodes = [0.25 * i for i in range(121)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes], coord_sys="spherical").Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(zmin=12.0, zmax=18.0, infx=True, infy=True), 1, True
    )

    scatterer = MultiGroupXS()
    scatterer.CreateSimpleOneGroup(1.0, 0.9999)
    void = MultiGroupXS()
    void.CreateSimpleOneGroup(0.0, 0.0)

    problem = DiscreteOrdinatesCurvilinearProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLProductQuadrature1DSpherical(n_polar=8, scattering_order=0),
                "inner_linear_method": "classic_richardson",
                "l_abs_tol": 1.0e-8,
                "l_max_its": wgs_max_its,
                "apply_wgdsa": True,
                "wgdsa_l_abs_tol": 1.0e-10,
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
