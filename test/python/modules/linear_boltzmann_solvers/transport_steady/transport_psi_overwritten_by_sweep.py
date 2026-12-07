#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
A steady-state sweep overwrites every stored angular flux value.

Device sweep chunks do not clear the stored angular flux before a sweep, because the sweep writes
every value. This checks that claim. A pure absorber with vacuum boundaries is solved with a
uniform source, which leaves a nonzero angular flux, and then again without the source. The
exact (and discrete) solution of the second solve is zero, and a sweep with zero source and zero
inflow computes exactly zero, so the second solve stores exactly zero. A value that the second
sweep does not write keeps its nonzero value from the first solve.

PSI_NONZERO_WITH_SOURCE is 1 if max |psi| over all ranks is positive after the first solve.
PSI_MAX_WITHOUT_SOURCE and PHI_MAX_WITHOUT_SOURCE are max |psi| and max |phi| over all ranks after
the second solve, which must be exactly zero.

Options: ``use_gpus`` (default False) runs the sweeps on GPUs, ``sweep_type`` (default "AAH")
selects the sweep, and ``fused_aao_sweep`` (default False, GPU AAH only) uses the fused all-at-once
scheduler.
"""

import os
import sys

import numpy as np
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver


USE_GPUS = globals().get("use_gpus", False)
SWEEP_TYPE = globals().get("sweep_type", "AAH")
FUSED = globals().get("fused_aao_sweep", False)


def max_abs(values):
    local = float(np.max(np.abs(values))) if len(values) > 0 else 0.0
    return comm.allreduce(local, op=MPI.MAX)


if __name__ == "__main__":
    nodes = [i * 0.5 for i in range(5)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.0)

    options = {"save_angular_flux": True, "verbose_inner_iterations": False}
    if USE_GPUS and SWEEP_TYPE == "AAH":
        options["fused_aao_sweep"] = FUSED

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=2, n_azimuthal=4, scattering_order=0
                ),
                "inner_linear_method": "classic_richardson",
                "l_abs_tol": 1.0e-10,
                "l_max_its": 10,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        boundary_conditions=[
            {"name": name, "type": "vacuum"}
            for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
        ],
        options=options,
        sweep_type=SWEEP_TYPE,
        use_gpus=USE_GPUS,
    )

    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    psi_with_source = max_abs(np.asarray(problem.GetPsi()[0]))

    problem.SetVolumetricSources(clear_volumetric_sources=True)
    solver.Execute()
    psi_without_source = max_abs(np.asarray(problem.GetPsi()[0]))
    phi_without_source = max_abs(np.asarray(list(problem.GetPhiNewLocal())))

    if rank == 0:
        print(f"PSI_NONZERO_WITH_SOURCE {1 if psi_with_source > 0.0 else 0}")
        print(f"PSI_MAX_WITHOUT_SOURCE {psi_without_source:.6e}")
        print(f"PHI_MAX_WITHOUT_SOURCE {phi_without_source:.6e}")
