#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
WGDSA and TGDSA accelerate an adjoint problem as well as the forward one (2 ranks).

A 60 cm slab holds 20 cm of aluminum between two 20 cm layers of HDPE, with 69 groups in one
groupset. The forward source is in the first group of the HDPE, and the detector is the last group
of the aluminum. The adjoint source is the detector. The cases are:
  VACUUM:     vacuum boundaries, isotropic scattering, and classic Richardson iteration.
  REFLECTING: reflecting boundaries, whose incoming angular fluxes lag, P1 scattering, and classic
              Richardson iteration.
  GMRES:      the same with PETSc GMRES, where WGDSA and TGDSA are the preconditioner.

In adjoint mode the TGDSA correction is the transpose of the forward one, so the Richardson
iterations need as many sweeps as in forward mode. The GMRES counts also depend on the sources.
  ADJ_TGDSA_UNCONVERGED: the number of solves that do not converge.
  ADJ_TGDSA_<case>_FORWARD_SWEEPS: sweeps of the forward solve.
  ADJ_TGDSA_GMRES_ADJOINT_SWEEPS: sweeps of the adjoint GMRES solve.
  ADJ_TGDSA_<case>_EXTRA_SWEEPS: adjoint sweeps minus forward sweeps, for Richardson. With the
    residual summed over the groups and the spectrum of the transposed scattering it is about 200
    for VACUUM.
  ADJ_TGDSA_DUALITY_REL_DIFF: the largest relative difference between the forward detector response
    <r, phi> and <q, phi_adj> (0 to the solver tolerances).
"""

import os
import sys

import numpy as np
from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

NUM_GROUPS = 69
HDPE, ALUMINUM = 0, 1


def load_xs(name):
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                   "../../../../assets/xs/WIMS69", name))
    return xs


def solve(grid, xs_map, boundary, order, method, adjoint, source, detector):
    """Return the solver and the volume integral of the flux in the (block, group) of detector."""
    block, group = source
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=NUM_GROUPS,
        groupsets=[
            {
                "groups_from_to": (0, NUM_GROUPS - 1),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=8, scattering_order=order),
                "inner_linear_method": method,
                "l_abs_tol": 1.0e-9,
                "l_max_its": 300,
                "apply_wgdsa": True,
                "wgdsa_l_abs_tol": 1.0e-12,
                "apply_tgdsa": True,
                "tgdsa_l_abs_tol": 1.0e-12,
            }
        ],
        xs_map=xs_map,
        volumetric_sources=[
            VolumetricSource(block_ids=[block],
                             group_strength=[float(g == group) for g in range(NUM_GROUPS)])
        ],
        boundary_conditions=[{"name": name, "type": boundary} for name in ("zmin", "zmax")],
        options={"adjoint": adjoint, "verbose_inner_iterations": False},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    block, group = detector
    ffi = FieldFunctionInterpolationVolume()
    ffi.SetOperationType("avg")
    ffi.AddFieldFunction(problem.GetScalarFluxFieldFunction()[group])
    integral = 0.0
    for zmin in (20.0,) if block == ALUMINUM else (0.0, 40.0):
        ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, zmin=zmin, zmax=zmin + 20.0))
        ffi.Execute()
        integral += 20.0 * ffi.GetValue()
    return solver, integral


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(61)]]).Execute()
    grid.SetUniformBlockID(HDPE)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=20.0, zmax=40.0), ALUMINUM, True
    )
    xs_map = [
        {"block_ids": [HDPE], "xs": load_xs("HDPE.cxs")},
        {"block_ids": [ALUMINUM], "xs": load_xs("Aluminum.cxs")},
    ]
    source, detector = (HDPE, 0), (ALUMINUM, NUM_GROUPS - 1)
    unconverged, duality = 0, []
    for name, boundary, order, method in (
        ("VACUUM", "vacuum", 0, "classic_richardson"),
        ("REFLECTING", "reflecting", 1, "classic_richardson"),
        ("GMRES", "reflecting", 1, "petsc_gmres"),
    ):
        case = (grid, xs_map, boundary, order, method)
        forward, response = solve(*case, False, source, detector)
        adjoint, adjoint_response = solve(*case, True, detector, source)
        unconverged += (not forward.IsConverged()) + (not adjoint.IsConverged())
        duality.append(abs(adjoint_response / response - 1.0))
        sweeps = forward.GetNumSweeps()
        if rank == 0:
            print(f"ADJ_TGDSA_{name}_FORWARD_SWEEPS={sweeps}")
            if name == "GMRES":
                print(f"ADJ_TGDSA_GMRES_ADJOINT_SWEEPS={adjoint.GetNumSweeps()}")
            else:
                print(f"ADJ_TGDSA_{name}_EXTRA_SWEEPS={adjoint.GetNumSweeps() - sweeps}")

    if rank == 0:
        print(f"ADJ_TGDSA_UNCONVERGED={unconverged}")
        # np.max keeps a NaN, max can drop it.
        print(f"ADJ_TGDSA_DUALITY_REL_DIFF={np.max(duality):.3e}")
