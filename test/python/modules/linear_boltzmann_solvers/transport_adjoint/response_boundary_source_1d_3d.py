#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Adjoint response to an isotropic boundary source in 1D and 3D (option ``dim`` = 1 or 3).

response_2d_boundary_source.py covers 2D, where the quadrature holds only Omega_z > 0 and opposite
directions are paired in the plane. This test covers the other two pairings: (Ox, Oy, -Oz) for 1D
slab quadratures and -Omega in 3D.

The forward problem is driven only by an isotropic incoming flux psi_b = 1 on the lower boundary of
the first axis (zmin in 1D, xmin in 3D), with vacuum elsewhere, and its response is

    R_fwd = int_B sigma_d phi dV

for a detector box B away from that boundary. The adjoint problem has the source sigma_d in B and
vacuum boundaries. By forward-adjoint duality the same response is

    R_adj = W sum_{n: Omega_n . n_b < 0} w_n |Omega_n . n_b| int_boundary psi_b psi_adj_n dA,

which ResponseEvaluator.EvaluateResponse computes from the stored adjoint angular flux at the
incoming directions. For the upwind DFEM discretization this is the boundary term of the discrete
adjoint identity, so the two values agree to the solver tolerance (1e-13).

The medium has P1 scattering, with a denser block between the boundary and the detector that
covers part of the cross section in 3D.
  BNDRY_SRC_REL_DIFF: |R_adj / R_fwd - 1|.
  BNDRY_SRC_RESPONSE: R_fwd (not checked).
If the stored adjoint angular flux is left in the sweep orientation, psi_adj at an incoming
direction holds the value of the opposite, outgoing direction, which is zero on the vacuum
boundary of the adjoint problem except for the part scattered back, and the error is of order 1.
"""

import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ, GLProductQuadrature1DSlab
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.response import ResponseEvaluator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

DIM = int(globals().get("dim", 1))
PREFIX = f"response_boundary_source_{DIM}d_"
BACKGROUND = (1.0, (0.6, 0.15))
BLOCK = (2.0, (0.8, 0.2))
SIGMA_DETECTOR = 0.7
BOUNDARY_STRENGTH = 1.0


def load_xs(tag, sigma_t, moments):
    name = f"{PREFIX}{tag}.xs"
    if rank == 0:
        lines = ["NUM_GROUPS 1", f"NUM_MOMENTS {len(moments)}", "SIGMA_T_BEGIN", f"0 {sigma_t}"]
        lines += ["SIGMA_T_END", "TRANSFER_MOMENTS_BEGIN"]
        lines += [f"M_GFROM_GTO_VAL {ell} 0 0 {value}" for ell, value in enumerate(moments)]
        lines += ["TRANSFER_MOMENTS_END"]
        with open(name, "w") as f:
            f.write("\n".join(lines) + "\n")
    comm.Barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(name)
    comm.Barrier()
    if rank == 0:
        os.remove(name)
    return xs


if __name__ == "__main__":
    if DIM == 1:
        nodes = [i * 0.1 for i in range(31)]
        grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
        detector = RPPLogicalVolume(infx=True, infy=True, zmin=2.0, zmax=2.6)
        block = RPPLogicalVolume(infx=True, infy=True, zmin=1.0, zmax=1.4)
        quadrature = GLProductQuadrature1DSlab(n_polar=8, scattering_order=1)
        source_boundary, other_boundaries = "zmin", ["zmax"]
    elif DIM == 3:
        nodes_x = [i * 0.2 for i in range(13)]
        nodes_yz = [i * 0.2 for i in range(9)]
        grid = OrthogonalMeshGenerator(node_sets=[nodes_x, nodes_yz, nodes_yz]).Execute()
        detector = RPPLogicalVolume(xmin=1.6, xmax=2.2, ymin=0.8, ymax=1.4, zmin=0.6, zmax=1.2)
        block = RPPLogicalVolume(xmin=0.8, xmax=1.0, ymin=0.0, ymax=1.0, zmin=0.0, zmax=1.6)
        quadrature = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8, scattering_order=1)
        source_boundary = "xmin"
        other_boundaries = ["xmax", "ymin", "ymax", "zmin", "zmax"]
    else:
        raise ValueError("dim must be 1 or 3; response_2d_boundary_source.py covers 2D")
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(detector, 1, True)
    grid.SetBlockIDFromLogicalVolume(block, 2, True)
    xs_map = [
        {"block_ids": [0, 1], "xs": load_xs("background", *BACKGROUND)},
        {"block_ids": [2], "xs": load_xs("block", *BLOCK)},
    ]
    vacuum = [{"name": name, "type": "vacuum"} for name in other_boundaries]
    boundary_source = {
        "name": source_boundary,
        "type": "isotropic",
        "group_strength": [BOUNDARY_STRENGTH],
    }

    def solve(adjoint):
        if adjoint:
            boundaries = vacuum + [{"name": source_boundary, "type": "vacuum"}]
            sources = [
                VolumetricSource(logical_volume=detector, group_strength=[SIGMA_DETECTOR])
            ]
        else:
            boundaries, sources = vacuum + [boundary_source], []
        problem = DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[
                {
                    "groups_from_to": (0, 0),
                    "angular_quadrature": quadrature,
                    "inner_linear_method": "petsc_gmres",
                    "l_abs_tol": 1.0e-13,
                    "l_max_its": 500,
                }
            ],
            xs_map=xs_map,
            volumetric_sources=sources,
            boundary_conditions=boundaries,
            options={
                "adjoint": adjoint,
                "save_angular_flux": True,
                "verbose_inner_iterations": False,
            },
        )
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
        return problem

    forward = solve(False)
    ffi = FieldFunctionInterpolationVolume()
    ffi.SetOperationType("sum")
    ffi.SetLogicalVolume(detector)
    ffi.AddFieldFunction(forward.GetScalarFluxFieldFunction()[0])
    ffi.Execute()
    r_fwd = SIGMA_DETECTOR * ffi.GetValue()

    adjoint = solve(True)
    adjoint.WriteFluxMoments(PREFIX + "phi_")
    adjoint.WriteAngularFluxes(PREFIX + "psi_")
    evaluator = ResponseEvaluator(problem=adjoint)
    evaluator.SetOptions(
        data=[
            {
                "name": "detector",
                "file_prefixes": {
                    "flux_moments": PREFIX + "phi_",
                    "angular_fluxes": PREFIX + "psi_",
                },
            }
        ],
        sources={"boundary": [boundary_source]},
    )
    r_adj = evaluator.EvaluateResponse("detector")

    if rank == 0:
        print(f"BNDRY_SRC_RESPONSE={r_fwd:.10e}")
        print(f"BNDRY_SRC_REL_DIFF={abs(r_adj / r_fwd - 1.0):.6e}")

    comm.Barrier()
    if rank == 0:
        for name in os.listdir("."):
            if name.startswith(PREFIX) and name.endswith(".h5"):
                os.remove(name)
