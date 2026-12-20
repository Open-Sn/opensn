#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Fixed-source scattering-moment sensitivities against central finite differences, in 1D, 2D, and
3D (option ``dim`` = 1, 2, or 3).

The response is R = int_B phi dV for a unit source in a box A, with vacuum boundaries, one group,
and P3 scattering. First-order perturbation theory gives the sensitivity of R to the Legendre
moment sigma_s,ell of a material as

    dR / d sigma_s,ell = (2 ell + 1) sum_m int phi_adj_lm phi_lm dV   over the material,

which CrossSectionSensitivityPostprocessor evaluates from the forward and adjoint flux moments. The
moments of odd degree change sign between the sweep orientation and the physical orientation of
the adjoint solution, so the odd-ell sensitivities have the wrong sign if the stored adjoint
moments are not reoriented. The reference does not use the adjoint: it is the central difference

    (R(sigma_s,ell + h) - R(sigma_s,ell - h)) / (2 h)

of forward solves with the moment of the background material (which also fills A and B)
perturbed. A denser block between A and B keeps its cross sections.

The central difference D(h) has a truncation error of order h^2. It is evaluated with h = 2e-3 and
h = 1e-3, and the reference is the Richardson extrapolation (4 D(h/2) - D(h)) / 3, whose
truncation error is of order h^4. The solves stop at a residual of 1e-13, not at round-off. The
perturbed solves differ only in one moment, so their iteration errors are strongly correlated and
largely cancel in the differences. The check relies on this correlation, not on a bound for each
difference. On 2 ranks, with the residual tolerance raised to 1e-10 the largest error below is 1e-8
(ell = 3 in 1D, the smallest relative sensitivity), and with 1e-8 it is 3e-7.
  XS_SENS_FD_L<ell>_REL_ERR, ell = 0..3: |S_adj / S_ref - 1|. The measured errors are below 1e-10
    in 1D, 2D, and 3D on 1, 2, and 4 ranks, and the check allows 1e-8.
  XS_SENS_FD_CONVERGENCE_RATIO: max_ell |S_adj / D(2e-3) - 1| / max_ell |S_adj / D(1e-3) - 1|,
    which is 4 when the adjoint-based value is the limit of the differences (checked to 1%).
  XS_SENS_FD_L<ell>_RELATIVE, ell = 0..3: sigma_s,ell / R * dR / d sigma_s,ell (not checked), the
    size of each sensitivity relative to the response. The smallest is about 4e-4 (ell = 3, 1D).
    The ell = 1 value is not small; with the wrong sign of the odd adjoint moments the ell = 1 and
    ell = 3 errors are 2.
"""

import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import (
    GLCProductQuadrature2DXY,
    GLCProductQuadrature3DXYZ,
    GLProductQuadrature1DSlab,
)
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import CrossSectionSensitivityPostprocessor
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

DIM = int(globals().get("dim", 1))
PREFIX = f"adjoint_scatter_sensitivity_fd_{DIM}d_"
SCATTERING_ORDER = 3
BACKGROUND = (1.0, (0.6, 0.15, 0.06, 0.02))
BLOCK = (2.0, (0.8, 0.2, 0.05, 0.01))
STEPS = (2.0e-3, 1.0e-3)


def load_xs(sigma_t, moments):
    name = f"{PREFIX}tmp.xs"
    if rank == 0:
        lines = ["NUM_GROUPS 1", f"NUM_MOMENTS {len(moments)}", "SIGMA_T_BEGIN", f"0 {sigma_t}"]
        lines += ["SIGMA_T_END", "TRANSFER_MOMENTS_BEGIN"]
        lines += [f"M_GFROM_GTO_VAL {ell} 0 0 {value!r}" for ell, value in enumerate(moments)]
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


def box(lo, hi):
    if DIM == 1:
        return RPPLogicalVolume(infx=True, infy=True, zmin=lo[0], zmax=hi[0])
    if DIM == 2:
        return RPPLogicalVolume(xmin=lo[0], xmax=hi[0], ymin=lo[1], ymax=hi[1], infz=True)
    return RPPLogicalVolume(
        xmin=lo[0], xmax=hi[0], ymin=lo[1], ymax=hi[1], zmin=lo[2], zmax=hi[2]
    )


if __name__ == "__main__":
    h_mesh = 0.1 if DIM == 1 else 0.2
    if DIM == 1:
        lengths = [4.0]
        a_box, b_box, block_box = ([0.4], [1.2]), ([2.8], [3.6]), ([1.8], [2.2])
        quadrature = GLProductQuadrature1DSlab(n_polar=8, scattering_order=SCATTERING_ORDER)
    elif DIM == 2:
        lengths = [4.0, 2.0]
        a_box, b_box = ([0.4, 0.4], [1.2, 1.2]), ([2.8, 0.8], [3.6, 1.6])
        block_box = ([1.8, 0.0], [2.2, 1.2])
        quadrature = GLCProductQuadrature2DXY(
            n_polar=4, n_azimuthal=8, scattering_order=SCATTERING_ORDER
        )
    else:
        lengths = [2.8, 1.6, 1.6]
        a_box, b_box = ([0.4, 0.2, 0.2], [1.0, 0.8, 0.8]), ([2.0, 0.8, 0.6], [2.6, 1.4, 1.2])
        block_box = ([1.4, 0.0, 0.0], [1.6, 1.0, 1.6])
        quadrature = GLCProductQuadrature3DXYZ(
            n_polar=4, n_azimuthal=8, scattering_order=SCATTERING_ORDER
        )
    node_sets = [[i * h_mesh for i in range(round(length / h_mesh) + 1)] for length in lengths]
    grid = OrthogonalMeshGenerator(node_sets=node_sets).Execute()
    grid.SetUniformBlockID(0)
    volume_a, volume_b = box(*a_box), box(*b_box)
    grid.SetBlockIDFromLogicalVolume(volume_a, 1, True)
    grid.SetBlockIDFromLogicalVolume(volume_b, 2, True)
    grid.SetBlockIDFromLogicalVolume(box(*block_box), 3, True)
    background_blocks = [0, 1, 2]
    xs_block = load_xs(*BLOCK)

    def solve(moments, adjoint):
        source_volume = volume_b if adjoint else volume_a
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
            xs_map=[
                {"block_ids": background_blocks, "xs": load_xs(BACKGROUND[0], moments)},
                {"block_ids": [3], "xs": xs_block},
            ],
            volumetric_sources=[
                VolumetricSource(logical_volume=source_volume, group_strength=[1.0])
            ],
            options={"adjoint": adjoint, "verbose_inner_iterations": False},
        )
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
        return problem

    def response(problem):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("sum")
        ffi.SetLogicalVolume(volume_b)
        ffi.AddFieldFunction(problem.GetScalarFluxFieldFunction()[0])
        ffi.Execute()
        return ffi.GetValue()

    # Adjoint-based sensitivities, all moments at once.
    forward = solve(BACKGROUND[1], False)
    r_ref = response(forward)
    forward.WriteFluxMoments(PREFIX + "fwd_phi_")
    adjoint = solve(BACKGROUND[1], True)
    postprocessor = CrossSectionSensitivityPostprocessor(
        problem=adjoint,
        sensitivity_type="scatter",
        block_ids=background_blocks,
        from_group=0,
        to_group=0,
        forward_flux_moments=PREFIX + "fwd_phi_",
    )
    postprocessor.Execute()
    adjoint_based = [float(value) for value in postprocessor.GetValue()[0]]
    assert len(adjoint_based) == SCATTERING_ORDER + 1

    # Central differences of forward solves, and their Richardson extrapolation.
    differences = {step: [] for step in STEPS}
    for step in STEPS:
        for ell in range(SCATTERING_ORDER + 1):
            perturbed = []
            for sign in (1.0, -1.0):
                moments = list(BACKGROUND[1])
                moments[ell] += sign * step
                perturbed.append(response(solve(moments, False)))
            differences[step].append((perturbed[0] - perturbed[1]) / (2.0 * step))
    coarse, fine = differences[STEPS[0]], differences[STEPS[1]]
    assert STEPS[0] == 2.0 * STEPS[1]

    if rank == 0:
        for ell in range(SCATTERING_ORDER + 1):
            reference = (4.0 * fine[ell] - coarse[ell]) / 3.0
            print(f"XS_SENS_FD_L{ell}_REL_ERR={abs(adjoint_based[ell] / reference - 1.0):.6e}")
        coarse_error = max(abs(s / d - 1.0) for s, d in zip(adjoint_based, coarse))
        fine_error = max(abs(s / d - 1.0) for s, d in zip(adjoint_based, fine))
        print(f"XS_SENS_FD_CONVERGENCE_RATIO={coarse_error / fine_error:.6e}")
        for ell in range(SCATTERING_ORDER + 1):
            relative = BACKGROUND[1][ell] * adjoint_based[ell] / r_ref
            print(f"XS_SENS_FD_L{ell}_RELATIVE={relative:.6e}")

    comm.Barrier()
    if rank == 0:
        for name in os.listdir("."):
            if name.startswith(PREFIX) and name.endswith(".h5"):
                os.remove(name)
