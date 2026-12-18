#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
An Execute that raises keeps the values and the scaling state of the previous call.

A two-group slab with reflecting boundaries has two blocks with the same fissile material. Two
logical volumes, one per block, give two rows. The absolute production sensitivity to group 1 is
computed and k-eigenvalue scaled. Block 1 then gets a material whose production column of group 1
is zero, so nu_sigma_f of group 1 is zero there. The absolute sensitivity is undefined in that
block, and the next Execute raises ValueError when it computes the second row, after the first
row has been computed.

XS_SENS_EXECUTE_FAILURE_RAISED is 1 when that Execute raises ValueError on every rank.
XS_SENS_EXECUTE_FAILURE_VALUES_KEPT is 1 when both rows still hold the scaled values of the
previous call. Before the fix, Execute wrote each row as it was computed, so the first row held the
new unscaled value (about 9.12) next to the scaled one (about 1.07).
XS_SENS_EXECUTE_FAILURE_SCALING_KEPT is 1 when the values are still marked as scaled, so a second
ApplyKEigenvalueScaling raises RuntimeError.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size
barrier = MPI.COMM_WORLD.Barrier
global_sum = MPI.COMM_WORLD.allreduce

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import CrossSectionSensitivityPostprocessor
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

PREFIX = "xs_sens_execute_failure_"
# Production matrices F[g][gp] (gp -> g). The second has no production from group 1.
F_FISSILE = [[0.40, 0.90], [0.05, 0.10]]
F_ZERO_COLUMN = [[0.40, 0.0], [0.05, 0.0]]


def load_xs(name, F):
    path = f"{PREFIX}{name}.xs"
    if rank == 0:
        lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1", "SIGMA_T_BEGIN", "0 1.0", "1 1.5", "SIGMA_T_END"]
        lines += ["TRANSFER_MOMENTS_BEGIN", "M_GFROM_GTO_VAL 0 0 0 0.5"]
        lines += ["M_GFROM_GTO_VAL 0 0 1 0.3", "M_GFROM_GTO_VAL 0 1 1 1.2", "TRANSFER_MOMENTS_END"]
        lines += ["SIGMA_F_BEGIN", "0 0.1", "1 0.2", "SIGMA_F_END"]
        lines += ["CHI_BEGIN", "0 1.0", "1 0.0", "CHI_END", "PRODUCTION_MATRIX_BEGIN"]
        lines += [f"GPRIME_G_VAL {g} {gp} {F[g][gp]!r}" for g in range(2) for gp in range(2)]
        lines.append("PRODUCTION_MATRIX_END")
        with open(path, "w") as f:
            f.write("\n".join(lines) + "\n")
    barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    barrier()
    if rank == 0:
        os.remove(path)
    return xs


def raised_on_all_ranks(action, error_type):
    try:
        action()
        raised = 0
    except error_type:
        raised = 1
    return int(global_sum(raised) == size)


if __name__ == "__main__":
    fissile = load_xs("fissile", F_FISSILE)
    zero_column = load_xs("zero_column", F_ZERO_COLUMN)

    nodes = [i * 0.1 for i in range(21)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    left = RPPLogicalVolume(infx=True, infy=True, zmin=0.0, zmax=1.0)
    right = RPPLogicalVolume(infx=True, infy=True, zmin=1.0, zmax=2.0)
    grid.SetBlockIDFromLogicalVolume(right, 1, True)

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 200,
            }
        ],
        xs_map=[{"block_ids": [0, 1], "xs": fissile}],
        boundary_conditions=[
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
        ],
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
    )

    def power_iteration():
        solver = PowerIterationKEigenSolver(problem=problem, max_iters=2000, k_tol=1.0e-11)
        solver.Initialize()
        solver.Execute()
        return solver.GetEigenvalue()

    k_eff = power_iteration()
    fwd_phi = PREFIX + "fwd_phi_"
    problem.WriteFluxMoments(fwd_phi)
    problem.SetAdjoint(True)
    power_iteration()
    adj_phi = PREFIX + "adj_phi_"
    problem.WriteFluxMoments(adj_phi)

    pp = CrossSectionSensitivityPostprocessor(
        problem=problem,
        sensitivity_type="production",
        group=1,
        logical_volumes=[left, right],
        forward_flux_moments=fwd_phi,
        adjoint_flux_moments=adj_phi,
    )
    pp.Execute()
    pp.ApplyKEigenvalueScaling(k_eff)
    # An explicit copy, so that the comparison does not depend on whether GetValue returns a copy.
    scaled = pp.GetValue().copy()

    problem.SetXSMap(
        xs_map=[{"block_ids": [0], "xs": fissile}, {"block_ids": [1], "xs": zero_column}]
    )
    execute_raised = raised_on_all_ranks(pp.Execute, ValueError)
    values_kept = int((pp.GetValue() == scaled).all())
    scaling_kept = raised_on_all_ranks(lambda: pp.ApplyKEigenvalueScaling(k_eff), RuntimeError)

    if rank == 0:
        print(f"XS_SENS_EXECUTE_FAILURE_RAISED={execute_raised}")
        print(f"XS_SENS_EXECUTE_FAILURE_VALUES_KEPT={values_kept}")
        print(f"XS_SENS_EXECUTE_FAILURE_SCALING_KEPT={scaling_kept}")

    barrier()
    for prefix in (fwd_phi, adj_phi):
        try:
            os.remove(prefix + str(rank) + ".h5")
        except FileNotFoundError:
            pass
