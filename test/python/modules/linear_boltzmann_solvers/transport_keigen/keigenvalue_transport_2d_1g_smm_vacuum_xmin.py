#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""SMM on a 2D strip with one vacuum face must keep the slab solution, uniform across the strip.

The strip [0, 5] x [0, 1] cm has a vacuum face at xmin and reflecting faces at xmax, ymin and
ymax. By symmetry it is half of a 10 cm slab with vacuum at both faces. The input writes its
one-group cross sections itself (sigma_t = 1, sigma_s = 0.3, nu sigma_f = 0.6965 /cm). The
transport solution does not depend on y, and on this orthogonal mesh neither do the PWLD transport
equations nor the SMM low-order equations.

Mesh and quadrature: 25 x 4 cells (0.2 cm x 0.25 cm), Gauss-Legendre-Chebyshev product quadrature
with 8 polar and 16 azimuthal angles, two ranks.

What the test is for: each cell in the column next to xmin has a vacuum face, and the bottom and
top cells of that column also have a reflecting face that precedes it in the cell's face list.
SMM adds the Robin term of the low-order operator face by face and skips reflecting faces. The
term of a vacuum face must use that face's nodes and surface mass matrix whatever faces were
skipped before it. If it uses another face's, the low-order operator of the bottom and top cells
differs from that of the two cells between them, and the flux varies along y.

Every solve converges the within-group iteration (l_abs_tol = 1e-12), so that the reflecting faces
are converged in each outer iteration. SMM inputs usually limit it to two sweeps. The reflecting
faces at ymin and ymax are then not converged within an outer iteration, and the flux of the
converged SMM iteration keeps a y dependence here: the row spread defined below is 7e-6 with 2
sweeps, 8e-7 with 4, 7e-9 with 8, and 2e-12 with 50, for both pwld and pwlc. That belongs to the
truncated iteration, not to the boundary terms.

Checks:
  SMMStripPIError: |k / k_ref - 1| of unaccelerated power iteration against the
    continuous-transport eigenvalue of the slab, k_ref = 0.9608495 (flat-source collision
    probabilities with exact E3 cell couplings on 200 to 1600 cells, Richardson-extrapolated;
    the extrapolations from 400 and 800 cells and from 800 and 1600 cells agree to 5e-9).
    Measured with (polar, azimuthal) angles: 1.6e-4 (4, 8), 2.8e-5 (8, 16),
    9.4e-6 (8, 32), 6.4e-6 (16, 32), 2.4e-6 (16, 64), 1.0e-6 (32, 128). The tolerance 1e-4
    is 3.6 times the error of the quadrature used and rejects the next coarser one.
  SMMStripPWLDError, SMMStripPWLCError: |k_smm / k_pi - 1| for sdm "pwld" and "pwlc". The
    low-order discretization differs from the transport one, so the two eigenvalues differ by
    a discretization error (3.4e-5 for both here, 1.1e-5 with half the cell width in x).
    The tolerance 5e-4 is 15 times the measured difference. This check is not sensitive to
    the boundary terms of single cells.
  SMMStripPIRowSpread, SMMStripPWLDRowSpread, SMMStripPWLCRowSpread: (max - min) / mean over
    the four cells next to xmin of the scalar flux integrated over the cell. The exact value
    is zero. The solves stop at a relative eigenvalue change of 1e-10, and the tolerance 1e-8
    is 100 times that. Before the face index was fixed, the Robin term on the wrong face of
    the bottom and top cells gave 7e-2 (pwld) and 8e-2 (pwlc). With the boundary factors
    stored for boundary nodes only, that defect makes the bottom cell look up a node of an
    interior face, which throws, and the test fails with that error.
"""

import os
import sys

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank
barrier = MPI.COMM_WORLD.Barrier

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.solver import SMMAcceleration


XS_FILE = "keigenvalue_transport_2d_1g_smm_vacuum_xmin.xs"
XS_TEXT = """NUM_GROUPS 1
NUM_MOMENTS 1
NUM_PRECURSORS 0

SIGMA_T_BEGIN
0 1.0
SIGMA_T_END

SIGMA_F_BEGIN
0 0.35
SIGMA_F_END

NU_BEGIN
0 1.99
NU_END

CHI_BEGIN
0 1.0
CHI_END

TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 0.3
TRANSFER_MOMENTS_END
"""

LENGTH_X = 5.0
LENGTH_Y = 1.0
NUM_CELLS_X = 25
NUM_CELLS_Y = 4


def load_xs():
    """Write the one-group cross sections, load them on every rank and remove the file."""
    if rank == 0:
        with open(XS_FILE, "w", encoding="ascii") as f:
            f.write(XS_TEXT)
    barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(XS_FILE)
    barrier()
    if rank == 0:
        os.remove(XS_FILE)
    return xs


def row_spread(problem):
    """Return (max - min) / mean of the flux integrals over the cells next to xmin."""
    flux = problem.GetScalarFluxFieldFunction()[0]
    dx = LENGTH_X / NUM_CELLS_X
    dy = LENGTH_Y / NUM_CELLS_Y
    integrals = []
    for j in range(NUM_CELLS_Y):
        volume = RPPLogicalVolume(xmin=0.0, xmax=dx, ymin=j * dy, ymax=(j + 1) * dy, infz=True)
        interpolation = FieldFunctionInterpolationVolume()
        interpolation.SetOperationType("sum")
        interpolation.SetLogicalVolume(volume)
        interpolation.AddFieldFunction(flux)
        interpolation.Execute()
        integrals.append(interpolation.GetValue())
    mean = sum(integrals) / len(integrals)
    return (max(integrals) - min(integrals)) / mean


def solve(grid, xs, sdm):
    """Power iteration, with SMM when sdm is given. Returns k and the row spread."""
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DXY(
                    n_polar=8, n_azimuthal=16, scattering_order=0
                ),
                "inner_linear_method": "classic_richardson",
                "l_max_its": 1000,
                "l_abs_tol": 1.0e-12,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
            {"name": "ymax", "type": "reflecting"},
        ],
        options={
            "use_precursors": False,
            "save_angular_flux": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )
    if sdm:
        smm = SMMAcceleration(problem=problem, l_abs_tol=1.0e-12, pi_k_tol=1.0e-12,
                              pi_max_its=50, sdm=sdm)
        solver = PowerIterationKEigenSolver(problem=problem, acceleration=smm, k_tol=1.0e-10,
                                            max_iters=2000)
    else:
        solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-10, max_iters=20000)
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), row_spread(problem)


if __name__ == "__main__":

    num_procs = 2
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} but got {size}.")

    x_nodes = [i * LENGTH_X / NUM_CELLS_X for i in range(NUM_CELLS_X + 1)]
    y_nodes = [j * LENGTH_Y / NUM_CELLS_Y for j in range(NUM_CELLS_Y + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[x_nodes, y_nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = load_xs()

    k_reference = 0.9608495
    k_pi, spread_pi = solve(grid, xs, None)
    k_pwld, spread_pwld = solve(grid, xs, "pwld")
    k_pwlc, spread_pwlc = solve(grid, xs, "pwlc")

    if rank == 0:
        print(f"SMMStripPIK={k_pi:.12f}")
        print(f"SMMStripPWLDK={k_pwld:.12f}")
        print(f"SMMStripPWLCK={k_pwlc:.12f}")
        print(f"SMMStripPIError={abs(k_pi - k_reference) / k_reference:.8e}")
        print(f"SMMStripPWLDError={abs(k_pwld - k_pi) / k_pi:.8e}")
        print(f"SMMStripPWLCError={abs(k_pwlc - k_pi) / k_pi:.8e}")
        print(f"SMMStripPIRowSpread={spread_pi:.8e}")
        print(f"SMMStripPWLDRowSpread={spread_pwld:.8e}")
        print(f"SMMStripPWLCRowSpread={spread_pwlc:.8e}")
        sys.stdout.flush()
