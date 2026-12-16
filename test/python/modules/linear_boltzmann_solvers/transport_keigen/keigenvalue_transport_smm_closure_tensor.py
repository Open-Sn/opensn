#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""SMM closure-tensor terms on unstructured 2D and 3D meshes against unaccelerated power iteration.

SMM adds to the low-order diffusion source the divergence of the second-moment closure tensor
T = int (Omega Omega - I/3) psi dOmega: a volumetric term, a jump term on interior faces, and with
sdm "pwld" an average term on interior faces. In one dimension T has one component, and in a
homogeneous reflected medium it vanishes. This test exercises all components, the off-diagonal
ones included, on meshes where neighboring cells belong to different ranks.

Problem: two groups, a fuel block in a corner of a water region, every boundary reflecting.
Reflecting faces add no SMM boundary term, so the tensor terms are the only difference between the
low-order equation and a diffusion equation.
  2D: test/assets/mesh/triangle_mesh2x2_cuts.obj (630 triangles and 56 quadrilaterals) scaled to
      [-0.25, 0.25]^2 cm, fuel in x < 0.075 and y < -0.05, 4 polar and 8 azimuthal angles.
  3D: the same mesh extruded over z in [0, 0.125] cm in 4 layers (prisms and hexahedra), fuel in
      the two lower layers of the same block, 2 polar and 4 azimuthal angles.
Four ranks, partitioned at x = 0 and y = 0.

Cross sections: the P0 data of test/assets/xs/xs_fuel_g2.xs and xs_water_g2.xs, written by the
input without the higher scattering moments. SMM requires P0 scattering but takes the transport
cross section of its low-order equation from the P1 moment of the data, so with P1 data in the
file the low-order equation is not that of the transport problem solved. With the two files as
they are, the 2D differences below are 7e-4 instead of 2.5e-5 and 3.5e-5, and 1e-2 on the
unscaled mesh.

Claim: SMM and power iteration discretize the same eigenvalue problem. The low-order equation is
discretized independently of the transport equation, so the two eigenvalues agree to a
discretization error, not to the iteration tolerance. Measured |k_smm / k_pi - 1|:
  2D pwld 2.5e-5, 2D pwlc 3.5e-5, 3D pwld 5.8e-5, 3D pwlc 7.0e-5.
In 2D it is 2.5e-4 (pwld) and 3.8e-4 (pwlc) on the unscaled mesh, with cells four times as large.
The tolerances, 1e-4 in 2D and 2e-4 in 3D, are about three times the larger value. The test was
checked against two deliberate defects in the volumetric term:
  the contraction sum_kl T_kl K_ijkl restricted to k <= l: 3.2e-4 and 3.3e-4 in 2D, 2.3e-3
    (both) in 3D;
  the xz, yz, zx and zy terms left out: 1.0e-3 (both) in 3D, no change in 2D.

Iterations: power iteration stops at k_tol = 1e-8. The SMM solves run a fixed number of outer
iterations, 20 in 2D and 40 in 3D, with k_tol at its minimum. The SMM iteration reduces its error
by 0.63 (2D) and 0.85 (3D) per iteration, so k is within 2e-8 and 3e-6 of its converged value,
and the stopping test is first met much later, after more than 100 iterations. That matters
because the fixed point of the SMM iteration is not a fixed point of power iteration, which is
the difference this test bounds. Once the stopping test is met, the solver's check by one
unaccelerated power iteration fails, and the solve continues from the unaccelerated iterate at
tightened tolerances.
"""

import os
import sys

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank
barrier = MPI.COMM_WORLD.Barrier

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.xs import MultiGroupXS
from pyopensn.aquad import GLCProductQuadrature2DXY, GLCProductQuadrature3DXYZ
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.solver import SMMAcceleration


MESH_FILE = "../../../../assets/mesh/triangle_mesh2x2_cuts.obj"
SCALE = 0.25
HEIGHT = 0.125
NUM_LAYERS = 4

WATER_XS_FILE = "keigenvalue_transport_smm_closure_tensor_water.xs"
WATER_XS_TEXT = """NUM_GROUPS 2
NUM_MOMENTS 1

SIGMA_T_BEGIN
0 6.823244E-01
1 1.869892E+00
SIGMA_T_END

TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 6.531980E-01
M_GFROM_GTO_VAL 0 1 0 2.143626E-03
M_GFROM_GTO_VAL 0 0 1 2.880764E-02
M_GFROM_GTO_VAL 0 1 1 1.857121E+00
TRANSFER_MOMENTS_END
"""

FUEL_XS_FILE = "keigenvalue_transport_smm_closure_tensor_fuel.xs"
FUEL_XS_TEXT = """NUM_GROUPS 2
NUM_MOMENTS 1

SIGMA_T_BEGIN
0 4.241317E-01
1 7.377545E-01
SIGMA_T_END

NU_SIGMA_F_BEGIN
0 2.615716E-02
1 6.285298E-01
NU_SIGMA_F_END

NU_BEGIN
0 1.1
1 1.1
NU_END

CHI_BEGIN
0 1.0
1 0.0
CHI_END

TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 3.944575E-01
M_GFROM_GTO_VAL 0 1 0 1.266390E-03
M_GFROM_GTO_VAL 0 0 1 7.568932E-04
M_GFROM_GTO_VAL 0 1 1 4.021512E-01
TRANSFER_MOMENTS_END
"""


def load_xs(file_name, text):
    """Write a cross-section file, load it on every rank and remove the file."""
    if rank == 0:
        with open(file_name, "w", encoding="ascii") as f:
            f.write(text)
    barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(file_name)
    barrier()
    if rank == 0:
        os.remove(file_name)
    return xs


def make_grid(dimension):
    """The scaled 2D mesh, or its extrusion, with the fuel block as block 1."""
    partitioner = KBAGraphPartitioner(nx=2, ny=2, nz=1, xcuts=[0.0], ycuts=[0.0])
    if dimension == 2:
        meshgen = FromFileMeshGenerator(filename=MESH_FILE, scale=SCALE, partitioner=partitioner)
    else:
        meshgen = ExtruderMeshGenerator(
            inputs=[FromFileMeshGenerator(filename=MESH_FILE, scale=SCALE)],
            layers=[{"z": HEIGHT, "n": NUM_LAYERS}],
            partitioner=partitioner,
        )
    grid = meshgen.Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    fuel = RPPLogicalVolume(
        xmin=-1000.0,
        xmax=0.3 * SCALE,
        ymin=-1000.0,
        ymax=-0.2 * SCALE,
        zmin=-1000.0,
        zmax=0.5 * HEIGHT if dimension == 3 else 1000.0,
    )
    grid.SetBlockIDFromLogicalVolume(fuel, 1, True)
    return grid


def solve_k(grid, dimension, water, fuel, sdm):
    """Power iteration, with SMM when sdm is given."""
    if dimension == 2:
        quadrature = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=8, scattering_order=0)
        boundaries = ["xmin", "xmax", "ymin", "ymax"]
    else:
        quadrature = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=0)
        boundaries = ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]
    groupset = {"groups_from_to": (0, 1), "angular_quadrature": quadrature}
    if sdm:
        groupset.update(
            {"inner_linear_method": "classic_richardson", "l_max_its": 2, "l_abs_tol": 1.0e-12}
        )
    else:
        groupset.update(
            {
                "inner_linear_method": "petsc_gmres",
                "l_max_its": 200,
                "l_abs_tol": 1.0e-9,
                "gmres_restart_interval": 30,
            }
        )
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[groupset],
        xs_map=[{"block_ids": [0], "xs": water}, {"block_ids": [1], "xs": fuel}],
        boundary_conditions=[{"name": name, "type": "reflecting"} for name in boundaries],
        options={
            "use_precursors": False,
            "save_angular_flux": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )
    if sdm:
        smm = SMMAcceleration(problem=problem, l_abs_tol=1.0e-10, pi_k_tol=1.0e-10,
                              pi_max_its=30, sdm=sdm)
        solver = PowerIterationKEigenSolver(problem=problem, acceleration=smm, k_tol=1.0e-12,
                                            max_iters=20 if dimension == 2 else 40)
    else:
        solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-8, max_iters=1000)
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue()


if __name__ == "__main__":

    num_procs = 4
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} but got {size}.")

    water = load_xs(WATER_XS_FILE, WATER_XS_TEXT)
    fuel = load_xs(FUEL_XS_FILE, FUEL_XS_TEXT)

    for dimension in (2, 3):
        grid = make_grid(dimension)
        k_pi = solve_k(grid, dimension, water, fuel, None)
        k_pwld = solve_k(grid, dimension, water, fuel, "pwld")
        k_pwlc = solve_k(grid, dimension, water, fuel, "pwlc")
        if rank == 0:
            print(f"SMMTensor{dimension}DPIK={k_pi:.12f}")
            print(f"SMMTensor{dimension}DPWLDK={k_pwld:.12f}")
            print(f"SMMTensor{dimension}DPWLCK={k_pwlc:.12f}")
            print(f"SMMTensor{dimension}DPWLDError={abs(k_pwld - k_pi) / k_pi:.8e}")
            print(f"SMMTensor{dimension}DPWLCError={abs(k_pwlc - k_pi) / k_pi:.8e}")
            sys.stdout.flush()
