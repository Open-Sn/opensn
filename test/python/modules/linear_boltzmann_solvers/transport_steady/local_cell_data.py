#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
LBSProblem.GetLocalCellData in Cartesian 1D, 2D, and 3D geometry (option ``dim`` = 1, 2, or 3),
in RZ geometry (``dim="rz"``), and in 1D spherical geometry (``dim="sph"``).

The 1D, 2D, RZ, and spherical meshes are orthogonal with unequal spacing. The 3D mesh is
gmsh_hybrid_v41.msh, with hexahedra, tetrahedra, pyramids, and prisms, so the cells have 4 to 8
nodes. Block 1 is the region z > 1 (1D and spherical: 1 < r < 2; 3D: the prisms) or x > 1 (2D and
RZ: 1 < r < 2), block 0 the rest. A one-group problem has a unit source in block 0 and the
response R = int_{block 1} phi dV. The mass matrices give physical volume integrals:
dV = 2 pi r dr dz in RZ geometry (r = x) and dV = 4 pi r^2 dr in spherical geometry (r = z).

Checks, each summed over the ranks:
  GEOMETRY_ERR     The nodes and mass matrices give the exact integrals of a linear function f
                   and of f^2 over the domain (PWLD reproduces linear functions, and the mass
                   matrices are integrated exactly), and the volume of block 1. In curvilinear
                   geometry a missing weight r or r^2 or a missing 2 pi or 4 pi changes them.
  GLOBAL_IDS_OK    The global ids of all ranks are 0, ..., N - 1, each once.
  PHI_INTEGRAL_ERR sum_K 1^T M_K phi_K and sum_K phi_K^T M_K phi_K equal int phi dV and
                   int phi^2 dV from FieldFunctionInterpolationVolume: the matrices are in the
                   node order of GetPhiNewLocal.
  PHI_POINT_ERR    The nodal values of GetPhiNewLocal match the field function interpolated at
                   the node locations, moved by 1e-3 of the distance to the cell center so that
                   the point lies in the cell. The difference, relative to the spread of phi in
                   the cell, is about 1e-3; with another node order it would be of order one.
  PSI_BILINEAR_ERR W sum_n w_n sum_K psi_n^T M_K psi_adj_n equals -dR/dsigma_t from
                   CrossSectionSensitivityPostprocessor: the matrices are in the node order of
                   GetPsi. Cartesian geometry only, because curvilinear problems have no adjoint
                   mode.
All are identities, checked to round-off or to the solver tolerance.
"""

import math
import os
import sys

import numpy as np
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import (
    GLCProductQuadrature2DRZ,
    GLCProductQuadrature2DXY,
    GLCProductQuadrature3DXYZ,
    GLProductQuadrature1DSlab,
    GLProductQuadrature1DSpherical,
)
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint, FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.math import Vector3
from pyopensn.mesh import FromFileMeshGenerator, OrthogonalMeshGenerator
from pyopensn.post import CrossSectionSensitivityPostprocessor
from pyopensn.solver import (
    DiscreteOrdinatesCurvilinearProblem,
    DiscreteOrdinatesProblem,
    SteadyStateSourceSolver,
)
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

GEOMETRY = str(globals().get("dim", 2))
CURVILINEAR = GEOMETRY in ("rz", "sph")
PREFIX = f"local_cell_data_{GEOMETRY}_"
# f = F0 + F . r, a linear function of the coordinates.
F0, F = 1.0, np.array([0.5, -0.3, 0.2])


def global_sum(value):
    return comm.allreduce(float(value), op=MPI.SUM)


def global_max(value):
    return comm.allreduce(float(value), op=MPI.MAX)


def box_moment(box, exponents):
    """Integral of x^a y^b z^c over a box given as {axis: (lo, hi)}; other axes are at 0."""
    value = 1.0
    for axis, power in enumerate(exponents):
        if axis in box:
            lo, hi = box[axis]
            value *= (hi ** (power + 1) - lo ** (power + 1)) / (power + 1)
        elif power > 0:
            return 0.0
    return value


def weighted_moment(boxes, exponents, weight):
    """Integral of x^a y^b z^c dV over a union of boxes. weight = (axis, power, scale) gives
    dV = scale * coordinate[axis]^power dx dy dz, for example (0, 1, 2 pi) in RZ geometry."""
    axis, power, scale = weight
    exponents = list(exponents)
    exponents[axis] += power
    return scale * sum(box_moment(b, exponents) for b in boxes)


def exact_integrals(boxes, weight):
    """Exact integrals of f and f^2 over a union of boxes."""
    def moment(*axes):
        exponents = [0, 0, 0]
        for axis in axes:
            exponents[axis] += 1
        return weighted_moment(boxes, exponents, weight)

    first = [moment(k) for k in range(3)]
    int_f = F0 * moment() + sum(F[k] * first[k] for k in range(3))
    int_f2 = F0**2 * moment() + 2.0 * F0 * sum(F[k] * first[k] for k in range(3))
    int_f2 += sum(F[k] * F[m] * moment(k, m) for k in range(3) for m in range(3))
    return int_f, int_f2


def nonuniform(lo, hi, n):
    """n cells on [lo, hi] with widths in the ratio 1 : 2 : 3 : 1 : 2 : 3 ..."""
    widths = np.array([1.0 + (i % 3) for i in range(n)])
    return list(lo + (hi - lo) * np.concatenate(([0.0], np.cumsum(widths))) / widths.sum())


def integral(field_function, function=None):
    ffi = FieldFunctionInterpolationVolume()
    if function is None:
        ffi.SetOperationType("sum")
    else:
        ffi.SetOperationType("sum_func")
        ffi.SetOperationFunction(function)
    ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
    ffi.AddFieldFunction(field_function)
    ffi.Execute()
    return ffi.GetValue()


if __name__ == "__main__":
    weight = (0, 0, 1.0)
    boundary_conditions = []
    if GEOMETRY in ("1", "sph"):
        coord_sys = "spherical" if GEOMETRY == "sph" else "cartesian"
        grid = OrthogonalMeshGenerator(
            node_sets=[nonuniform(0.0, 1.0, 9) + nonuniform(1.0, 2.0, 8)[1:]], coord_sys=coord_sys
        ).Execute()
        boxes = [{2: (0.0, 2.0)}]
        block_1 = RPPLogicalVolume(infx=True, infy=True, zmin=1.0, zmax=2.0)
        block_1_boxes = [{2: (1.0, 2.0)}]
        if GEOMETRY == "sph":
            weight = (2, 2, 4.0 * math.pi)
            quadrature = GLProductQuadrature1DSpherical(n_polar=8, scattering_order=0)
        else:
            quadrature = GLProductQuadrature1DSlab(n_polar=8, scattering_order=0)
    elif GEOMETRY in ("2", "rz"):
        coord_sys = "cylindrical" if GEOMETRY == "rz" else "cartesian"
        x_nodes = nonuniform(0.0, 1.0, 6) + nonuniform(1.0, 2.0, 7)[1:]
        grid = OrthogonalMeshGenerator(
            node_sets=[x_nodes, nonuniform(0.0, 1.0, 8)], coord_sys=coord_sys
        ).Execute()
        boxes = [{0: (0.0, 2.0), 1: (0.0, 1.0)}]
        block_1 = RPPLogicalVolume(xmin=1.0, xmax=2.0, infy=True, infz=True)
        block_1_boxes = [{0: (1.0, 2.0), 1: (0.0, 1.0)}]
        if GEOMETRY == "rz":
            weight = (0, 1, 2.0 * math.pi)
            boundary_conditions = [{"name": "rmin", "type": "reflecting"}]
            quadrature = GLCProductQuadrature2DRZ(n_polar=4, n_azimuthal=8, scattering_order=0)
        else:
            quadrature = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8, scattering_order=0)
    elif GEOMETRY == "3":
        grid = FromFileMeshGenerator(
            filename="../../../../assets/mesh/gmsh_hybrid_v41.msh"
        ).Execute()
        boxes = [{0: (0.0, 2.0), 1: (0.0, 1.0), 2: (0.0, 1.0)},
                 {0: (1.0, 2.0), 1: (0.0, 1.0), 2: (1.0, 1.5)}]
        block_1 = RPPLogicalVolume(infx=True, infy=True, zmin=1.0, zmax=2.0)
        block_1_boxes = boxes[1:]
        quadrature = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=0)
    else:
        raise ValueError(f"unknown dim {GEOMETRY!r}")
    block_1_volume = weighted_moment(block_1_boxes, (0, 0, 0), weight)
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(block_1, 1, True)

    xs_0, xs_1 = MultiGroupXS(), MultiGroupXS()
    xs_0.CreateSimpleOneGroup(1.0, 0.5)
    xs_1.CreateSimpleOneGroup(2.0, 0.3)

    def solve(adjoint, block):
        groupset = {
            "groups_from_to": (0, 0),
            "angular_quadrature": quadrature,
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.0e-13,
            "l_max_its": 200,
        }
        parameters = {
            "mesh": grid,
            "num_groups": 1,
            "groupsets": [groupset],
            "xs_map": [{"block_ids": [0], "xs": xs_0}, {"block_ids": [1], "xs": xs_1}],
            "volumetric_sources": [VolumetricSource(block_ids=[block], group_strength=[1.0])],
            "options": {"adjoint": adjoint, "save_angular_flux": True},
        }
        if CURVILINEAR:
            groupset["angle_aggregation_type"] = "azimuthal"
            problem = DiscreteOrdinatesCurvilinearProblem(
                boundary_conditions=boundary_conditions, **parameters
            )
        else:
            problem = DiscreteOrdinatesProblem(**parameters)
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
        return problem

    forward = solve(False, 0)

    data = forward.GetLocalCellData()
    counts = data["num_cell_nodes"]
    nodes = data["node_locations"]
    node_split = np.cumsum(counts)[:-1]
    matrices = [m.reshape(n, n) for m, n in zip(
        np.split(data["mass_matrices"], np.cumsum(counts**2)[:-1]), counts)]
    assert nodes.shape == (counts.sum(), 3)
    assert len(data["global_ids"]) == len(data["block_ids"]) == len(counts)

    # Geometry.
    f = F0 + nodes @ F
    int_f, int_f2 = exact_integrals(boxes, weight)
    sum_f = global_sum(sum(m.sum(axis=0) @ fk for m, fk in zip(matrices, np.split(f, node_split))))
    sum_f2 = global_sum(sum(fk @ m @ fk for m, fk in zip(matrices, np.split(f, node_split))))
    sum_block_1 = global_sum(sum(m.sum() for m, b in zip(matrices, data["block_ids"]) if b == 1))
    geometry_err = max(abs(sum_f / int_f - 1.0), abs(sum_f2 / int_f2 - 1.0),
                       abs(sum_block_1 / block_1_volume - 1.0))
    ids = np.sort(np.concatenate(comm.allgather(data["global_ids"])))
    global_ids_ok = int(np.array_equal(ids, np.arange(grid.GetGlobalNumberOfCells())))

    # Order of GetPhiNewLocal.
    phi = np.array(forward.GetPhiNewLocal())
    phi_cells = np.split(phi, node_split)
    flux = forward.GetScalarFluxFieldFunction()[0]
    sum_phi = global_sum(sum(m.sum(axis=0) @ p for m, p in zip(matrices, phi_cells)))
    sum_phi2 = global_sum(sum(p @ m @ p for m, p in zip(matrices, phi_cells)))
    int_phi = integral(flux)
    int_phi2 = integral(flux, lambda value, block_id: value * value)
    phi_integral_err = max(abs(sum_phi / int_phi - 1.0), abs(sum_phi2 / int_phi2 - 1.0))

    # Node locations against point interpolation, on the first four cells of every rank.
    samples = []
    for xyz, p in list(zip(np.split(nodes, node_split), phi_cells))[:4]:
        center = xyz.mean(axis=0)
        spread = max(p.max() - p.min(), 1.0e-12 * np.abs(p).max())
        samples += [(x + 1.0e-3 * (center - x), v, spread) for x, v in zip(xyz, p)]
    phi_point_err = 0.0
    for point, value, spread in [s for part in comm.allgather(samples) for s in part]:
        ffi = FieldFunctionInterpolationPoint()
        ffi.SetPointOfInterest(Vector3(*point))
        ffi.AddFieldFunction(flux)
        ffi.Execute()
        phi_point_err = max(phi_point_err, abs(ffi.GetPointValue() - value) / spread)

    # Order of GetPsi, with an adjoint solve (Cartesian geometry only).
    if not CURVILINEAR:
        adjoint = solve(True, 1)
        weights = np.array(quadrature.weights)
        num_directions = len(weights)
        psi = np.array(forward.GetPsi()[0]).reshape(-1, num_directions)
        psi_adjoint = np.array(adjoint.GetPsi()[0]).reshape(-1, num_directions)
        psi_cells = np.split(psi, node_split)
        psi_adjoint_cells = np.split(psi_adjoint, node_split)
        bilinear = global_sum(weights.sum() * sum(
            np.einsum("in,ij,jn->n", a, m, b) @ weights
            for m, a, b in zip(matrices, psi_cells, psi_adjoint_cells)
        ))
        forward.WriteAngularFluxes(PREFIX + "psi")
        sensitivity = CrossSectionSensitivityPostprocessor(
            problem=adjoint,
            sensitivity_type="sigma_t",
            group=0,
            forward_angular_fluxes=PREFIX + "psi",
        )
        sensitivity.Execute()
        minus_dr_dsigma_t = -float(sensitivity.GetValue()[0][0])
        psi_bilinear_err = abs(bilinear / minus_dr_dsigma_t - 1.0)
        comm.Barrier()
        if rank == 0:
            for name in os.listdir("."):
                if name.startswith(PREFIX) and name.endswith(".h5"):
                    os.remove(name)

    if rank == 0:
        print(f"cells = {len(ids)}, nodes per cell = {sorted(set(counts.tolist()))} (rank 0)")
        print(f"int f = {sum_f:.12e} (exact {int_f:.12e})")
        print(f"int f^2 = {sum_f2:.12e} (exact {int_f2:.12e})")
        print(f"int phi = {sum_phi:.12e} (field function {int_phi:.12e})")
        print(f"int phi^2 = {sum_phi2:.12e} (field function {int_phi2:.12e})")
        print(f"LOCAL_CELL_DATA_GEOMETRY_ERR={geometry_err:.6e}")
        print(f"LOCAL_CELL_DATA_GLOBAL_IDS_OK={global_ids_ok}")
        print(f"LOCAL_CELL_DATA_PHI_INTEGRAL_ERR={phi_integral_err:.6e}")
        print(f"LOCAL_CELL_DATA_PHI_POINT_ERR={phi_point_err:.6e}")
        if not CURVILINEAR:
            print(f"W sum w psi^T M psi_adj = {bilinear:.12e} "
                  f"(-dR/dsigma_t {minus_dr_dsigma_t:.12e})")
            print(f"LOCAL_CELL_DATA_PSI_BILINEAR_ERR={psi_bilinear_err:.6e}")
