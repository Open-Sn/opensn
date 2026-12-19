#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
PARTICLE_TYPES in an OpenSn cross-section file, in an infinite medium.

A 1D slab [0, 10] cm with 10 cells and reflecting faces holds a uniform volumetric source of
strength 1 in group 0. Group 0 (sigma_t = 1, self-scatter 0.5, SIGMA_A 0.5) is declared a neutron
group and group 1 (sigma_t = 0.1, self-scatter 0.02, SIGMA_A 0.08) a photon group, fed by the
neutron-to-photon transfer 0 -> 1 of 0.3. With no leakage the flux is uniform and exact:
  phi_0 = 1 / (1 - 0.5) = 2,
  phi_1 = 0.3 phi_0 / 0.08 = 7.5.

Checks:
  PTYPES_NP_PHI_0_AVG, PTYPES_NP_PHI_1_AVG: the group fluxes against the exact values, within
    1e-10 of each.
  PTYPES_NE_PHI_0_AVG, PTYPES_NE_PHI_1_AVG: the same with group 1 declared an electron group. The
    file has no stopping power, so the problem is solved without CSDA and gives the same fluxes.
  PTYPES_NE_CSDA_REFUSED: 1 when a problem with csda_enabled=True and that file is refused for
    lack of stopping power.
  PTYPES_NP_PARTICLE_TYPES: 1 when xs.particle_types reads ["neutron", "photon"].
  PTYPES_NOSA_SIGMA_A_0, PTYPES_NOSA_SIGMA_A_1: the file without SIGMA_A loads, and its absorption
    counts only the transfers to groups of the same species: (1 - 0.5, 0.1 - 0.02) = (0.5, 0.08)
    exactly, not 1 - (0.5 + 0.3) in group 0.
  PTYPES_NOSA_PHI_0_AVG, PTYPES_NOSA_PHI_1_AVG: the group fluxes of that file, as above.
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
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
    from pyopensn.logvol import RPPLogicalVolume


def xs_text(second_species, with_sigma_a=True):
    lines = [
        "NUM_GROUPS 2",
        "NUM_MOMENTS 1",
        "PARTICLE_TYPES_BEGIN",
        "0 neutron",
        f"1 {second_species}",
        "PARTICLE_TYPES_END",
        "SIGMA_T_BEGIN",
        "0 1.0",
        "1 0.1",
        "SIGMA_T_END",
    ]
    if with_sigma_a:
        lines += ["SIGMA_A_BEGIN", "0 0.5", "1 0.08", "SIGMA_A_END"]
    lines += [
        "TRANSFER_MOMENTS_BEGIN",
        "M_GFROM_GTO_VAL 0 0 0 0.5",
        "M_GFROM_GTO_VAL 0 0 1 0.3",
        "M_GFROM_GTO_VAL 0 1 1 0.02",
        "TRANSFER_MOMENTS_END",
    ]
    return "\n".join(lines) + "\n"


def load_xs(tag, text):
    # Each rank reads its own copy of the file.
    path = f"transport_1d_particle_types_native_xs_{tag}_r{rank}.xs"
    with open(path, "w") as f:
        f.write(text)
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def make_problem(xs, csda=False):
    nodes = [float(i) for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    options = {"verbose_inner_iterations": False}
    if csda:
        options["csda_enabled"] = True
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=8, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 1000,
                "gmres_restart_interval": 30,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 0.0])],
        boundary_conditions=[
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "reflecting"},
        ],
        options=options,
    )


def group_averages(xs):
    problem = make_problem(xs)
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    vol = RPPLogicalVolume(infx=True, infy=True, infz=True)
    phi = problem.GetScalarFluxFieldFunction(only_scalar_flux=True)
    values = []
    for g in range(2):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("avg")
        ffi.SetLogicalVolume(vol)
        ffi.AddFieldFunction(phi[g])
        ffi.Execute()
        values.append(ffi.GetValue())
    return values


if __name__ == "__main__":
    xs_np = load_xs("np", xs_text("photon"))
    phi_np = group_averages(xs_np)
    xs_ne = load_xs("ne", xs_text("electron"))
    phi_ne = group_averages(xs_ne)

    csda_refused = 0
    try:
        make_problem(xs_ne, csda=True)
    except Exception as err:
        if "nonzero stopping power" in str(err):
            csda_refused = 1

    xs_nosa = load_xs("np_no_sigma_a", xs_text("photon", with_sigma_a=False))
    phi_nosa = group_averages(xs_nosa)

    if rank == 0:
        print(f"PTYPES_NP_PHI_0_AVG={phi_np[0]:.17e}")
        print(f"PTYPES_NP_PHI_1_AVG={phi_np[1]:.17e}")
        print(f"PTYPES_NE_PHI_0_AVG={phi_ne[0]:.17e}")
        print(f"PTYPES_NE_PHI_1_AVG={phi_ne[1]:.17e}")
        print(f"PTYPES_NE_CSDA_REFUSED={csda_refused}")
        print(f"PTYPES_NP_PARTICLE_TYPES={int(xs_np.particle_types == ['neutron', 'photon'])}")
        print(f"PTYPES_NOSA_SIGMA_A_0={xs_nosa.sigma_a[0]:.17e}")
        print(f"PTYPES_NOSA_SIGMA_A_1={xs_nosa.sigma_a[1]:.17e}")
        print(f"PTYPES_NOSA_PHI_0_AVG={phi_nosa[0]:.17e}")
        print(f"PTYPES_NOSA_PHI_1_AVG={phi_nosa[1]:.17e}")
