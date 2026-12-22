# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Scattering out of the modeled energy interval in the balance tables of each particle species.

A four-group material labeled neutron, photon, neutron, photon, without SIGMA_A, so that the
absorption of each group counts the transfers into groups of other species, simulated or not.
sigma_t (1, 0.8, 0.6, 0.5)/cm and the P0 transfers 0 -> 0 of 0.2, 1 -> 1 of 0.1, 0 -> 1 of 0.15,
0 -> 2 of 0.1 (neutron to neutron), 0 -> 3 of 0.05 (neutron to photon), 1 -> 3 of 0.08 (photon to
photon), 1 -> 2 of 0.04 (photon to neutron), and 2 -> 2, 3 -> 3, 2 -> 3 of 0.1. A 1 cm slab of 8
cells with an isotropic incident flux of 1 per group on both faces and sources (1, 0.5, 0.25, 0.25)
per cm. GMRES to 1e-12. Block 1, z in [0.5, 1], holds instead the same data without particle
types and with the transfers 0 -> 0 of 0.2, 1 -> 1 of 0.1, 0 -> 2 of 0.1, 0 -> 3 of 0.05, 1 -> 2
of 0.04 and 1 -> 3 of 0.08 only (none between the simulated groups 0 and 1, which the problem's
species map labels): its absorption subtracts every transfer, so all of its transfers into omitted
groups are the inactive transfer of the sending group's species.

TRUNC transports groups 0 and 1 (neutron, photon), so groups 2 and 3 are omitted: the neutron's
transfer 0 -> 2 and the photon's 1 -> 3 are not in their absorption and are their inactive transfer;
0 -> 3 and 1 -> 2 are in their absorption. FULL transports all four groups, with the labeled
material on both blocks (the unlabeled one transfers between simulated groups of different species
there).

Checks (Phi_g and Psi_g the integrals of the group flux over blocks 0 and 1):
  IXS_TRUNC_HAND_MAX_ERR: relative errors of the neutron's inactive_transfer_rate against
    0.1 Phi_0 + 0.15 Psi_0, the photon's against 0.08 Phi_1 + 0.12 Psi_1, the total
    inactive_transfer_rate against 0.15 (Phi_0 + Psi_0) + 0.12 (Phi_1 + Psi_1), the neutron's
    absorption_rate against (1 - 0.2 - 0.1) Phi_0 + (1 - 0.2 - 0.15) Psi_0, the photon's against
    (0.8 - 0.1 - 0.08) Phi_1 + (0.8 - 0.1 - 0.12) Psi_1, the photon's cross_species_transfer_rate
    against 0.15 Phi_0, the neutron's against 0, and the total absorption_rate against
    (1 - 0.2 - 0.15 - 0.1 - 0.05) Phi_0 + (0.8 - 0.1 - 0.08 - 0.04) Phi_1 + 0.65 Psi_0
    + 0.58 Psi_1, all-species absorption.
  IXS_TRUNC_SUM_ERR: |sum of the species balances - the total balance| / the total production.
  IXS_TRUNC_BALANCE_MAX: the largest |balance| / production_rate of the total and of each species.
  IXS_TRUNC_LAYOUT: 1 when species is keyed exactly neutron, photon and each holds
    inactive_transfer_rate.
  IXS_FULL_LAYOUT: 1 when species is keyed exactly neutron, photon and no table holds
    inactive_transfer_rate.
  IXS_FULL_BALANCE_MAX: as IXS_TRUNC_BALANCE_MAX for FULL.
A balance that is not finite gives inf in the BALANCE_MAX checks.
"""

import math
import os
import tempfile

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
SIGMA_T = [1.0, 0.8, 0.6, 0.5]
TRANSFERS = [(0, 0, 0.2), (1, 1, 0.1), (0, 1, 0.15), (0, 2, 0.1), (0, 3, 0.05), (1, 3, 0.08),
             (1, 2, 0.04), (2, 2, 0.1), (3, 3, 0.1), (2, 3, 0.1)]
UNTYPED_TRANSFERS = [(0, 0, 0.2), (1, 1, 0.1), (0, 2, 0.1), (0, 3, 0.05), (1, 2, 0.04),
                     (1, 3, 0.08)]
SOURCE = [1.0, 0.5, 0.25, 0.25]


def load_xs(typed):
    path = None
    if comm.rank == 0:
        with tempfile.NamedTemporaryFile("w", dir=os.getcwd(), suffix=".xs", delete=False) as f:
            path = f.name
            f.write("NUM_GROUPS 4\nNUM_MOMENTS 1\n")
            if typed:
                f.write("PARTICLE_TYPES_BEGIN\n")
                for g, name in enumerate(["neutron", "photon", "neutron", "photon"]):
                    f.write(f"{g} {name}\n")
                f.write("PARTICLE_TYPES_END\n")
            f.write("SIGMA_T_BEGIN\n")
            for g, value in enumerate(SIGMA_T):
                f.write(f"{g} {value}\n")
            f.write("SIGMA_T_END\nTRANSFER_MOMENTS_BEGIN\n")
            for g_from, g_to, value in TRANSFERS if typed else UNTYPED_TRANSFERS:
                f.write(f"M_GFROM_GTO_VAL 0 {g_from} {g_to} {value}\n")
            f.write("TRANSFER_MOMENTS_END\n")
    path = comm.bcast(path, root=0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    comm.Barrier()
    if comm.rank == 0:
        os.remove(path)
    return xs


def solve(num_groups):
    grid = OrthogonalMeshGenerator(node_sets=[[i / 8 for i in range(9)]]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=0.5, zmax=1.0), 1, True)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[
            {
                "groups_from_to": (0, num_groups - 1),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 500,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": load_xs(True)},
                {"block_ids": [1], "xs": load_xs(num_groups == 4)}],
        boundary_conditions=[
            {"name": name, "type": "isotropic", "group_strength": [1.0] * num_groups}
            for name in ("zmin", "zmax")
        ],
        volumetric_sources=[
            VolumetricSource(block_ids=[0, 1], group_strength=SOURCE[:num_groups])
        ],
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    phi = {}
    for block, (zmin, zmax) in enumerate([(0.0, 0.5), (0.5, 1.0)]):
        phi[block] = []
        for field in problem.GetScalarFluxFieldFunction(only_scalar_flux=True):
            ffi = FieldFunctionInterpolationVolume()
            ffi.SetOperationType("sum")
            ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, zmin=zmin, zmax=zmax))
            ffi.AddFieldFunction(field)
            ffi.Execute()
            phi[block].append(ffi.GetValue())
    return solver.ComputeBalanceTable(), phi


def err(value, ref):
    d = abs(value - ref) / abs(ref) if ref != 0.0 else abs(value)
    return d if math.isfinite(d) else math.inf


def balance_max(table):
    rows = [table] + list(table["species"].values())
    values = [abs(t["balance"]) / t["production_rate"] for t in rows]
    return max(values) if all(math.isfinite(v) for v in values) else math.inf


def keyed(species):
    return sorted(species) == ["neutron", "photon"]


if __name__ == "__main__":
    out = []
    table, flux = solve(2)
    phi, psi = flux[0], flux[1]
    species = table["species"]
    n, p = species["neutron"], species["photon"]
    hand = [
        (n["inactive_transfer_rate"], 0.1 * phi[0] + 0.15 * psi[0]),
        (p["inactive_transfer_rate"], 0.08 * phi[1] + 0.12 * psi[1]),
        (table["inactive_transfer_rate"], 0.15 * (phi[0] + psi[0]) + 0.12 * (phi[1] + psi[1])),
        (n["absorption_rate"], (1.0 - 0.2 - 0.1) * phi[0] + (1.0 - 0.2 - 0.15) * psi[0]),
        (p["absorption_rate"], (0.8 - 0.1 - 0.08) * phi[1] + (0.8 - 0.1 - 0.12) * psi[1]),
        (p["cross_species_transfer_rate"], 0.15 * phi[0]),
        (n["cross_species_transfer_rate"], 0.0),
        (table["absorption_rate"],
         (1.0 - 0.2 - 0.15 - 0.1 - 0.05) * phi[0] + (0.8 - 0.1 - 0.08 - 0.04) * phi[1]
         + 0.65 * psi[0] + 0.58 * psi[1]),
    ]
    out.append(f"IXS_TRUNC_HAND_MAX_ERR={max(err(a, b) for a, b in hand):.6e}")
    total = sum(t["balance"] for t in species.values())
    out.append(f"IXS_TRUNC_SUM_ERR={abs(total - table['balance']) / table['production_rate']:.6e}")
    out.append(f"IXS_TRUNC_BALANCE_MAX={balance_max(table):.6e}")
    trunc_layout = keyed(species) and all("inactive_transfer_rate" in t for t in species.values())
    out.append(f"IXS_TRUNC_LAYOUT={int(trunc_layout)}")

    table, _ = solve(4)
    rows = [table] + list(table["species"].values())
    full_layout = keyed(table["species"]) and not any("inactive_transfer_rate" in t for t in rows)
    out.append(f"IXS_FULL_LAYOUT={int(full_layout)}")
    out.append(f"IXS_FULL_BALANCE_MAX={balance_max(table):.6e}")
    if comm.rank == 0:
        for line in out:
            print(line)
