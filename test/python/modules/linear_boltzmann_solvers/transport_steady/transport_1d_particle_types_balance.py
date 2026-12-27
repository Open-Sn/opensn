#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Balance tables per particle species of steady-state problems, forward and adjoint.

H2 is an infinite medium with a closed form: a slab [0, 10] cm of 10 cells with reflecting faces and
two groups, a neutron group (sigma_t = 1, self-scatter 0.5) and a photon group (sigma_t = 0.1,
self-scatter 0.02) fed by the transfer 0 -> 1 of 0.3. The absorption of each species leaves out the
transfer to the other one, (0.5, 0.08), given as SIGMA_A (H2_SA) or inferred (H2_NOSA, H2_ADJ).
Per unit cross-section area:
  forward, a unit source in group 0, phi = (2, 7.5): neutron absorption 10, production 10,
    transfer 0; photon absorption 6, production 0, transfer 6; total absorption 10.
  adjoint, a unit source in group 1, phi = (7.5, 12.5): neutron absorption 37.5, production 0,
    transfer 37.5 (the transposed entry 0.3 times 12.5 times 10); photon absorption 10, production
    10, transfer 0; total absorption 10.

The other cases have no closed form. Their tables are compared with the group flux integrals
Phi_b,g of the same run over each block b. Four groups of the species (photon, neutron, neutron,
electron) and the materials A and B have transfers down and up in energy between the species, which
differ between the two materials, and a first-moment transfer between species that no rate may hold.
  MIX, MIX_ADJ: A on [0, 3] cm and B on [3, 10] cm, in the groupsets (0, 1) and (2, 3), so that the
    species of a group is not that of its index within its groupset. Forward with isotropic in-flow
    of strength (1, 2, 3, 4) on both faces; adjoint with vacuum faces and a source in every group.
  TRUNC: the same slab with groups 0 and 1 only, and A without its transfers from the omitted
    groups. The transfers into the omitted groups of the same species are the species' inactive
    transfer, those into omitted groups of another species stay in its absorption. Material C on
    [3, 10] cm has no particle types and no transfer between groups 0 and 1: its absorption
    subtracts every transfer, so all of its transfers into omitted groups are inactive.
  RZ: H2 with SIGMA_A in a cylinder (radius 1, height 1; isotropic in-flow (2, 7.5) on rmax, the
    other faces reflecting), where the rates are over the physical volume.
  W: the tungsten CEPXS library (50 electron, 30 photon, and 50 positron groups), whose CEPXS
    production terms are signed: 35 of its P0 transfers between species are negative, and 31 pairs
    of a source group and a receiving species have transfers of both signs. A slab of 0.01 cm in 4
    cells with vacuum faces, a unit source in every group, and isotropic scattering. The references
    use the P0 transfers and total cross sections that this input decodes from the file itself.

Checks:
  PTB_<case>_LAYOUT: 1 when species is keyed in the group order of first appearance and the total
    and each species hold exactly the expected keys.
  PTB_<case>_HAND_MAX_ERR (H2): the largest error of the absorption, production, and cross-species
    transfer of the species and the total against the values above, and of each species' in-flow
    against its out-flow; relative where the value is nonzero, absolute where it is zero.
  PTB_<case>_INTEGRAL_MAX_ERR (the others): the same for absorption, production, transfer, inactive
    transfer, and out-flow less in-flow. For the species s
      absorption = sum_b sum_{g in s} sigma_a,b,g Phi_b,g, sigma_a the total less the transfers to
        every group of s (C: to every group),
      transfer = sum_b sum_{g in s} sum_{h not in s} S_b(h -> g) Phi_b,h,
      out-flow - in-flow = the ComputeLeakage of the groups of s over the faces,
    with the transposed transfers in the adjoint. With vacuum faces the in-flow is 0.
  PTB_W_SIGNS: 1 when the decoded library holds those 35 negative transfers and 31 mixed pairs, all
    of them into the photon groups, and the photon transfer rate differs by more than half of its
    value from the sum with the negative transfers left out (1.8 times the rate) and from the sum
    of the magnitudes (2.6 times).
  PTB_MIX_INFLOW_MAX_ERR: the largest relative error of the species' in-flow over the total in-flow
    against (0.1, 0.5, 0.4): both groupsets have the same quadrature, so the in-flow of a group is
    its strength times one common factor.
  PTB_<case>_BALANCE_MAX: the largest |balance| / (|production| + |inflow| + |transfer|) of the
    species and the total.
  PTB_<case>_SUM_MAX: the largest difference between the sum of the species' production, in-flow,
    out-flow, or balance and the total's, over the total |production| + |inflow|.
  PTB_<H2 case>_VS_UNTYPED: the largest relative difference between the total table and the table
    of the same data without PARTICLE_TYPES, which has no species tables.
The solve of H2_NOSA with particle types, and no other, logs its tables (compute_balance=True). A
log check passes on any later line that has its value, so each value it reads in a species block
differs from those in the blocks after it.
"""

import math
import os
import struct
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.source import VolumetricSource
    from pyopensn.aquad import GLProductQuadrature1DSlab, GLCProductQuadrature2DRZ
    from pyopensn.solver import (
        DiscreteOrdinatesProblem,
        DiscreteOrdinatesCurvilinearProblem,
        SteadyStateSourceSolver,
    )
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
    from pyopensn.logvol import RPPLogicalVolume

RATE_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate", "balance"}


class Material:
    """sigma_t, the P0 transfers (from, to, value), the species or None, and SIGMA_A or None."""

    def __init__(self, sigma_t, transfers, species, sigma_a=None, p1=()):
        self.sigma_t = sigma_t
        self.transfers = transfers
        self.species = species
        self.sigma_a = sigma_a
        self.p1 = p1

    def load(self):
        lines = [f"NUM_GROUPS {len(self.sigma_t)}", f"NUM_MOMENTS {2 if self.p1 else 1}"]

        def section(name, values):
            lines.extend([f"{name}_BEGIN"] + [f"{g} {v}" for g, v in enumerate(values)]
                         + [f"{name}_END"])

        if self.species:
            section("PARTICLE_TYPES", self.species)
        section("SIGMA_T", self.sigma_t)
        if self.sigma_a:
            section("SIGMA_A", self.sigma_a)
        lines.append("TRANSFER_MOMENTS_BEGIN")
        lines.extend(f"M_GFROM_GTO_VAL 0 {f} {t} {v!r}" for f, t, v in self.transfers)
        lines.extend(f"M_GFROM_GTO_VAL 1 {f} {t} {v!r}" for f, t, v in self.p1)
        lines.append("TRANSFER_MOMENTS_END")
        # Each rank reads its own copy of the file.
        path = f"transport_1d_particle_types_balance_r{rank}.xs"
        with open(path, "w") as f:
            f.write("\n".join(lines) + "\n")
        xs = MultiGroupXS()
        try:
            xs.LoadFromOpenSn(path)
        finally:
            os.remove(path)
        return xs


class CEPXSMaterial(Material):
    """A material of a binary CEPXS library, with its total cross section and P0 transfers read
    here: Fortran records of a title, eight integers, the group structure, and one table for each
    moment, with a column of rows for each receiving group. The row of the self-scatter holds the
    transfer from the group itself and the k-th row after it that from k groups before."""

    def __init__(self, path, species):
        self.path = path
        self.order = list(dict.fromkeys(species))
        records = []
        with open(path, "rb") as f:
            while marker := f.read(4):
                records.append(f.read(struct.unpack("<I", marker)[0]))
                f.read(4)
        num_groups, _, num_rows, total_row, self_row = struct.unpack("<5i", records[1][:20])
        table = struct.unpack(f"<{num_groups * num_rows}d", records[3])
        transfers = []
        for g_to in range(num_groups):
            for row in range(total_row, num_rows):
                g_from = g_to - (row - (self_row - 1))
                value = table[num_rows * g_to + row]
                if 0 <= g_from < num_groups and value != 0.0:
                    transfers.append((g_from, g_to, value))
        sigma_t = [table[num_rows * g + total_row - 1] for g in range(num_groups)]
        super().__init__(sigma_t, transfers, species)

    def load(self):
        xs = MultiGroupXS()
        xs.LoadFromCEPXS(self.path, material_id=0, csda_format=False, particle_order=self.order)
        return xs


NP = ("neutron", "photon")
H2_TRANSFERS = [(0, 0, 0.5), (0, 1, 0.3), (1, 1, 0.02)]
H2_NOSA = Material((1.0, 0.1), H2_TRANSFERS, NP)
H2_SA = Material((1.0, 0.1), H2_TRANSFERS, NP, (0.5, 0.08))
H2_UNTYPED = Material((1.0, 0.1), H2_TRANSFERS, None)

PNNE = ("photon", "neutron", "neutron", "electron")
A = Material((1.0, 0.8, 0.5, 2.0),
             [(0, 0, 0.3), (0, 1, 0.1), (0, 3, 0.05), (1, 0, 0.15), (1, 1, 0.2), (1, 2, 0.12),
              (2, 0, 0.04), (2, 2, 0.1), (2, 3, 0.06), (3, 0, 0.25), (3, 3, 0.5)],
             PNNE, p1=[(1, 0, 0.05)])
B = Material((0.6, 1.2, 0.9, 1.5),
             [(0, 0, 0.1), (0, 2, 0.07), (1, 1, 0.3), (1, 2, 0.2), (1, 3, 0.08), (2, 1, 0.03),
              (2, 2, 0.2), (3, 0, 0.11), (3, 1, 0.09), (3, 3, 0.4)],
             PNNE, p1=[(0, 2, 0.02)])
C = Material((0.6, 1.2, 0.9, 1.5),
             [(0, 0, 0.1), (0, 2, 0.07), (0, 3, 0.02), (1, 1, 0.3), (1, 2, 0.2), (1, 3, 0.08)],
             None)
# A without the transfers from groups 2 and 3, which a problem without those groups refuses
A2 = Material(A.sigma_t, [t for t in A.transfers if t[0] < 2], PNNE, p1=A.p1)
MIX_INFLOW = [1.0, 2.0, 3.0, 4.0]
W_LENGTH = 0.01


def gain_of(row):
    """The scale of a balance. Magnitudes, so that a rate of the wrong sign cannot make it
    negative."""
    return sum(abs(row.get(key, 0.0))
               for key in ("production_rate", "inflow_rate", "cross_species_transfer_rate"))


def solve(problem, log_balance=False):
    solver = SteadyStateSourceSolver(problem=problem, compute_balance=log_balance,
                                     ags_tolerance=1.0e-12, max_ags_iterations=100)
    solver.Initialize()
    solver.Execute()
    return solver.ComputeBalanceTable()


def slab_problem(materials, groupsets, source, boundary, adjoint=False):
    """The slab with the materials on its halves (or one on all of it)."""
    grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(11)]]).Execute()
    grid.SetUniformBlockID(0)
    if len(materials) == 2:
        grid.SetBlockIDFromLogicalVolume(
            RPPLogicalVolume(infx=True, infy=True, zmin=3.0, zmax=11.0), 1, True)
    xs = [material.load() for material in materials]
    order = max(x.scattering_order for x in xs)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=groupsets[-1][1] + 1,
        groupsets=[
            {
                "groups_from_to": groups,
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=8, scattering_order=order),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 1000,
                "gmres_restart_interval": 30,
            }
            for groups in groupsets
        ],
        xs_map=[{"block_ids": [b], "xs": x} for b, x in enumerate(xs)],
        volumetric_sources=[VolumetricSource(block_ids=list(range(len(xs))),
                                             group_strength=source)],
        boundary_conditions=[dict(boundary, name=name) for name in ("zmin", "zmax")],
        options={"adjoint": adjoint, "verbose_inner_iterations": False,
                 "verbose_outer_iterations": False},
    )


def rz_problem():
    grid = OrthogonalMeshGenerator(node_sets=[[i / 4 for i in range(5)], [0.0, 0.5, 1.0]],
                                   coord_sys="cylindrical").Execute()
    grid.SetUniformBlockID(0)
    return DiscreteOrdinatesCurvilinearProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLCProductQuadrature2DRZ(n_polar=4, n_azimuthal=8,
                                                               scattering_order=0),
                "angle_aggregation_type": "azimuthal",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 1000,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": H2_SA.load()}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 0.0])],
        boundary_conditions=[{"name": name, "type": "reflecting"}
                             for name in ("rmin", "zmin", "zmax")]
        + [{"name": "rmax", "type": "isotropic", "group_strength": [2.0, 7.5]}],
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
    )


def flux_integrals(problem, volume, num_groups):
    """Integral of each group's scalar flux over the logical volume (physical measure)."""
    phi = problem.GetScalarFluxFieldFunction(only_scalar_flux=True)
    values = []
    for g in range(num_groups):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("sum")
        ffi.SetLogicalVolume(volume)
        ffi.AddFieldFunction(phi[g])
        ffi.Execute()
        values.append(ffi.GetValue())
    return values


def err(value, ref):
    """Relative error where ref is nonzero, absolute error where it is zero; NaN gives inf."""
    d = abs(value - ref) / abs(ref) if ref != 0.0 else abs(value)
    return d if math.isfinite(d) else math.inf


def finite_max(values):
    return max(v if math.isfinite(v) else math.inf for v in values)


def references(materials, phi, species, source, volumes, net_outflow, adjoint):
    """The rates of the species and the total from the flux integrals phi[block][group]."""
    groups = range(len(species))
    zero = ("absorption_rate", "production_rate", "cross_species_transfer_rate",
            "inactive_transfer_rate", "net_outflow")
    ref = {name: dict.fromkeys(zero, 0.0) for name in [*species, "total"]}
    for g in groups:
        for row in (ref[species[g]], ref["total"]):
            row["production_rate"] += source[g] * sum(volumes)
            row["net_outflow"] += net_outflow[g]
    for material, integral in zip(materials, phi):
        for g in groups:
            ref[species[g]]["absorption_rate"] += material.sigma_t[g] * integral[g]
            ref["total"]["absorption_rate"] += material.sigma_t[g] * integral[g]
        for f, t, value in material.transfers:
            if adjoint:
                f, t = t, f
            if f not in groups:
                continue
            same = material.species is None or material.species[f] == material.species[t]
            ref["total"]["absorption_rate"] -= value * integral[f]
            if same:
                ref[species[f]]["absorption_rate"] -= value * integral[f]
            if t not in groups:
                ref["total"]["inactive_transfer_rate"] += value * integral[f]
                if same:
                    ref[species[f]]["inactive_transfer_rate"] += value * integral[f]
            elif not same:
                ref[species[t]]["cross_species_transfer_rate"] += value * integral[f]
    return ref


def no_inflow(ref):
    """Vacuum faces: the out-flow is the leakage, and not only its difference from the in-flow."""
    for row in ref.values():
        row["inflow_rate"] = 0.0


def rows_of(table):
    return {**table.get("species", {}), "total": table}


def rates_max_err(table, ref):
    errors = []
    for name, values in ref.items():
        row = rows_of(table).get(name)
        if row is None:
            return math.inf
        for key, value in values.items():
            if key == "net_outflow":
                errors.append(err(row["outflow_rate"] - row["inflow_rate"], value))
            elif key in row:
                errors.append(err(row[key], value))
            elif value != 0.0 and not (name == "total" and key == "cross_species_transfer_rate"):
                return math.inf
    return finite_max(errors)


def judge(case, table, species, inactive=False):
    """The checks common to all cases."""
    keys = RATE_KEYS | ({"inactive_transfer_rate"} if inactive else set())
    tables = table.get("species", {})
    layout = (list(tables) == list(dict.fromkeys(species)) and set(table) == keys | {"species"}
              and all(set(t) == keys | {"cross_species_transfer_rate"} for t in tables.values()))
    lines = [f"PTB_{case}_LAYOUT={int(layout)}"]
    balances = [abs(row["balance"]) / gain_of(row) for row in rows_of(table).values()]
    lines.append(f"PTB_{case}_BALANCE_MAX={finite_max(balances):.6e}")
    sums = [abs(sum(t[key] for t in tables.values()) - table[key]) / gain_of(table)
            for key in ("production_rate", "inflow_rate", "outflow_rate", "balance")]
    lines.append(f"PTB_{case}_SUM_MAX={finite_max(sums):.6e}")
    return lines


def h2_case(case, material, adjoint=False):
    source = [0.0, 1.0] if adjoint else [1.0, 0.0]
    rates = ("absorption_rate", "production_rate", "cross_species_transfer_rate")
    if adjoint:
        hand = {"neutron": (37.5, 0.0, 37.5), "photon": (10.0, 10.0, 0.0), "total": (10.0, 10.0)}
    else:
        hand = {"neutron": (10.0, 10.0, 0.0), "photon": (6.0, 0.0, 6.0), "total": (10.0, 10.0)}
    hand = {name: dict(zip(rates, values)) for name, values in hand.items()}

    def table_of(data, log_balance=False):
        problem = slab_problem([data], [(0, 1)], source, {"type": "reflecting"}, adjoint)
        return solve(problem, log_balance)

    table = table_of(material, log_balance=case == "H2_NOSA")
    lines = judge(case, table, NP)
    reflected = [err(t["inflow_rate"], t["outflow_rate"])
                 for t in table.get("species", {}).values()]
    lines.append(f"PTB_{case}_HAND_MAX_ERR="
                 f"{finite_max([rates_max_err(table, hand)] + reflected):.6e}")
    plain = table_of(H2_UNTYPED)
    untyped = [err(table[key], plain[key]) for key in RATE_KEYS - {"balance"}]
    untyped.append(abs(table["balance"] - plain["balance"]) / gain_of(plain))
    lines.append(f"PTB_{case}_VS_UNTYPED="
                 f"{finite_max(untyped) if set(plain) == RATE_KEYS else math.inf:.6e}")
    return lines


def integral_case(case, materials, source, boundary, groupsets, adjoint=False):
    problem = slab_problem(materials, groupsets, source, boundary, adjoint)
    table = solve(problem)
    num_groups = groupsets[-1][1] + 1
    species = PNNE[:num_groups]
    phi = [flux_integrals(problem, RPPLogicalVolume(infx=True, infy=True, zmin=a, zmax=b),
                          num_groups) for a, b in ((0.0, 3.0), (3.0, 10.0))]
    leakage = problem.ComputeLeakage(["zmin", "zmax"])
    net = [float(leakage["zmin"][g] + leakage["zmax"][g]) for g in range(num_groups)]
    ref = references(materials, phi, species, source, (3.0, 7.0), net, adjoint)
    if boundary["type"] == "vacuum":
        no_inflow(ref)
    lines = judge(case, table, species, inactive=num_groups < len(PNNE))
    lines.append(f"PTB_{case}_INTEGRAL_MAX_ERR={rates_max_err(table, ref):.6e}")
    if case == "MIX":
        share = finite_max([err(table["species"].get(s, table)["inflow_rate"]
                                / abs(table["inflow_rate"]), ref)
                            for s, ref in (("photon", 0.1), ("neutron", 0.5), ("electron", 0.4))])
        lines.append(f"PTB_MIX_INFLOW_MAX_ERR={share:.6e}")
    return lines


def w_case():
    species = ["electron"] * 50 + ["photon"] * 30 + ["positron"] * 50
    material = CEPXSMaterial(
        os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../assets/xs",
                                     "W_50ge_30gp_50gpos_p15_CEPXS_standard.bxslib")), species)
    grid = OrthogonalMeshGenerator(node_sets=[[W_LENGTH * i / 4 for i in range(5)]]).Execute()
    grid.SetUniformBlockID(0)
    source = [1.0] * len(species)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=len(species),
        groupsets=[{
            "groups_from_to": (0, len(species) - 1),
            "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.0e-13,
            "l_max_its": 1000,
            "gmres_restart_interval": 100,
        }],
        xs_map=[{"block_ids": [0], "xs": material.load()}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=source)],
        boundary_conditions=[{"name": name, "type": "vacuum"} for name in ("zmin", "zmax")],
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
    )
    table = solve(problem)
    phi = flux_integrals(problem, RPPLogicalVolume(infx=True, infy=True, infz=True), len(species))
    leakage = problem.ComputeLeakage(["zmin", "zmax"])
    net = [float(leakage["zmin"][g] + leakage["zmax"][g]) for g in range(len(species))]
    ref = references([material], [phi], species, source, (W_LENGTH,), net, False)
    no_inflow(ref)
    lines = judge("W", table, species)
    lines.append(f"PTB_W_INTEGRAL_MAX_ERR={rates_max_err(table, ref):.6e}")

    # The signs of the transfers matter: negative ones left out, or taken with their magnitude.
    crossing = [(f, t, v) for f, t, v in material.transfers if species[f] != species[t]]
    pairs = {}
    for f, t, v in crossing:
        pairs.setdefault((f, species[t]), set()).add(v > 0.0)
    negative = [t for _, t, v in crossing if v < 0.0]
    signs = (len(negative) == 35 and all(species[t] == "photon" for t in negative)
             and sum(len(pair) == 2 for pair in pairs.values()) == 31)
    rate = ref["photon"]["cross_species_transfer_rate"]
    for wrong in (lambda v: max(v, 0.0), abs):
        other = sum(wrong(v) * phi[f] for f, t, v in crossing if species[t] == "photon")
        signs = signs and abs(other - rate) > 0.5 * abs(rate)
    lines.append(f"PTB_W_SIGNS={int(signs)}")
    return lines


def rz_case():
    problem = rz_problem()
    table = solve(problem)
    phi = flux_integrals(problem, RPPLogicalVolume(infx=True, infy=True, infz=True), 2)
    lines = judge("RZ", table, NP)
    # The flux is uniform and isotropic, so no species has a net out-flow.
    ref = references([H2_SA], [phi], NP, [1.0, 0.0], (math.pi,), (0.0, 0.0), False)
    lines.append(f"PTB_RZ_INTEGRAL_MAX_ERR={rates_max_err(table, ref):.6e}")
    return lines


if __name__ == "__main__":
    out = []
    out += h2_case("H2_SA", H2_SA)
    out += h2_case("H2_NOSA", H2_NOSA)
    out += h2_case("H2_ADJ", H2_NOSA, adjoint=True)
    isotropic = {"type": "isotropic", "group_strength": MIX_INFLOW}
    split = [(0, 1), (2, 3)]
    out += integral_case("MIX", (A, B), [1.0, 0.5, 0.25, 0.0], isotropic, split)
    out += integral_case("MIX_ADJ", (A, B), [0.5, 1.0, 0.25, 2.0], {"type": "vacuum"}, split,
                         adjoint=True)
    out += integral_case("TRUNC", (A2, C), [1.0, 0.5], dict(isotropic, group_strength=[1.0, 2.0]),
                         [(0, 1)])
    out += rz_case()
    out += w_case()
    if rank == 0:
        for line in out:
            print(line)
