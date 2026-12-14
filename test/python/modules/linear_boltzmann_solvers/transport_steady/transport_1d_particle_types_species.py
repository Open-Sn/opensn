#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Particle species of cross sections in Python: readers, Combine, and the species map of a problem.

The data are those of transport_1d_particle_types_native_xs.py: group 0 a neutron group
(sigma_t = 1, self-scatter 0.5), group 1 a photon group (sigma_t = 0.1, self-scatter 0.02), and
the neutron-to-photon transfer 0 -> 1 of 0.3. Without SIGMA_A, the absorption counts only the
transfers to groups of the same species: (1 - 0.5, 0.1 - 0.02) = (0.5, 0.08). Without species
every transfer counts: 1 - (0.5 + 0.3) = 0.19999999999999996 in group 0.

Checks (each flag is 1 when the check holds):
  PTYPES_SP_NATIVE_TYPES, PTYPES_SP_NATIVE_UNTYPED_EMPTY: xs.particle_types of a native file with
    and without the PARTICLE_TYPES section (["neutron", "photon"] and []).
  PTYPES_SP_CEPXS_LABELED, PTYPES_SP_CEPXS_UNKNOWN: the W CEPXS library of iv1a with
    particle_order (50 electron, 30 photon, 50 positron groups) and without it (130 "unknown").
  PTYPES_SP_OPENMC_SIGMA_A_<g>, PTYPES_SP_OPENMC_TYPES: particle_types_mgxs.h5 set h2 loaded with
    particle_types=["neutron", "photon"]: the absorption (exact) and the species.
  PTYPES_SP_OPENMC_UNTYPED_SIGMA_A_<g>, PTYPES_SP_OPENMC_UNTYPED_TYPES_EMPTY: the same set loaded
    without particle_types.
  PTYPES_SP_OPENMC_LENGTH_REFUSED, PTYPES_SP_OPENMC_NAME_REFUSED, PTYPES_SP_OPENMC_FISSION_REFUSED:
    a wrong number of particle types, an unknown name ("Photon"), and fission in a photon group
    (set h2_photon_fission) raise ValueError with the expected message.
  PTYPES_SP_COMBINE_REFUSED: Combine of the typed data and the untyped data with the transfer
    0 -> 1 raises RuntimeError naming input 1 and the transfer.
  PTYPES_SP_COMBINE_SAME_SPECIES: Combine of the typed data and untyped data without that transfer
    gives the species ["neutron", "photon"].
  PTYPES_SP_PROBLEM_SAME_SPECIES: a problem with the typed data on block 0 and untyped data
    without the transfer on block 1 is built.
  PTYPES_SP_PROBLEM_CROSSING_REFUSED: a problem with the typed data on block 0 and the untyped data
    with the transfer 0 -> 1 on block 1 is refused, naming block 1 and the transfer.
  PTYPES_SP_PROBLEM_CONFLICT_REFUSED: a problem whose blocks give group 0 the species neutron and
    photon is refused.
  PTYPES_SP_SETXSMAP_REFUSED: SetXSMap with the untyped data with the transfer on block 1 is
    refused by the problem of PTYPES_SP_PROBLEM_SAME_SPECIES.

Untyped fission data without transfers (sigma_f = 0.125 and 0.0625, nu = 2.5, chi = (1, 0)), and
the same data with fission in group 0 only:
  PTYPES_SP_COMBINE_FISSION_REFUSED: Combine of the typed data and the fission data in group 1
    raises ValueError: the untyped input takes the photon species of group 1.
  PTYPES_SP_COMBINE_FISSION_NEUTRON: Combine with fission in group 0 only gives the species
    ["neutron", "photon"] and sigma_f (0.0625, 0).
  PTYPES_SP_COMBINE_FISSION_UNTYPED: Combine of untyped data with the fission data in group 1
    gives no species and sigma_f (0.0625, 0.03125).
  PTYPES_SP_PROBLEM_FISSION_REFUSED: a problem with the typed data on block 0 and the fission data
    in group 1 on block 1 is refused, naming block 1 and sigma_f in group 1.
  PTYPES_SP_PROBLEM_FISSION_NEUTRON, PTYPES_SP_PROBLEM_FISSION_UNTYPED: a problem with the typed
    data and fission in group 0 only, and one with the untyped data and the fission data in group
    1, are built.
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
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem
    from pyopensn.logvol import RPPLogicalVolume

OPENMC_FILE = "particle_types_mgxs.h5"
CEPXS_FILE = "../../../../assets/xs/W_50ge_30gp_50gpos_p15_CEPXS_standard.bxslib"


def xs_text(species, crossing=0.3):
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1"]
    if species:
        lines += ["PARTICLE_TYPES_BEGIN"] + [f"{g} {s}" for g, s in enumerate(species)]
        lines += ["PARTICLE_TYPES_END"]
    lines += ["SIGMA_T_BEGIN", "0 1.0", "1 0.1", "SIGMA_T_END", "TRANSFER_MOMENTS_BEGIN",
              "M_GFROM_GTO_VAL 0 0 0 0.5"]
    if crossing:
        lines.append(f"M_GFROM_GTO_VAL 0 0 1 {crossing!r}")
    lines += ["M_GFROM_GTO_VAL 0 1 1 0.02", "TRANSFER_MOMENTS_END"]
    return "\n".join(lines) + "\n"


def fission_text(sigma_f_1):
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1", "SIGMA_T_BEGIN", "0 1.0", "1 0.1", "SIGMA_T_END",
             "SIGMA_F_BEGIN", "0 0.125", f"1 {sigma_f_1!r}", "SIGMA_F_END",
             "NU_BEGIN", "0 2.5", "1 2.5", "NU_END", "CHI_BEGIN", "0 1.0", "1 0.0", "CHI_END"]
    return "\n".join(lines) + "\n"


def load_native(tag, text):
    # Each rank reads its own copy of the file.
    path = f"transport_1d_particle_types_species_{tag}_r{rank}.xs"
    with open(path, "w") as f:
        f.write(text)
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def load_openmc(dataset, particle_types=None):
    xs = MultiGroupXS()
    if particle_types is None:
        xs.LoadFromOpenMC(OPENMC_FILE, dataset, 294.0)
    else:
        xs.LoadFromOpenMC(OPENMC_FILE, dataset, 294.0, particle_types=particle_types)
    return xs


def refused(error_type, message, action):
    """1 when action raises error_type whose message contains every part of message, else 0."""
    try:
        action()
    except error_type as err:
        return int(all(part in str(err) for part in message))
    return 0


def make_problem(xs0, xs1):
    nodes = [float(i) for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=5.0, zmax=11.0), 1, True)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs0}, {"block_ids": [1], "xs": xs1}],
        options={"verbose_inner_iterations": False},
    )


if __name__ == "__main__":
    out = {}
    typed = load_native("typed", xs_text(["neutron", "photon"]))
    untyped = load_native("untyped", xs_text([]))
    untyped_same = load_native("untyped_same", xs_text([], crossing=None))

    out["NATIVE_TYPES"] = int(typed.particle_types == ["neutron", "photon"])
    out["NATIVE_UNTYPED_EMPTY"] = int(untyped.particle_types == [])

    labeled = MultiGroupXS()
    labeled.LoadFromCEPXS(CEPXS_FILE, material_id=0, csda_format=False,
                          particle_order=["electron", "photon", "positron"])
    out["CEPXS_LABELED"] = int(
        labeled.particle_types == ["electron"] * 50 + ["photon"] * 30 + ["positron"] * 50)
    unknown = MultiGroupXS()
    unknown.LoadFromCEPXS(CEPXS_FILE, material_id=0, csda_format=False)
    out["CEPXS_UNKNOWN"] = int(unknown.particle_types == ["unknown"] * 130)

    openmc = load_openmc("h2", ["neutron", "photon"])
    out["OPENMC_SIGMA_A_0"] = openmc.sigma_a[0]
    out["OPENMC_SIGMA_A_1"] = openmc.sigma_a[1]
    out["OPENMC_TYPES"] = int(openmc.particle_types == ["neutron", "photon"])
    openmc_plain = load_openmc("h2")
    out["OPENMC_UNTYPED_SIGMA_A_0"] = openmc_plain.sigma_a[0]
    out["OPENMC_UNTYPED_SIGMA_A_1"] = openmc_plain.sigma_a[1]
    out["OPENMC_UNTYPED_TYPES_EMPTY"] = int(openmc_plain.particle_types == [])

    out["OPENMC_LENGTH_REFUSED"] = refused(
        ValueError,
        ["particle_types has 1 entries, but", "has 2 groups. Give one particle type per group."],
        lambda: load_openmc("h2", ["neutron"]))
    out["OPENMC_NAME_REFUSED"] = refused(
        ValueError,
        ['Unknown particle type "Photon" in particle_types. Expected neutron, photon, electron, '
         'or positron.'],
        lambda: load_openmc("h2", ["neutron", "Photon"]))
    out["OPENMC_FISSION_REFUSED"] = refused(
        ValueError,
        ['OpenMC cross sections "h2_photon_fission" in',
         ": fission is nonzero in group 1, a photon group. Fission data must vanish outside the "
         "neutron groups."],
        lambda: load_openmc("h2_photon_fission", ["neutron", "photon"]))

    out["COMBINE_REFUSED"] = refused(
        RuntimeError,
        ["Cross section 1 of the combination has no particle types but transfers from group 0 to "
         "group 1, between neutron and photon groups of the combined cross section; label it."],
        lambda: MultiGroupXS.Combine([(typed, 0.5), (untyped, 0.5)]))
    combined = MultiGroupXS.Combine([(typed, 0.5), (untyped_same, 0.5)])
    out["COMBINE_SAME_SPECIES"] = int(combined.particle_types == ["neutron", "photon"])

    problem = make_problem(typed, untyped_same)
    out["PROBLEM_SAME_SPECIES"] = 1
    out["PROBLEM_CROSSING_REFUSED"] = refused(
        ValueError,
        ["Material on block 1 has no particle types but transfers between neutron and photon "
         "groups (from group 0 to group 1); label it."],
        lambda: make_problem(typed, untyped))
    photon_neutron = load_native("pn", xs_text(["photon", "neutron"]))
    out["PROBLEM_CONFLICT_REFUSED"] = refused(
        ValueError,
        ["Materials assign conflicting particle species to group 0: neutron on block 0 and photon "
         "on block 1."],
        lambda: make_problem(typed, photon_neutron))
    out["SETXSMAP_REFUSED"] = refused(
        ValueError,
        ["Material on block 1 has no particle types but transfers between neutron and photon"],
        lambda: problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": typed},
                                         {"block_ids": [1], "xs": untyped}]))

    fission_g1 = load_native("fission_g1", fission_text(0.0625))
    fission_g0 = load_native("fission_g0", fission_text(0.0))
    out["COMBINE_FISSION_REFUSED"] = refused(
        ValueError,
        ["Combined cross sections: sigma_f is nonzero in group 1, a photon group. Fission data "
         "must vanish outside the neutron groups. An input without particle types takes the "
         "species of the others."],
        lambda: MultiGroupXS.Combine([(typed, 0.5), (fission_g1, 0.5)]))
    combined = MultiGroupXS.Combine([(typed, 0.5), (fission_g0, 0.5)])
    out["COMBINE_FISSION_NEUTRON"] = int(combined.particle_types == ["neutron", "photon"]
                                         and list(combined.sigma_f) == [0.0625, 0.0])
    combined = MultiGroupXS.Combine([(untyped_same, 0.5), (fission_g1, 0.5)])
    out["COMBINE_FISSION_UNTYPED"] = int(combined.particle_types == []
                                         and list(combined.sigma_f) == [0.0625, 0.03125])
    out["PROBLEM_FISSION_REFUSED"] = refused(
        ValueError,
        ["Material on block 1 has no particle types and takes the species of the problem: sigma_f "
         "is nonzero in group 1, a photon group. Fission data must vanish outside the neutron "
         "groups."],
        lambda: make_problem(typed, fission_g1))
    make_problem(typed, fission_g0)
    out["PROBLEM_FISSION_NEUTRON"] = 1
    make_problem(untyped_same, fission_g1)
    out["PROBLEM_FISSION_UNTYPED"] = 1

    if rank == 0:
        for key, value in out.items():
            if isinstance(value, float):
                print(f"PTYPES_SP_{key}={value:.17e}")
            else:
                print(f"PTYPES_SP_{key}={value}")
