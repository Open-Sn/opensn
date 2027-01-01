#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Particle species of cross sections in Python: the readers, Combine, and the species of a problem.

Group 0 is a neutron group (sigma_t = 1, self-scatter 0.5), group 1 a photon group (sigma_t = 0.1,
self-scatter 0.02) fed by the transfer 0 -> 1 of 0.3. Without SIGMA_A, the absorption leaves out the
transfer between the species, (0.5, 0.08). Without species every transfer counts, 1 - 0.8 in group
0. The unit tests of the readers and of the species map hold the rules; this input checks that they
reach Python, with the exception types.

Checks, 1 when they hold on every rank; an error must also have the same text on every rank:
  PTYPES_SP_NATIVE: xs.particle_types and xs.sigma_a of a native file with the PARTICLE_TYPES
    section and without it.
  PTYPES_SP_CEPXS: xs.particle_types of the tungsten CEPXS library (50 electron, 30 photon, and 50
    positron groups) with particle_order, and without it ("unknown").
  PTYPES_SP_OPENMC: as PTYPES_SP_NATIVE for an OpenMC library, which this input writes, loaded with
    and without particle_types=["neutron", "photon"].
  PTYPES_SP_OPENMC_REFUSED: a wrong number of particle types and an unknown name ("Photon") raise
    ValueError.
  PTYPES_SP_COMBINE: Combine of the labeled data and data without species and without the transfer
    0 -> 1 has the species of the labeled data.
  PTYPES_SP_COMBINE_REFUSED: with the transfer 0 -> 1 it raises RuntimeError.
  PTYPES_SP_PROBLEM_REFUSED: problems whose blocks give group 0 two species, whose block without
    species transfers between groups of two species, or whose block without species has fission in
    the photon group raise ValueError naming the block; so does SetXSMap.
  PTYPES_SP_CSDA_REFUSED: a problem with csda_enabled=True and a file that declares an electron
    group without stopping power raises ValueError.
"""

import os
import sys

import h5py
import numpy as np
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem
    from pyopensn.logvol import RPPLogicalVolume

CEPXS_FILE = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "../../../../assets/xs",
                 "W_50ge_30gp_50gpos_p15_CEPXS_standard.bxslib"))
NP = ["neutron", "photon"]
SIGMA_T = [1.0, 0.1]
SAME = [(0, 0, 0.5), (1, 1, 0.02)]
CROSSING = SAME + [(0, 1, 0.3)]
TYPED_SIGMA_A = [0.5, 0.08]
UNTYPED_SIGMA_A = [1.0 - (0.5 + 0.3), 0.08]


def load_file(suffix, write, load):
    """Each rank writes and reads its own copy of the file."""
    path = f"transport_1d_particle_types_species_r{rank}.{suffix}"
    write(path)
    xs = MultiGroupXS()
    try:
        load(xs, path)
    finally:
        os.remove(path)
    return xs


def native(species, transfers=CROSSING, fission=None):
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1"]
    sections = {"SIGMA_T": SIGMA_T}
    if species:
        sections["PARTICLE_TYPES"] = species
    if fission:
        sections.update({"SIGMA_F": fission, "NU": [2.5, 2.5], "CHI": [1.0, 0.0]})
    for name, values in sections.items():
        lines += [f"{name}_BEGIN"] + [f"{g} {v}" for g, v in enumerate(values)] + [f"{name}_END"]
    lines += ["TRANSFER_MOMENTS_BEGIN"]
    lines += [f"M_GFROM_GTO_VAL 0 {f} {t} {v!r}" for f, t, v in transfers]
    lines += ["TRANSFER_MOMENTS_END"]

    def write(path):
        with open(path, "w") as f:
            f.write("\n".join(lines) + "\n")

    return load_file("xs", write, lambda xs, path: xs.LoadFromOpenSn(path))


def openmc(**kwargs):
    """The same data as an isotropic OpenMC set at 294 K, every scattering pair stored."""

    def write(path):
        with h5py.File(path, "w") as f:
            f.attrs["filetype"] = np.bytes_("mgxs")
            f.attrs["version"] = np.array([1, 0])
            f.attrs["energy_groups"] = np.int64(2)
            f.attrs["delayed_groups"] = np.int64(0)
            group = f.create_group("set")
            group.attrs["fissionable"] = False
            group.attrs["order"] = np.int64(0)
            group.attrs["representation"] = np.bytes_("isotropic")
            group.attrs["scatter_format"] = np.bytes_("legendre")
            group.attrs["scatter_shape"] = np.bytes_("[G][G'][Order]")
            xs = group.create_group("294K")
            xs["total"] = np.array(SIGMA_T)
            matrix = np.zeros((2, 2))
            for g_from, g_to, value in CROSSING:
                matrix[g_from, g_to] = value
            scatter = xs.create_group("scatter_data")
            scatter["g_min"] = np.array([1, 1], dtype=np.int32)
            scatter["g_max"] = np.array([2, 2], dtype=np.int32)
            scatter["scatter_matrix"] = matrix.flatten()

    return load_file("h5", write,
                     lambda xs, path: xs.LoadFromOpenMC(path, "set", 294.0, **kwargs))


def refused(error_type, message, action):
    """True when the action raises error_type on every rank, with one text, but for the rank in the
    name of its file, that contains every part. Collective."""
    text = None
    try:
        action()
    except error_type as error:
        text = str(error).replace(f"_r{rank}.", "_r.")
    texts = comm.allgather(text)
    good = all(t is not None and t == texts[0] and all(part in t for part in message)
               for t in texts)
    if not good and rank == 0:
        print(f"not refused with {message} on every rank: {texts}")
    return good


def make_problem(xs0, xs1, csda=False):
    grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(11)]]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=5.0, zmax=11.0), 1, True)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[{
            "groups_from_to": (0, 1),
            "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
        }],
        xs_map=[{"block_ids": [0], "xs": xs0}, {"block_ids": [1], "xs": xs1}],
        options={"csda_enabled": csda, "verbose_inner_iterations": False},
    )


def data_is(xs, species, sigma_a):
    return (xs.particle_types == species and len(xs.sigma_a) == len(sigma_a)
            and all(abs(value - ref) <= 1.0e-15 for value, ref in zip(xs.sigma_a, sigma_a)))


if __name__ == "__main__":
    out = {}
    typed = native(NP)
    untyped = native([])
    same = native([], SAME)
    out["NATIVE"] = data_is(typed, NP, TYPED_SIGMA_A) and data_is(untyped, [], UNTYPED_SIGMA_A)

    labeled = MultiGroupXS()
    labeled.LoadFromCEPXS(CEPXS_FILE, material_id=0, csda_format=False,
                          particle_order=["electron", "photon", "positron"])
    unknown = MultiGroupXS()
    unknown.LoadFromCEPXS(CEPXS_FILE, material_id=0, csda_format=False)
    out["CEPXS"] = (
        labeled.particle_types == ["electron"] * 50 + ["photon"] * 30 + ["positron"] * 50
        and unknown.particle_types == ["unknown"] * 130)

    out["OPENMC"] = (data_is(openmc(particle_types=NP), NP, TYPED_SIGMA_A)
                     and data_is(openmc(), [], UNTYPED_SIGMA_A))
    out["OPENMC_REFUSED"] = all([
        refused(ValueError, ["particle_types has 1 entries", "has 2 groups"],
                lambda: openmc(particle_types=["neutron"])),
        refused(ValueError, ['Unknown particle type "Photon"'],
                lambda: openmc(particle_types=["neutron", "Photon"]))])

    out["COMBINE"] = MultiGroupXS.Combine([(typed, 0.5), (same, 0.5)]).particle_types == NP
    out["COMBINE_REFUSED"] = refused(
        RuntimeError, ["Cross section 1 of the combination has no particle types", "label it"],
        lambda: MultiGroupXS.Combine([(typed, 0.5), (untyped, 0.5)]))

    problem = make_problem(typed, same)
    crossing = ["Material on block 1 has no particle types", "from group 0 to group 1", "label it"]
    photon_neutron = native(["photon", "neutron"])
    photon_fission = native([], SAME, fission=[0.125, 0.0625])
    # Every action is called, whatever the others gave: these are collective.
    out["PROBLEM_REFUSED"] = all([
        refused(ValueError, crossing, lambda: make_problem(typed, untyped)),
        refused(ValueError, crossing,
                lambda: problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": typed},
                                                 {"block_ids": [1], "xs": untyped}])),
        refused(ValueError, ["conflicting particle species to group 0", "neutron on block 0",
                             "photon on block 1"],
                lambda: make_problem(typed, photon_neutron)),
        refused(ValueError, ["Material on block 1 has no particle types",
                             "sigma_f is nonzero in group 1, a photon group"],
                lambda: make_problem(typed, photon_fission))])
    electron = native(["neutron", "electron"])
    out["CSDA_REFUSED"] = refused(ValueError, ["topping power"],
                                  lambda: make_problem(electron, electron, csda=True))

    for key, value in out.items():
        good = comm.allreduce(bool(value), op=MPI.LAND)
        if rank == 0:
            print(f"PTYPES_SP_{key}={int(good)}")
