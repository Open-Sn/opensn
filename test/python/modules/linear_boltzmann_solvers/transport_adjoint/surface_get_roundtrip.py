#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
GetSurfaceAngularFluxes returns, without writing a file, the surface angular fluxes that
WriteSurfaceAngularFluxes writes and ReadSurfaceAngularFluxes reads back for this rank.

Checks:
- Round trip: after a forward and an adjoint solve, Get and Read of this rank's written file agree
  exactly in every field except 'file_set_id', for boundary (vacuum and reflecting), interior, and
  logical-volume surface tags of two groupsets.
- Leakage: the net current through a boundary, integrated from the Get data,
      L_g = sum_f sum_i (int_f b_i dA) sum_d w_d (Omega_d . n_f) psi_upwind(i, d, g),
  equals the leakage that ComputeLeakage tallies during the sweep: the outflow of the vacuum
  boundary xmax, and the near-zero net current of the reflecting boundary ymin, whose upwind
  values hold the reflected angular flux.
- Freshness: the selection is cached between calls, so after the source is doubled and the problem
  solved again, a second Get must return twice the angular flux (linearity of the transport
  equation), to the solver tolerance.
- Invalid requests raise on every rank.
- Mixed time levels: a Crank-Nicolson step whose boundary function raises when the problem moves
  the boundaries to the end of the step fails after its sweeps began to overwrite the angular flux,
  which then mixes two time levels. An earlier step left a boundary record, so only the mixed state
  rejects the export: Get and Write must raise ValueError on every rank and write no file.
- NumPy output (as_numpy=True) of Get and Read holds the same values as the lists, as 1-D float64
  or uint64 arrays, with read-only mapping arrays. The leakage integrated with vectorized NumPy
  operations equals ComputeLeakage, and mapping arrays stay valid after the problem discards the
  cached selection that they view.

The 3-group cross sections have upscatter, so both groupsets carry flux.
"""

import gc
import os
import sys

import numpy as np

from mpi4py import MPI

size = MPI.COMM_WORLD.Get_size()
rank = MPI.COMM_WORLD.Get_rank()
barrier = MPI.COMM_WORLD.Barrier


def global_sum(value):
    return MPI.COMM_WORLD.allreduce(value, op=MPI.SUM)


def global_max(value):
    return MPI.COMM_WORLD.allreduce(value, op=MPI.MAX)


sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.math import AngularFluxTimeFunction
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def count_mismatches(got, read):
    """Number of entries or fields that differ, ignoring 'file_set_id'."""
    if len(got) != len(read):
        return 1 + abs(len(got) - len(read))
    mismatches = 0
    for entry, read_entry in zip(got, read):
        if set(entry) != set(read_entry):
            mismatches += 1
            continue
        for key in entry:
            if key != "file_set_id" and entry[key] != read_entry[key]:
                mismatches += 1
    return mismatches


uint64_keys = ("cell_ids", "num_face_nodes")


def count_numpy_mismatches(listed, arrays):
    """Number of fields of the NumPy output `arrays` that differ from the list output `listed`."""
    if len(listed) != len(arrays):
        return 1 + abs(len(listed) - len(arrays))
    mismatches = 0
    for entry, array_entry in zip(listed, arrays):
        for key in entry:
            if key not in ("mapping", "data") and entry[key] != array_entry[key]:
                mismatches += 1
        for section in ("mapping", "data"):
            for key, value in entry[section].items():
                array = array_entry[section][key]
                if key in ("cell_map", "centroid_spacing"):
                    mismatches += int(value != array)
                    continue
                dtype = np.uint64 if key in uint64_keys else np.float64
                if (
                    not isinstance(array, np.ndarray)
                    or array.dtype != dtype
                    or array.ndim != 1
                    or not np.array_equal(array, np.asarray(value, dtype=dtype))
                    or array.flags.writeable != (section == "data")
                ):
                    mismatches += 1
    return mismatches


def boundary_leakage_numpy(entries, tag, num_groups):
    """boundary_leakage, vectorized over the NumPy output."""
    leakage = np.zeros(num_groups)
    for entry in entries:
        if entry["surface_name"] != tag:
            continue
        mapping, data = entry["mapping"], entry["data"]
        num_dirs, num_gs_groups = entry["num_directions"], entry["num_groups"]
        num_faces = len(mapping["num_face_nodes"])
        face_of_node = np.repeat(np.arange(num_faces), mapping["num_face_nodes"].astype(np.int64))
        mu = mapping["normals"].reshape(-1, 3)[face_of_node] @ data["omega"].reshape(-1, 3).T
        upwind = data["upwind_psi"].reshape(-1, num_dirs, num_gs_groups)
        first = entry["first_group"]
        leakage[first : first + num_gs_groups] += np.einsum(
            "k,d,kd,kdg->g", mapping["fe_shape"], data["weights"], mu, upwind
        )
    return [global_sum(float(value)) for value in leakage]


def boundary_leakage(entries, tag, num_groups):
    """Global net current per group through boundary `tag`, integrated from surface data."""
    leakage = [0.0] * num_groups
    for entry in entries:
        if entry["surface_name"] != tag:
            continue
        mapping, data = entry["mapping"], entry["data"]
        num_dirs, num_gs_groups = entry["num_directions"], entry["num_groups"]
        omega, weights, upwind = data["omega"], data["weights"], data["upwind_psi"]
        node = 0
        for face, num_nodes in enumerate(mapping["num_face_nodes"]):
            normal = mapping["normals"][3 * face : 3 * face + 3]
            mu = [sum(omega[3 * d + c] * normal[c] for c in range(3)) for d in range(num_dirs)]
            for _ in range(num_nodes):
                area = mapping["fe_shape"][node]
                for d in range(num_dirs):
                    for g in range(num_gs_groups):
                        value = upwind[(node * num_dirs + d) * num_gs_groups + g]
                        leakage[entry["first_group"] + g] += area * weights[d] * mu[d] * value
                node += 1
    return [global_sum(value) for value in leakage]


def raises_on_all_ranks(action, error_type):
    try:
        action()
        raised = 0
    except error_type:
        raised = 1
    return int(global_sum(raised) == size)


def mixed_time_level_rejections():
    """
    Number of surface exports, of Get and Write, that raise ValueError on every rank after a time
    step fails with the angular flux half overwritten, or -1 if the step did not fail on every rank.
    """
    nodes = [i / 8 for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.5, velocity=1.0)

    def boundary_function(group, direction, time):
        # Defined up to t = 0.75, which the sweeps of both steps reach, but not t = 1.25, where
        # the second step moves the boundaries after its sweeps.
        if time > 0.75:
            raise RuntimeError("the boundary source is undefined after t = 0.75")
        return 1.0

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        time_dependent=True,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DXY(
                    n_polar=2, n_azimuthal=8, scattering_order=0
                ),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {
                "name": "xmin",
                "type": "arbitrary",
                "time_function": AngularFluxTimeFunction(boundary_function),
            }
        ],
        options={"save_angular_flux": True},
    )
    solver = TransientSolver(
        problem=problem, dt=0.25, theta=0.5, initial_state="zero", verbose=False
    )
    solver.Initialize()
    # Sweeps at t = 0.125, boundaries moved to t = 0.25: the step completes and records the
    # boundary values.
    solver.Advance()
    # Sweeps at t = 0.75, then the boundaries fail at t = 1.25.
    solver.SetTimeStep(1.0)
    try:
        solver.Advance()
        step_failed = 0
    except Exception:
        step_failed = 1
    if global_sum(step_failed) != size:
        return -1

    surface = {"planar_surfaces": {"mid": ("x", 0.5)}}
    prefix = "SurfGet_Mixed_p"
    rejections = raises_on_all_ranks(
        lambda: problem.GetSurfaceAngularFluxes(**surface), ValueError
    ) + raises_on_all_ranks(
        lambda: problem.WriteSurfaceAngularFluxes(prefix, **surface), ValueError
    )
    if global_sum(int(os.path.exists(f"{prefix}{rank}.h5"))) != 0:
        return -1
    return rejections


if __name__ == "__main__":
    # Mesh of unit cells on [0, 10]^2.
    nodes = [float(i) for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)

    num_groups = 3
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/simple_upscatter.xs")

    def groupset(first, last):
        return {
            "groups_from_to": (first, last),
            "angular_quadrature": GLCProductQuadrature2DXY(
                n_polar=2, n_azimuthal=8, scattering_order=0
            ),
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.0e-12,
            "l_max_its": 300,
        }

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[groupset(0, 0), groupset(1, 2)],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "xmin", "type": "vacuum"},
            {"name": "xmax", "type": "vacuum"},
            {"name": "ymin", "type": "reflecting"},
            {"name": "ymax", "type": "vacuum"},
        ],
        options={"save_angular_flux": True},
    )

    source_volume = RPPLogicalVolume(xmin=0.0, xmax=2.0, ymin=0.0, ymax=2.0, infz=True)

    def set_source(strength):
        problem.SetVolumetricSources(
            clear_volumetric_sources=True,
            volumetric_sources=[
                VolumetricSource(logical_volume=source_volume, group_strength=[strength, 0.0, 0.0])
            ],
        )

    set_source(1.0)
    # The linearity check below accepts 1e-7, so the across-groupset iteration, which the two
    # groupsets with upscatter need, converges well below it.
    solver = SteadyStateSourceSolver(problem=problem, max_ags_iterations=200, ags_tolerance=1.0e-10)
    solver.Initialize()
    solver.Execute()

    box = RPPLogicalVolume(xmin=6.0, xmax=9.0, ymin=6.0, ymax=9.0, infz=True)
    surfaces = {
        "boundary_surfaces": ["xmax", "ymin"],
        "planar_surfaces": {"mid": ("x", 5.0)},
        "logvol_surfaces": {"box": box},
    }

    def roundtrip_mismatches(prefix):
        """
        Get, then Write and Read this rank's file. Return the global mismatch counts of the lists
        and of the NumPy output against the lists, the Get lists, and the tags.
        """
        got = problem.GetSurfaceAngularFluxes(**surfaces)
        problem.WriteSurfaceAngularFluxes(prefix, **surfaces)
        tags = [entry["surface_name"] for entry in got if entry["groupset_id"] == 0]
        read = problem.ReadSurfaceAngularFluxes(prefix, tags, partition=rank)
        mismatches = count_mismatches(got, read)
        for entry in got:
            if entry["file_set_id"] != 0 or entry["num_partitions"] != size:
                mismatches += 1
        numpy_mismatches = count_numpy_mismatches(
            got, problem.GetSurfaceAngularFluxes(**surfaces, as_numpy=True)
        ) + count_numpy_mismatches(
            read, problem.ReadSurfaceAngularFluxes(prefix, tags, partition=rank, as_numpy=True)
        )
        os.remove(f"{prefix}{rank}.h5")
        return global_sum(mismatches), global_sum(numpy_mismatches), got, tags

    forward_mismatches, forward_numpy_mismatches, forward, tags = roundtrip_mismatches(
        "SurfGet_Fwd_p"
    )
    expected_tags = ["box_d", "box_u", "mid_d", "mid_u", "xmax", "ymin"]
    if tags != expected_tags:
        raise RuntimeError(f"Unexpected tags {tags}")
    if [entry["groupset_id"] for entry in forward] != [0] * 6 + [1] * 6:
        raise RuntimeError("Entries are not ordered by groupset, then tag")

    # Leakage integrated from the Get data against the sweep tally.
    leakage = problem.ComputeLeakage(["xmax", "ymin"])
    outflow = boundary_leakage(forward, "xmax", num_groups)
    reflected = boundary_leakage(forward, "ymin", num_groups)
    vacuum_error = max(
        abs(outflow[g] - leakage["xmax"][g]) / abs(leakage["xmax"][g]) for g in range(num_groups)
    )
    reflecting_error = max(
        abs(reflected[g] - leakage["ymin"][g]) / abs(leakage["xmax"][g]) for g in range(num_groups)
    )
    forward_arrays = problem.GetSurfaceAngularFluxes(**surfaces, as_numpy=True)
    numpy_leakage_error = max(
        abs(boundary_leakage_numpy(forward_arrays, tag, num_groups)[g] - leakage[tag][g])
        / abs(leakage["xmax"][g])
        for tag in ("xmax", "ymin")
        for g in range(num_groups)
    )
    # Copies of the arrays, to check the arrays after the cached selection is discarded.
    kept = []
    for entry in forward_arrays:
        mapping = entry["mapping"]
        copies = {
            key: value.copy() for key, value in mapping.items() if isinstance(value, np.ndarray)
        }
        copies["psi"] = entry["data"]["psi"].copy()
        kept.append(copies)

    # A second Get uses the cached selection and must return the new solution.
    set_source(2.0)
    solver.Execute()
    doubled = problem.GetSurfaceAngularFluxes(**surfaces)
    # zip drops unmatched entries and max ignores a NaN, so the second result must first have the
    # same entries, with the same fields and lengths, and finite values; otherwise the error is inf.
    linearity_mismatches = abs(len(forward) - len(doubled))
    local_error, local_scale = 0.0, 0.0
    for before, after in zip(forward, doubled):
        if {key: value for key, value in before.items() if key != "data"} != {
            key: value for key, value in after.items() if key != "data"
        } or set(before["data"]) != set(after["data"]):
            linearity_mismatches += 1
            continue
        for key in ("psi", "upwind_psi"):
            if len(before["data"][key]) != len(after["data"][key]) or not all(
                np.isfinite(after["data"][key])
            ):
                linearity_mismatches += 1
                continue
            for old, new in zip(before["data"][key], after["data"][key]):
                local_error = max(local_error, abs(new - 2.0 * old))
                local_scale = max(local_scale, abs(2.0 * old))
    linearity_error = global_max(local_error) / global_max(local_scale)
    if global_sum(linearity_mismatches) > 0:
        linearity_error = float("inf")

    # A mode change rebuilds the problem and discards the cached selection.
    problem.SetAdjoint(True)
    detector = RPPLogicalVolume(xmin=7.0, xmax=8.0, ymin=7.0, ymax=8.0, infz=True)
    problem.SetVolumetricSources(
        volumetric_sources=[
            VolumetricSource(logical_volume=detector, group_strength=[0.0, 0.0, 1.0])
        ]
    )
    solver.Execute()
    adjoint_mismatches, adjoint_numpy_mismatches, adjoint, _ = roundtrip_mismatches(
        "SurfGet_Adj_p"
    )
    not_adjoint = global_sum(sum(1 for entry in adjoint if not entry["adjoint"]))

    # The rebuild discarded the selection that the forward arrays view; they keep its geometry.
    gc.collect()
    lifetime_mismatches = 0
    for entry, copies in zip(forward_arrays, kept):
        for key, copy in copies.items():
            array = entry["data"][key] if key == "psi" else entry["mapping"][key]
            lifetime_mismatches += int(not np.array_equal(array, copy))
    lifetime_mismatches = global_sum(lifetime_mismatches)

    rejections = raises_on_all_ranks(
        lambda: problem.GetSurfaceAngularFluxes(planar_surfaces={"bad": ("w", 1.0)}), ValueError
    ) + raises_on_all_ranks(lambda: problem.GetSurfaceAngularFluxes(), RuntimeError)
    mixed_rejections = mixed_time_level_rejections()

    if rank == 0:
        print(f"Tags={len(tags)}")
        print(f"Roundtrip mismatches={forward_mismatches}")
        print(f"Adjoint roundtrip mismatches={adjoint_mismatches + not_adjoint}")
        print(f"Vacuum leakage error={vacuum_error:.3e}")
        print(f"Reflecting leakage error={reflecting_error:.3e}")
        print(f"Linearity error={linearity_error:.3e}")
        print(f"Rejections={rejections}")
        print(f"Mixed time level rejections={mixed_rejections}")
        print(f"NumPy mismatches={forward_numpy_mismatches + adjoint_numpy_mismatches}")
        print(f"NumPy leakage error={numpy_leakage_error:.3e}")
        print(f"NumPy lifetime mismatches={lifetime_mismatches}")
    barrier()
