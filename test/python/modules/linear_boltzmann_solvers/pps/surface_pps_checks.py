#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SurfacePostprocessor checks on a 2-group unit square with two groupsets (2 and 4 ranks).

xmin has an isotropic incident flux, xmax is reflecting, ymin and ymax are vacuum. The source is
in group 0 only, and group 1 is fed by downscatter.

- Incoming current on xmin equals the prescribed inflow, -s_g * L * sum over w * |Omega . n| for
  the directions entering the domain, evaluated from the quadrature. The isotropic boundary
  sets psi = s_g at every face node, so the two agree to round-off.
- Net current on the reflecting xmax is zero to the iteration tolerance.
- Net current over all boundaries equals production minus absorption from the balance table,
  which integrates over the volume.
- Net current on each boundary equals ComputeLeakage.
- group=1 and groupset=1 reproduce column 1 of the unrestricted result, where group 1 is the
  only group of the second groupset.
- Four logical volumes that tile xmin give four rows for integral, max, and min. The integral rows
  sum to the whole-edge value, and the extrema over the rows equal the whole-edge extrema.
- Invalid input is rejected on every rank.
- The net current on ymax is a baseline that the 2-rank and 4-rank runs must both reproduce.
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank
global_sum = MPI.COMM_WORLD.allreduce

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature2DXY
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.post import SurfacePostprocessor
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
    from pyopensn.source import VolumetricSource
    from pyopensn.xs import MultiGroupXS


def surface_value(problem, value_type, current_type, boundaries, **kwargs):
    """Construct, execute, and return the result of a surface postprocessor."""
    pps = SurfacePostprocessor(
        problem=problem,
        value_type=value_type,
        current_type=current_type,
        boundaries=boundaries,
        **kwargs,
    )
    pps.Execute()
    return [[float(v) for v in row] for row in pps.GetValue()]


def rejected(problem, **kwargs):
    """Return 1 and the error if constructing the postprocessor raises, else 0 and None."""
    try:
        SurfacePostprocessor(problem=problem, **kwargs)
    except Exception as error:  # The type and message are reported, not assumed.
        return 1, f"{type(error).__name__}: {error}"
    return 0, None


if __name__ == "__main__":
    length = 1.0
    nodes = [length * i / 16 for i in range(17)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    # Downscatter only (0 -> 1), no self-scatter, and absorption equal to sigma_t minus scattering,
    # so the balance table closes.
    xs.LoadFromOpenSn("../../../../assets/xs/simple_2g_downscatter_td.cxs")

    quadrature = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8, scattering_order=0)
    inflow_strength = [0.5, 0.25]
    groupset_options = {
        "angular_quadrature": quadrature,
        "inner_linear_method": "petsc_gmres",
        "l_abs_tol": 1.0e-12,
        "l_max_its": 200,
    }
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {"groups_from_to": (0, 0), **groupset_options},
            {"groups_from_to": (1, 1), **groupset_options},
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 0.0])],
        boundary_conditions=[
            {"name": "xmin", "type": "isotropic", "group_strength": inflow_strength},
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "vacuum"},
            {"name": "ymax", "type": "vacuum"},
        ],
        options={"max_ags_iterations": 50, "ags_tolerance": 1.0e-12},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    boundary_names = ["xmin", "xmax", "ymin", "ymax"]

    # Isotropic inflow against the quadrature value. The outward normal of xmin is -x, so the
    # directions entering the domain have omega.x > 0 and |Omega . n| = omega.x.
    half_range_current = sum(
        w * omega.x for omega, w in zip(quadrature.omegas, quadrature.weights) if omega.x > 0.0
    )
    inflow_reference = [-s * length * half_range_current for s in inflow_strength]
    xmin_incoming = surface_value(problem, "integral", "incoming", ["xmin"])[0]
    inflow_error = max(
        abs(xmin_incoming[g] - ref) / abs(ref) for g, ref in enumerate(inflow_reference)
    )

    # Reflecting boundary: the incoming partial current mirrors the outgoing one.
    xmax_net = surface_value(problem, "integral", "net", ["xmax"])[0]
    xmax_out = surface_value(problem, "integral", "outgoing", ["xmax"])[0]
    reflecting_net = max(abs(n) / o for n, o in zip(xmax_net, xmax_out))

    # Conservation: net outward current over every boundary is production minus absorption.
    balance = solver.ComputeBalanceTable()
    all_net = surface_value(problem, "integral", "net", boundary_names)[0]
    conservation_error = abs(
        sum(all_net) - (balance["production_rate"] - balance["absorption_rate"])
    ) / balance["production_rate"]

    # Net current on each boundary against ComputeLeakage, relative to the outgoing current on
    # that boundary because the net current on the reflecting boundary is zero.
    leakage = problem.ComputeLeakage(boundary_names)
    leakage_error = 0.0
    for name in boundary_names:
        net = surface_value(problem, "integral", "net", [name])[0]
        out = surface_value(problem, "integral", "outgoing", [name])[0]
        for g in range(2):
            leakage_error = max(leakage_error, abs(net[g] - float(leakage[name][g])) / out[g])

    # Energy restriction across groupsets. Group 1 is the only group of groupset 1, so its
    # incident psi is read with the groupset-local index 0.
    group_only = surface_value(problem, "integral", "incoming", ["xmin"], group=1)[0]
    groupset_only = surface_value(problem, "integral", "incoming", ["xmin"], groupset=1)[0]
    restriction_error = max(
        abs(group_only[0] - xmin_incoming[1]), abs(groupset_only[0] - xmin_incoming[1])
    ) / abs(inflow_reference[1])
    restriction_columns = int(len(group_only) == 1 and len(groupset_only) == 1)

    # Four logical volumes tiling xmin. The cuts at y = 0.25, 0.5, and 0.75 lie on mesh nodes, so
    # every face centroid is strictly inside one volume.
    cuts = [0.0, 0.25, 0.5, 0.75, 1.0]
    volumes = [
        RPPLogicalVolume(infx=True, infz=True, ymin=lo, ymax=hi)
        for lo, hi in zip(cuts[:-1], cuts[1:])
    ]
    rows = {}
    for value_type in ("integral", "max", "min"):
        rows[value_type] = surface_value(
            problem, value_type, "outgoing", ["xmin"], logical_volumes=volumes
        )
    num_rows = min(len(r) for r in rows.values())
    num_rows_all_equal = int(all(len(r) == len(volumes) for r in rows.values()))
    whole = {
        value_type: surface_value(problem, value_type, "outgoing", ["xmin"])[0]
        for value_type in ("integral", "max", "min")
    }
    tiling_error = max(
        abs(sum(row[g] for row in rows["integral"]) - whole["integral"][g])
        / abs(whole["integral"][g])
        for g in range(2)
    )
    extrema_error = max(
        max(
            abs(max(row[g] for row in rows["max"]) - whole["max"][g]),
            abs(min(row[g] for row in rows["min"]) - whole["min"][g]),
        )
        for g in range(2)
    )

    # Invalid input must be rejected on every rank.
    base = {"value_type": "integral", "current_type": "net"}
    cases = {
        "group and groupset": {**base, "boundaries": ["xmin"], "group": 0, "groupset": 0},
        "unknown boundary": {**base, "boundaries": ["no_such_boundary"]},
        "empty boundaries": {**base, "boundaries": []},
        "group out of range": {**base, "boundaries": ["xmin"], "group": 2},
        "groupset out of range": {**base, "boundaries": ["xmin"], "groupset": 2},
        "logical volume selecting no faces": {
            **base,
            "boundaries": ["xmin"],
            "logical_volumes": [RPPLogicalVolume(infx=True, infz=True, ymin=2.0, ymax=3.0)],
        },
    }
    num_rejected = 0
    messages = {}
    for label, kwargs in cases.items():
        flag, message = rejected(problem, **kwargs)
        num_rejected += flag
        messages[label] = message
    rejected_everywhere = int(global_sum(num_rejected) == len(cases) * size)

    # Baseline reproduced on every rank count.
    ymax_net = surface_value(problem, "integral", "net", ["ymax"])[0]

    if rank == 0:
        for label, message in messages.items():
            print(f"Rejected {label}: {message}")
        print(f"SPP_ISOTROPIC_INFLOW_REL_ERR={inflow_error:.6e}")
        print(f"SPP_REFLECTING_NET_REL={reflecting_net:.6e}")
        print(f"SPP_CONSERVATION_REL_ERR={conservation_error:.6e}")
        print(f"SPP_LEAKAGE_AGREEMENT_REL_ERR={leakage_error:.6e}")
        print(f"SPP_GROUP_RESTRICTION_REL_ERR={restriction_error:.6e}")
        print(f"SPP_RESTRICTED_SINGLE_COLUMN={restriction_columns}")
        print(f"SPP_LOGVOL_NUM_ROWS={num_rows}")
        print(f"SPP_LOGVOL_ROWS_PER_TYPE_OK={num_rows_all_equal}")
        print(f"SPP_LOGVOL_TILING_REL_ERR={tiling_error:.6e}")
        print(f"SPP_LOGVOL_EXTREMA_ERR={extrema_error:.6e}")
        print(f"SPP_REJECTIONS_ON_ALL_RANKS={rejected_everywhere}")
        print(f"SPP_YMAX_NET_G0={ymax_net[0]:.10e}")
        print(f"SPP_YMAX_NET_G1={ymax_net[1]:.10e}")
