# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check exact constant and affine flux, angular flux, and particle balance.

The affine source is Q = (total - scatter) phi. With direction cosine mu along x,
psi = phi - mu d(phi)/dx / total. The affine BiCGStab case uses the same reference
on the two-rank cycle. The flux and balance tolerance is 5e-9 for a solve
with an absolute residual tolerance of 1e-12.
"""

from pathlib import Path

import numpy as np

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank


def MPIAllReduce(value, op="sum"):
    return MPI.COMM_WORLD.allreduce(value, op={"sum": MPI.SUM, "max": MPI.MAX}[op])


from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
from pyopensn.math import AngularFluxFunction, Vector3, VectorSpatialFunction
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def point_value(field, xyz):
    point = FieldFunctionInterpolationPoint()
    point.SetPointOfInterest(Vector3(*xyz))
    point.AddFieldFunction(field)
    point.Execute()
    return point.GetPointValue()


def grid_inputs(assets, here):
    if size == 4:
        return (assets / "mesh" / "square2x2_partition_cyclic3.obj", 1.6, 4,
                KBAGraphPartitioner(nx=4, ny=1, xcuts=[-.67, -.6242, .6266]),
                (-1.0, 1.0), ((-.91, -.87, .19), (-.13, .83, 1.37), (.87, .91, .19)))
    if size in (1, 2):
        kwargs = {} if size == 1 else dict(ny=2, ycuts=[.6])
        return (here / "cbc_distributed_cycle.obj", .25, 1, KBAGraphPartitioner(**kwargs),
                (.5, .75), ((.625, .53, .1), (.625, .7, .1)))
    raise ValueError("Use one, two or four MPI ranks.")


def solve(linear, xs_path, grid, ends, points, multi, near_zero, bicgstab, use_gpus):
    intercept, slope = ((2., 3.), (.1, .2)) if linear else ((1., 2.), (0., 0.))
    total = np.asarray([1., 1.5])
    scatter = np.asarray([[.2, .1], [.2, .3]])
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(str(xs_path))
    quad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8, scattering_order=0)
    omegas = np.asarray([(v.x, v.y, v.z) for v in quad.omegas])
    weights = np.asarray(quad.weights)
    if near_zero:
        # Both candidates for a cut meet at the notch at x = 0.625.
        # The direction with the largest x cosine has a cell cycle.
        intercept = (slope[0] * (omegas[:, 0].max() / total[0] - 0.625) + 1e-14, 0.1)
    if abs(weights.sum() - 1.0) > 2e-14 or np.max(np.abs(weights @ omegas)) > 2e-14:
        raise RuntimeError("The reference requires unit isotropic angular moments.")

    boundaries = []
    for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"):
        if not linear:
            boundaries.append(dict(name=name, type="isotropic", group_strength=list(intercept)))
        elif name[0] != "x":
            boundaries.append(dict(name=name, type="reflecting"))
        else:
            x = ends[name == "xmax"]

            def incoming(g, angle, position=x):
                return intercept[g] + slope[g] * (position - omegas[angle, 0] / total[g])

            boundaries.append(
                dict(name=name, type="arbitrary", function=AngularFluxFunction(incoming))
            )

    def source(position, components):
        phi = np.asarray(intercept) + np.asarray(slope) * position.x
        return list(total * phi - scatter @ phi)

    ranges = [(0, 0), (1, 1)] if multi else [(0, 1)]
    inner_method = "classic_richardson" if multi or near_zero else "petsc_gmres"
    if bicgstab:
        inner_method = "petsc_bicgstab"
    sets = [dict(groups_from_to=span, angular_quadrature=quad, angle_aggregation_type="single",
                 allow_cycles=True, inner_linear_method=inner_method,
                 apply_wgdsa=multi, l_abs_tol=1e-12, l_max_its=500, gmres_restart_interval=100)
            for span in ranges]
    xs_map = [dict(block_ids=[0], xs=xs)]
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2, sweep_type="CBC", use_gpus=use_gpus, groupsets=sets,
        xs_map=xs_map,
        volumetric_sources=[VolumetricSource(block_ids=[0], func=VectorSpatialFunction(source))],
        boundary_conditions=boundaries,
        options=dict(save_angular_flux=True, max_mpi_message_size=1024, max_ags_iterations=200,
                     max_mpi_outstanding_sends=0 if use_gpus else 1, ags_tolerance=1e-12))
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    if multi:
        # Check the first solve also, because the second solve replaces its status.
        if not solver.IsConverged():
            raise RuntimeError("CBC exact solve did not converge before SetXSMap.")
        problem.SetXSMap(xs_map=xs_map)
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("CBC exact solve did not converge.")

    # The affine solution lies in the PWLD space. It obeys both moment and angular equations.
    values = np.asarray(problem.GetPhiNewLocal()).reshape(-1, 2)
    if multi:
        psi = np.stack([v.reshape(-1, len(weights)) for v in problem.GetPsi()], axis=-1)
    else:
        psi = problem.GetPsi()[0].reshape(-1, len(weights), 2)
    valid = np.isfinite(values).all() and np.isfinite(psi).all()
    if values.size == 0 or psi.size == 0 or not valid:
        raise RuntimeError("The exact solve produced invalid flux values.")

    if linear:
        offset = 2 * intercept[0] - intercept[1]
        phi_error = np.max(np.abs(values[:, 1] - 2 * values[:, 0] + offset))
        omega_term = (2 * slope[0] / total[0] - slope[1] / total[1]) * omegas[:, 0]
        psi_error = np.max(np.abs(psi[:, :, 1] - 2 * psi[:, :, 0] + offset - omega_term))
        phi_fields = problem.GetScalarFluxFieldFunction()
        psi_fields = problem.GetAngularFieldFunctionList([0, 1], [0])
        for g in range(2):
            for xyz in points:
                x = xyz[0]
                # max() drops a NaN argument, so count a nonfinite point error as infinite.
                phi_point = abs(point_value(phi_fields[g], xyz) - intercept[g] - slope[g] * x)
                expected = intercept[g] + slope[g] * (x - omegas[0, 0] / total[g])
                psi_point = abs(point_value(psi_fields[g], xyz) - expected)
                phi_error = max(phi_error, phi_point if np.isfinite(phi_point) else np.inf)
                psi_error = max(psi_error, psi_point if np.isfinite(psi_point) else np.inf)
    else:
        phi_error = np.max(np.abs(values - intercept))
        psi_error = np.max(np.abs(psi - intercept))
    balance = solver.ComputeBalanceTable()
    incoming = balance["production_rate"] + balance["inflow_rate"]
    outgoing = balance["absorption_rate"] + balance["outflow_rate"]
    balance_error = abs(incoming - outgoing) / incoming if incoming > 0.0 else np.inf
    if not np.isfinite(balance_error):
        balance_error = np.inf
    error = MPIAllReduce(float(max(phi_error, psi_error, balance_error)), "max")
    if rank == 0:
        print(f"CBC_EXACT_ERROR_{int(linear)} {error:.12e}", flush=True)
    if error > 5.e-9:
        raise RuntimeError("The CBC solution differs from the exact PWLD reference.")


if __name__ == "__main__":
    # The test runner links the input directory files into the working directory.
    here = Path(".")
    assets = Path("../../../../assets")
    filename, height, layers, partitioner, ends, points = grid_inputs(assets, here)
    grid = ExtruderMeshGenerator(
        inputs=[FromFileMeshGenerator(filename=str(filename))],
        layers=[dict(z=height, n=layers)],
        partitioner=partitioner,
    ).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    multi = globals().get("multi", False)
    near_zero = globals().get("near_zero", False)
    bicgstab = globals().get("bicgstab", False)
    use_gpus = globals().get("use_gpus", False)
    affine_only = near_zero or bicgstab or (multi and not use_gpus)
    for linear in ((True,) if affine_only else (False, True)):
        if rank == 0:
            print(f"CBC_EXACT_CASE {int(linear)}", flush=True)
        solve(linear, assets / "xs" / "cbc_cycles_2g.xs", grid, ends, points,
              multi, near_zero, bicgstab, use_gpus)
