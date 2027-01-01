#!/usr/bin/env python3
"""
Verify that a problem with an uncollided flux rejects time-dependent mode, and a change of the
transport mode, both at construction and when the mode is changed afterwards, rejects replacement
cross sections (the first-collision source was computed from the original ones), rejects other
sources (the first-collision source replaces fixed sources, which would be silently ignored), both
at construction and when added afterwards, and that a rejected change leaves the problem unchanged.
Uncollided generation itself rejects a point source outside its near-source logical volume at
construction (it used to fail partway through UncollidedSolver.Execute()).

The generator (UncollidedProblem) records its transport mode in the file. A forward file is
rejected by an adjoint problem and an adjoint file by a forward problem, because the point sources
of the two modes are different physical sources. An adjoint problem accepts an adjoint file.
SetAdjoint(True) on the generator clears its point sources, as for any problem, so generation then
rejects the missing point source.

Incoming-flux boundaries are fixed sources too: with an uncollided flux the sweep does not apply
boundary sources, so an isotropic boundary would be silently ignored. It must be rejected at
construction and when set afterwards.

A rejected SetTimeDependentMode(), SetAdjoint(True), SetXSMap(), or SetVolumetricSources() must
leave the problem as it was, so a steady-state solve afterwards must reproduce the solve of an
identical fresh problem exactly.

Only the scalar flux receives the uncollided component; the stored angular flux is the collided
part. The outputs that stand for the full angular flux would silently miss the uncollided flux, so
after a solve WriteAngularFluxes, WriteSurfaceAngularFluxes, and a sigma_t sensitivity that takes
the forward angular flux from the problem must be rejected. So must a sigma_t sensitivity that takes
the adjoint angular flux from a solved adjoint problem with an adjoint file. ComputeLeakage returns
the leakage of the collided part, and the balance table reports the uncollided outflow separately:
the two must add up to the outflow rate of the balance table. The balance table of the adjoint
problem, which includes the source rate and the outflow of the adjoint file, must close.

Checks:
  UncollidedCtorTimeDependentRejected, UncollidedSetTimeDependentRejected,
  UncollidedSetAdjointRejected, UncollidedSetXSMapRejected, UncollidedCtorSourceRejected,
  UncollidedLaterSourceRejected: 1 if rejected with the uncollided-flux error.
  UncollidedCtorAdjointRejected: 1 if an adjoint problem rejects the forward file.
  UncollidedNearSourceRejected: 1 if the misplaced near-source volume is rejected.
  UncollidedRejectedStateUnchanged: 1 if the problem is still steady-state and forward.
  UncollidedRejectedMaxDiff: max |phi - phi_fresh| after the rejected changes.
  UncollidedAdjointFileForwardRejected: 1 if a forward problem rejects an adjoint file.
  UncollidedAdjointFileAdjointAccepted: 1 if an adjoint problem accepts an adjoint file.
  UncollidedGeneratorSetAdjointClearsSources: 1 if SetAdjoint(True) on the generator succeeds and
    generation then rejects the missing point source.
  UncollidedCtorBoundaryRejected, UncollidedLaterBoundaryRejected: 1 if an isotropic boundary is
    rejected with the uncollided-flux error at construction and when set afterwards.
  UncollidedAngularOutputsRejected: 1 if all four angular-flux outputs are rejected.
  UncollidedLeakageResidual: |collided leakage + uncollided outflow - outflow rate| relative to
    the outflow rate.
  UncollidedAdjointBalanceResidual: |balance| of the adjoint problem relative to its production
    rate.
"""

import importlib
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator
from pyopensn.post import CrossSectionSensitivityPostprocessor
from pyopensn.solver import (
    DiscreteOrdinatesProblem,
    SteadyStateSourceSolver,
    UncollidedProblem,
    UncollidedSolver,
)
from pyopensn.source import PointSource, VolumetricSource
from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
uncollided_utils = importlib.import_module("uncollided_unstructured_utils")
extruded_mesh = uncollided_utils.extruded_mesh
remove_file = uncollided_utils.remove_file

STEADY_ONLY = "uncollided flux is only supported for steady-state"
MODE_CHANGE = "transport mode cannot be changed after loading an uncollided flux file"
FORWARD_FILE_IN_ADJOINT = "was generated in forward mode, but the problem is in adjoint mode"
ADJOINT_FILE_IN_FORWARD = "was generated in adjoint mode, but the problem is in forward mode"


def make_generator(grid, xs, options=None):
    whole_domain = RPPLogicalVolume(xmin=-1.01, xmax=1.01, ymin=-1.01, ymax=1.01, infz=True)
    return UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        point_sources=[PointSource(location=[0.13, -0.22, 1.05], strength=[1.0])],
        method="sweep",
        ray_tracer="cell_walk",
        near_source=[whole_domain],
        scattering_order=0,
        options=options or {},
    )


def run_generator(problem, file_name):
    solver = UncollidedSolver(problem=problem, file_name=file_name)
    solver.Initialize()
    solver.Execute()
    remove_file(file_name)


def accepted(action):
    try:
        action()
    except ValueError:
        return False
    return True


def make_uncollided_file(grid, xs, file_name):
    problem = make_generator(grid, xs)
    solver = UncollidedSolver(problem=problem, file_name=file_name)
    solver.Initialize()
    solver.Execute()


def near_source_outside_rejected(grid, xs):
    # The near-source volume does not contain the point source at (0.13, -0.22).
    away = RPPLogicalVolume(xmin=0.5, xmax=1.01, ymin=0.5, ymax=1.01, infz=True)
    return rejected(
        lambda: UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=[{"block_ids": [0], "xs": xs}],
            point_sources=[PointSource(location=[0.13, -0.22, 1.05], strength=[1.0])],
            method="sweep",
            ray_tracer="cell_walk",
            near_source=[away],
            scattering_order=0,
        ),
        "lies outside its near-source logical volume",
    )


def make_problem(grid, xs, file_name, **kwargs):
    options = {"save_angular_flux": True, "verbose_inner_iterations": False}
    options.update(kwargs.pop("options", {}))
    kwargs["uncollided_flux"] = file_name
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": [0, 0],
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=4, n_azimuthal=12, scattering_order=0
                ),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 200,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        options=options,
        **kwargs,
    )


def rejected(action, expected):
    try:
        action()
    except ValueError as error:
        return expected in str(error)
    return False


def solve(problem):
    """Solves the problem and returns its scalar flux with the solver, for the balance table."""
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return list(problem.GetPhiNewLocal()), solver


if __name__ == "__main__":
    if size != 1:
        sys.exit(f"Expected one process, got {size}.")

    grid = extruded_mesh(
        ExtruderMeshGenerator, FromFileMeshGenerator, "triangle_mesh2x2.obj", num_layers=4
    )
    grid.SetUniformBlockID(0)
    grid.SetOrthogonalBoundaries()

    # The velocity makes the cross sections valid for time-dependent mode, so the uncollided flux
    # is the only reason for the rejection.
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=0.7, c=0.3, velocity=1.0)

    file_name = "uncollided_mode_rejections.h5"
    remove_file(file_name)
    make_uncollided_file(grid, xs, file_name)

    ctor_td = rejected(lambda: make_problem(grid, xs, file_name, time_dependent=True), STEADY_ONLY)
    ctor_adj = rejected(
        lambda: make_problem(grid, xs, file_name, options={"adjoint": True}),
        FORWARD_FILE_IN_ADJOINT,
    )

    problem = make_problem(grid, xs, file_name)
    set_td = rejected(problem.SetTimeDependentMode, STEADY_ONLY)
    set_adj = rejected(lambda: problem.SetAdjoint(True), MODE_CHANGE)
    other_xs = MultiGroupXS()
    other_xs.CreateSimpleOneGroup(sigma_t=0.7, c=0.3, velocity=1.0)
    set_xs = rejected(
        lambda: problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": other_xs}]),
        "cross sections cannot be replaced after loading an uncollided flux file",
    )
    unchanged = not problem.IsTimeDependent() and not problem.IsAdjoint()

    def volumetric_source():
        return VolumetricSource(block_ids=[0], group_strength=[10.0])

    ctor_source = rejected(
        lambda: make_problem(grid, xs, file_name, volumetric_sources=[volumetric_source()]),
        "An uncollided flux file replaces fixed sources",
    )
    later_source = rejected(
        lambda: problem.SetVolumetricSources(volumetric_sources=[volumetric_source()]),
        "An uncollided flux file replaces fixed sources",
    )

    near_source = near_source_outside_rejected(grid, xs)

    # An adjoint file holds the uncollided flux of a detector, which only an adjoint problem uses.
    adjoint_file_name = "uncollided_mode_rejections_adjoint.h5"
    remove_file(adjoint_file_name)
    adjoint_generator = make_generator(grid, xs, {"adjoint": True})
    solver_adjoint = UncollidedSolver(problem=adjoint_generator, file_name=adjoint_file_name)
    solver_adjoint.Initialize()
    solver_adjoint.Execute()
    adjoint_file_forward = rejected(
        lambda: make_problem(grid, xs, adjoint_file_name), ADJOINT_FILE_IN_FORWARD
    )
    adjoint_file_adjoint = accepted(
        lambda: make_problem(grid, xs, adjoint_file_name, options={"adjoint": True})
    )
    adjoint_problem = make_problem(grid, xs, adjoint_file_name, options={"adjoint": True})
    _, adjoint_solver = solve(adjoint_problem)
    adjoint_balance = adjoint_solver.ComputeBalanceTable()
    adjoint_balance_residual = abs(adjoint_balance["balance"]) / adjoint_balance["production_rate"]

    # SetAdjoint clears the point sources, so generation has nothing to trace.
    generator = make_generator(grid, xs)
    generator.SetAdjoint(True)
    generator_cleared = generator.IsAdjoint() and rejected(
        lambda: run_generator(generator, "uncollided_mode_rejections_generator.h5"),
        "at least one point source or volumetric source is required",
    )

    max_diff = float("inf")
    leakage_residual = float("inf")
    if unchanged:
        phi, solver = solve(problem)
        phi_fresh, _ = solve(make_problem(grid, xs, file_name))
        max_diff = max(abs(a - b) for a, b in zip(phi, phi_fresh))
        # The collided leakage and the uncollided outflow make up the outflow of the balance table.
        collided_leakage = sum(sum(values) for values in problem.ComputeLeakage([]).values())
        balance = solver.ComputeBalanceTable()
        leakage_residual = abs(
            collided_leakage + balance["uncollided_outflow_rate"] - balance["outflow_rate"]
        ) / balance["outflow_rate"]

    # The problems have been solved, so only the collided-only angular flux makes these fail. The
    # angular flux of the problem is checked before a file is opened, so any other error, such as
    # the missing forward or adjoint file, counts as not rejected.
    collided_only = "holds only the collided part"

    def angular_output_rejected(action):
        try:
            action()
        except (ValueError, RuntimeError) as error:
            return collided_only in str(error)
        return False

    angular_outputs = [
        angular_output_rejected(
            lambda: problem.WriteAngularFluxes("uncollided_mode_rejections_psi")
        ),
        angular_output_rejected(
            lambda: problem.WriteSurfaceAngularFluxes(
                "uncollided_mode_rejections_surf", boundary_surfaces=["xmin"]
            )
        ),
        angular_output_rejected(
            lambda: CrossSectionSensitivityPostprocessor(
                problem=problem,
                sensitivity_type="sigma_t",
                group=0,
                adjoint_angular_fluxes="uncollided_mode_rejections_no_adjoint",
            ).Execute()
        ),
        angular_output_rejected(
            lambda: CrossSectionSensitivityPostprocessor(
                problem=adjoint_problem,
                sensitivity_type="sigma_t",
                group=0,
                forward_angular_fluxes="uncollided_mode_rejections_no_forward",
            ).Execute()
        ),
    ]
    # Before the rejection the writers created files.
    for prefix in ("uncollided_mode_rejections_psi", "uncollided_mode_rejections_surf"):
        remove_file(f"{prefix}{rank}.h5")

    # An incoming-flux boundary would be silently ignored with an uncollided flux.
    boundary = [{"name": "xmin", "type": "isotropic", "group_strength": [1.0]}]
    ctor_boundary = rejected(
        lambda: make_problem(grid, xs, file_name, boundary_conditions=boundary),
        "incoming-flux",
    )
    later_boundary = rejected(
        lambda: problem.SetBoundaryOptions(boundary_conditions=boundary), "incoming-flux"
    )

    remove_file(file_name)
    remove_file(adjoint_file_name)

    if rank == 0:
        print(f"UncollidedCtorTimeDependentRejected={int(ctor_td)}")
        print(f"UncollidedCtorAdjointRejected={int(ctor_adj)}")
        print(f"UncollidedSetTimeDependentRejected={int(set_td)}")
        print(f"UncollidedSetAdjointRejected={int(set_adj)}")
        print(f"UncollidedSetXSMapRejected={int(set_xs)}")
        print(f"UncollidedCtorSourceRejected={int(ctor_source)}")
        print(f"UncollidedLaterSourceRejected={int(later_source)}")
        print(f"UncollidedNearSourceRejected={int(near_source)}")
        print(f"UncollidedRejectedStateUnchanged={int(unchanged)}")
        print(f"UncollidedRejectedMaxDiff={max_diff:.8e}")
        print(f"UncollidedAdjointFileForwardRejected={int(adjoint_file_forward)}")
        print(f"UncollidedAdjointFileAdjointAccepted={int(adjoint_file_adjoint)}")
        print(f"UncollidedAdjointBalanceResidual={adjoint_balance_residual:.8e}")
        print(f"UncollidedGeneratorSetAdjointClearsSources={int(generator_cleared)}")
        print(f"UncollidedCtorBoundaryRejected={int(ctor_boundary)}")
        print(f"UncollidedLaterBoundaryRejected={int(later_boundary)}")
        print(f"UncollidedAngularOutputsRejected={int(all(angular_outputs))}")
        print(f"UncollidedLeakageResidual={leakage_residual:.8e}")
        sys.stdout.flush()
