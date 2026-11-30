#!/usr/bin/env python3
"""Check the CMFD input contract and that skipped CMFD corrections reproduce unaccelerated PI."""

import os
import sys

if "opensn_console" not in globals():
    from mpi4py import MPI
    size = MPI.COMM_WORLD.size
    rank = MPI.COMM_WORLD.rank
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
    from pyopensn.solver import CMFDAcceleration


if __name__ == "__main__":
    # Load cross-section data for a 1-group fissile material
    num_groups = 1
    xs_simple_fissile = MultiGroupXS()
    xs_simple_fissile.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")

    # Angle information
    n_angles = 32
    scat_order = 0

    def make_problem(wgs_max_its=50, wgs_abs_tol=1.0e-10):
        L = 100.0
        n_cells = 50
        dx = L / n_cells
        nodes = [i * dx for i in range(n_cells + 1)]
        meshgen = OrthogonalMeshGenerator(node_sets=[nodes])
        grid = meshgen.Execute()
        grid.SetUniformBlockID(0)

        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=num_groups,
            groupsets=[
                {
                    "groups_from_to": (0, num_groups - 1),
                    "angular_quadrature": GLProductQuadrature1DSlab(
                        n_polar=n_angles,
                        scattering_order=scat_order
                    ),
                    "inner_linear_method": "petsc_richardson",
                    "l_max_its": wgs_max_its,
                    "l_abs_tol": wgs_abs_tol,
                }
            ],
            xs_map=[
                {
                    "block_ids": [0],
                    "xs": xs_simple_fissile,
                }
            ],
            options={
                "use_precursors": False,
                "verbose_inner_iterations": False,
                "verbose_outer_iterations": False,
            },
            sweep_type="AAH",
        )

    def execute(phys, acceleration=None, iterations=1):
        kwargs = dict(problem=phys, max_iters=iterations, k_tol=1.0e-10)
        if acceleration is not None:
            kwargs["acceleration"] = acceleration
        solver = PowerIterationKEigenSolver(**kwargs)
        solver.Initialize()
        before = solver.GetNumSweeps()
        solver.Execute()
        return solver.GetEigenvalue(), solver.GetNumSweeps() - before

    def assert_same(actual, expected):
        assert abs(actual[0] - expected[0]) < 1.0e-12, (actual, expected)
        assert actual[1] == expected[1], (actual, expected)

    def assert_rejected(description, construct):
        try:
            construct()
        except (ValueError, RuntimeError, TypeError) as error:
            return str(error)
        raise AssertionError(f"CMFD accepted {description}")

    # Values that contradict the fixed method, and malformed coarse-mesh and coarse-group input,
    # are rejected when the accelerator is constructed.
    phys = make_problem()
    for description, options in (
        ("the net closure", dict(current_closure="net")),
        ("a relaxation other than 1", dict(relaxation=0.5)),
        ("inactive iterations", dict(inactive_iterations=1)),
        ("aggregates kept within one material",
         dict(allow_mixed_material_aggregation=False)),
        ("an unknown coarse-mesh type", dict(coarse_mesh="octree")),
        ("an unknown coarse-mesh key",
         dict(coarse_mesh={"type": "local_aggregation", "pitch": [1.0, 1.0]})),
        ("a lattice without its geometry", dict(coarse_mesh="reactor_lattice")),
        ("an aggregation size given twice",
         dict(coarse_mesh={"type": "local_aggregation", "size": 4}, aggregation_size=4)),
        ("zero coarse groups", dict(coarse_groups=0)),
        ("a coarse-group string other than auto", dict(coarse_groups="all")),
        ("both coarse_groups and group_aggregation_size",
         dict(coarse_groups=1, group_aggregation_size=1)),
    ):
        assert_rejected(description, lambda: CMFDAcceleration(problem=phys, **options))

    # The solver rejects sweeps_per_update without CMFD.
    for description, options in (
        ("sweeps_per_update without CMFD", dict(sweeps_per_update=2)),
    ):
        def construct_and_initialize():
            solver = PowerIterationKEigenSolver(problem=phys, **options)
            solver.Initialize()
        assert_rejected(description, construct_and_initialize)

    # Each deprecated name maps to its replacement: the same coarse mesh, coarse groups and
    # transport sweeps give the same iterates.
    def cmfd_result(cmfd_options, solver_options=None):
        phys = make_problem()
        cmfd = CMFDAcceleration(problem=phys, **cmfd_options)
        solver = PowerIterationKEigenSolver(problem=phys, acceleration=cmfd, max_iters=6,
                                            k_tol=1.0e-10, **(solver_options or {}))
        solver.Initialize()
        solver.Execute()
        return solver.GetEigenvalue(), solver.GetNumSweeps(), cmfd.GetNumCoarseCells()

    for deprecated, replacement, solver_options in (
        (dict(aggregation_size=5), dict(coarse_mesh={"type": "local_aggregation", "size": 5}),
         None),
        (dict(group_aggregation_size=1), dict(coarse_groups=1), None),
        (dict(update_wgs_max_its=2), dict(), dict(sweeps_per_update=2)),
        (dict(allow_mixed_material_aggregation=True), dict(), None),
    ):
        old = cmfd_result(deprecated)
        new = cmfd_result(replacement, solver_options)
        assert abs(old[0] - new[0]) < 1.0e-12 and old[1:] == new[1:], (deprecated, old, new)

    # Python stores the 0 and 100 of a mixed list as integers. The edges are read as numbers.
    mixed = cmfd_result(dict(coarse_mesh={"type": "cartesian", "z_edges": [0, 50.0, 100]}))
    assert mixed[2] == 2, mixed

    # A lattice may have empty cells, even more of them than the 50 transport cells: the slab's
    # cells all lie in the first of 64 lattice cells along x, which gives one coarse column. A
    # shape that would need an excessive edge array is rejected when the solver checks its
    # requirements.
    def lattice(shape):
        return dict(coarse_mesh={"type": "reactor_lattice", "origin": [-1.0, -1.0],
                                 "pitch": [2.0, 2.0], "shape": shape})

    sparse = cmfd_result(lattice([64, 1]))
    assert sparse[2] == 1, sparse

    def initialize_huge_lattice():
        phys = make_problem()
        cmfd = CMFDAcceleration(problem=phys, **lattice([2**24 + 1, 1]))
        PowerIterationKEigenSolver(problem=phys, acceleration=cmfd).Initialize()

    message = assert_rejected("a lattice shape above the edge-array bound", initialize_huge_lattice)
    assert "must not exceed" in message, message

    # A shape value beyond the int range is rejected, not wrapped to 1.
    assert_rejected("a lattice shape beyond the int range",
                    lambda: CMFDAcceleration(problem=make_problem(), **lattice([2**32 + 1, 1])))

    # The equivalence above would also hold if both sweep options were ignored. By default every
    # one of the six power iterations makes exactly one sweep. Two within-group iterations of
    # this PETSc Richardson solver cost more sweeps than one, because PETSc also sweeps for the
    # right-hand side and the residuals, so the count must grow.
    default_sweeps = cmfd_result(dict())[1]
    two_sweeps = cmfd_result(dict(), dict(sweeps_per_update=2))[1]
    assert default_sweeps == 6, default_sweeps
    assert two_sweeps > default_sweeps, (two_sweeps, default_sweeps)

    # A correction whose coarse linear solve fails is skipped, so the iterates are those of the
    # unaccelerated power iteration with the same number of sweeps per update.
    reference = execute(make_problem(1, 1.0e-12), iterations=3)
    for petsc_options in (
        "-CMFDAccelerationksp_type gmres -CMFDAccelerationksp_max_it 0 "
        "-CMFDAccelerationpc_type jacobi",
        # PETSc reports this one-iteration Jacobi solve as converged because it computes no norm.
        # Its positive but inaccurate solution passes the other correction safeties, so only the
        # true-residual check rejects it. Without that check the result differs from the
        # unaccelerated reference.
        "-CMFDAccelerationksp_type richardson -CMFDAccelerationksp_max_it 1 "
        "-CMFDAccelerationksp_norm_type none -CMFDAccelerationpc_type jacobi",
    ):
        phys = make_problem()
        cmfd = CMFDAcceleration(problem=phys, petsc_options=petsc_options)
        assert_same(execute(phys, cmfd, iterations=3), reference)
        assert cmfd.GetNumSkippedCorrections() == 3, cmfd.GetNumSkippedCorrections()

    # petsc_options configure only the accelerator that was given them. An accelerator with the
    # same name created afterwards, without options, applies its corrections.
    phys = make_problem()
    cmfd = CMFDAcceleration(problem=phys)
    execute(phys, cmfd, iterations=3)
    assert cmfd.GetNumSkippedCorrections() == 0, cmfd.GetNumSkippedCorrections()

    # The true-residual acceptance uses the tolerances in effect after petsc_options. Richardson
    # iteration stops just below the relative tolerance, so with the default tolerance of 1e-10 in
    # the acceptance this solve to 1e-6 would be rejected every time.
    phys = make_problem()
    cmfd = CMFDAcceleration(problem=phys,
                            petsc_options="-CMFDAccelerationksp_type richardson "
                            "-CMFDAccelerationpc_type jacobi -CMFDAccelerationksp_rtol 1e-6 "
                            "-CMFDAccelerationksp_max_it 10000")
    execute(phys, cmfd, iterations=3)
    assert cmfd.GetNumSkippedCorrections() == 0, cmfd.GetNumSkippedCorrections()

    # On one rank, PETSc's own LU factors the coarse operator, which CMFD chooses when PETSc has
    # neither SuperLU_DIST nor MUMPS. That LU takes only a sequential matrix.
    phys = make_problem()
    cmfd = CMFDAcceleration(problem=phys,
                            petsc_options="-CMFDAccelerationpc_factor_mat_solver_type petsc")
    execute(phys, cmfd, iterations=3)
    assert cmfd.GetNumSkippedCorrections() == 0, cmfd.GetNumSkippedCorrections()

    if rank == 0:
        print("CMFD transport state checks passed")
