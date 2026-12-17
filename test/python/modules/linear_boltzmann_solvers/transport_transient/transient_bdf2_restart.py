#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
A BDF2 transient resumed from restart data reproduces the uninterrupted transient.

A 1D slab, reflecting on the left and vacuum on the right, of a subcritical one-group medium with
one precursor family and a source on for t in [0, 0.25]. The reference takes the steps 0.1, 0.1,
0.05, 0.1, 0.1, 0.1. The writer executes to t = 0.25 (steps 0.1, 0.1, 0.05) and writes restart
data. The reader executes from it to t = 0.55 with dt = 0.1. Its first step must use the BDF2
history: the angular flux, scalar flux and precursors at t = 0.2 and the step ratio 0.1 / 0.05 = 2.
A backward-Euler restart changes the flux by 20%. A solver with
time_scheme="theta" must reject the BDF2 restart data.

In a second case the writer executes to t = 0.21, so its last step is 0.01. A step of 0.1 after it
would grow by a factor of 10, more than 1 + sqrt(2). The reader's Execute doubles the steps instead:
0.02, 0.04, 0.08, and 0.06 to reach t = 0.41. The reference takes the same steps with Advance.

With the input variable timed_dump=True, only a third case runs. The writer advances to t = 0.21
(steps 0.1, 0.1, 0.01) and then executes with dt = 0.1. Its first step is limited to 0.02. The
writer waits after that step for the shortest dump interval, 30 s, so a timed dump writes restart
data, and the writer stops before the next step. The restart data must hold dt = 0.1, not the
shortened step. The reader, constructed with dt = 0.5, takes dt from the restart data, so its
Execute continues to double the steps: 0.04, 0.08, 0.1, 0.1, and 0.06 to reach t = 0.61. With
dt = 0.02 in the restart data, the reader would keep steps of 0.02.

The input variables use_gpus and sweep_type select the sweep.

Checks without timed_dump:
  BDF2_RESTART_MAX_REL_DIFF: max |phi_reader - phi_reference| / max phi_reference.
  BDF2_RESTART_SHORT_STEP_MAX_REL_DIFF: the same for the second case.
  BDF2_RESTART_SCHEME_MISMATCH_REJECTED: 1 if the theta solver rejects the restart data.
Checks with timed_dump=True:
  BDF2_RESTART_TIMED_DUMP_DT: the reader's time step after Initialize.
  BDF2_RESTART_TIMED_DUMP_MAX_REL_DIFF: the same as BDF2_RESTART_MAX_REL_DIFF.
"""

import os
import shutil
import sys
import time
import numpy as np

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank
size = comm.size

_mpi_ops = {"sum": MPI.SUM, "max": MPI.MAX, "min": MPI.MIN}


def MPIAllReduce(value, op="sum"):
    return comm.allreduce(value, op=_mpi_ops[op])


if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.source import VolumetricSource
    from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver

XS_TEXT = """NUM_GROUPS 1
NUM_MOMENTS 1
NUM_PRECURSORS 1
SIGMA_T_BEGIN
0 1.0
SIGMA_T_END
SIGMA_A_BEGIN
0 0.5
SIGMA_A_END
SIGMA_F_BEGIN
0 0.1
SIGMA_F_END
NU_PROMPT_BEGIN
0 2.4
NU_PROMPT_END
NU_DELAYED_BEGIN
0 0.05
NU_DELAYED_END
CHI_PROMPT_BEGIN
0 1.0
CHI_PROMPT_END
INV_VELOCITY_BEGIN
0 1.0
INV_VELOCITY_END
CHI_DELAYED_BEGIN
G_PRECURSOR_VAL 0 0 1.0
CHI_DELAYED_END
PRECURSOR_DECAY_CONSTANTS_BEGIN
0 2.0
PRECURSOR_DECAY_CONSTANTS_END
PRECURSOR_FRACTIONAL_YIELDS_BEGIN
0 1.0
PRECURSOR_FRACTIONAL_YIELDS_END
TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 0.5
TRANSFER_MOMENTS_END
"""


def build_problem(xs_path, restart_read="", restart_write="", write_interval=0):
    nodes = [0.1 * i for i in range(21)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(xs_path)
    options = {
        "save_angular_flux": True,
        "use_precursors": True,
        "verbose_inner_iterations": False,
        "verbose_outer_iterations": False,
    }
    if restart_read:
        options["read_restart_path"] = restart_read
    if restart_write:
        options["restart_writes_enabled"] = True
        options["write_restart_path"] = restart_write
        options["write_restart_time_interval"] = write_interval
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        time_dependent=True,
        use_gpus=globals().get("use_gpus", False),
        sweep_type=globals().get("sweep_type", "AAH"),
        groupsets=[
            {
                "groups_from_to": [0, 0],
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 200,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[
            VolumetricSource(block_ids=[0], group_strength=[1.0], start_time=0.0, end_time=0.25)
        ],
        boundary_conditions=[
            {"name": "zmin", "type": "reflecting"},
            {"name": "zmax", "type": "vacuum"},
        ],
        options=options,
    )


if __name__ == "__main__":
    restart_dir = "transient_bdf2_restart_data"
    restart_stem = os.path.join(restart_dir, "transient")
    xs_path = os.path.join(restart_dir, "one_group_delayed.xs")
    if rank == 0:
        shutil.rmtree(restart_dir, ignore_errors=True)
        os.makedirs(restart_dir)
        with open(xs_path, "w") as f:
            f.write(XS_TEXT)
    comm.Barrier()

    def reference_phi(reference_dts):
        """Local scalar flux of an uninterrupted transient with the given steps."""
        reference = build_problem(xs_path)
        solver = TransientSolver(
            problem=reference, dt=0.1, stop_time=10.0, time_scheme="bdf2",
            initial_state="zero", verbose=False,
        )
        solver.Initialize()
        for dt in reference_dts:
            solver.SetTimeStep(dt)
            solver.Advance()
        return np.array(reference.GetPhiNewLocal())

    def relative_difference(phi, phi_ref):
        """Max |phi - phi_ref| over all ranks, relative to max |phi_ref|."""
        local_diff = float(np.max(np.abs(phi - phi_ref))) if phi.size else 0.0
        local_max = float(np.max(np.abs(phi_ref))) if phi_ref.size else 0.0
        return MPIAllReduce(local_diff, "max") / MPIAllReduce(local_max, "max")

    def resumed_difference(tag, reference_dts, write_stop_time, read_stop_time):
        """Max relative difference of a resumed transient from the uninterrupted one."""
        phi_ref = reference_phi(reference_dts)

        stem = os.path.join(restart_dir, tag)
        writer = build_problem(xs_path, restart_write=stem)
        solver = TransientSolver(
            problem=writer, dt=0.1, stop_time=write_stop_time, time_scheme="bdf2",
            initial_state="zero", verbose=False,
        )
        solver.Initialize()
        solver.Execute()

        reader = build_problem(xs_path, restart_read=stem)
        solver = TransientSolver(
            problem=reader, dt=0.1, stop_time=read_stop_time, time_scheme="bdf2", verbose=False
        )
        solver.Initialize()
        solver.Execute()
        return relative_difference(np.array(reader.GetPhiNewLocal()), phi_ref)

    def timed_dump_case():
        """Time step and relative difference after resuming from a timed dump in the ramp."""
        phi_ref = reference_phi((0.1, 0.1, 0.01, 0.02, 0.04, 0.08, 0.1, 0.1, 0.06))

        stem = os.path.join(restart_dir, "timed_dump")
        writer = build_problem(xs_path, restart_write=stem, write_interval=30)
        solver = TransientSolver(
            problem=writer, dt=0.1, stop_time=0.61, time_scheme="bdf2",
            initial_state="zero", verbose=False,
        )
        solver.Initialize()
        for dt in (0.1, 0.1, 0.01):
            solver.SetTimeStep(dt)
            solver.Advance()
        solver.SetTimeStep(0.1)

        class StopWriter(Exception):
            pass

        steps_started = []

        def pre_advance():
            # Stop before the second step of Execute, after the timed dump of the first.
            if steps_started:
                raise StopWriter()
            steps_started.append(True)

        solver.SetPreAdvanceCallback(pre_advance)
        # The dump interval runs from the construction of the writer.
        solver.SetPostAdvanceCallback(lambda: time.sleep(31.0))
        try:
            solver.Execute()
        except StopWriter:
            pass

        reader = build_problem(xs_path, restart_read=stem)
        solver = TransientSolver(
            problem=reader, dt=0.5, stop_time=0.61, time_scheme="bdf2", verbose=False
        )
        solver.Initialize()
        restored_dt = reader.GetTimeStep()
        solver.Execute()
        return restored_dt, relative_difference(np.array(reader.GetPhiNewLocal()), phi_ref)

    if globals().get("timed_dump", False):
        timed_dump_dt, timed_dump_diff = timed_dump_case()
        if rank == 0:
            print(f"BDF2_RESTART_TIMED_DUMP_DT={timed_dump_dt:.10e}")
            print(f"BDF2_RESTART_TIMED_DUMP_MAX_REL_DIFF={timed_dump_diff:.10e}")
    else:
        diff = resumed_difference("transient", (0.1, 0.1, 0.05, 0.1, 0.1, 0.1), 0.25, 0.55)
        short_step_diff = resumed_difference(
            "short_step", (0.1, 0.1, 0.01, 0.02, 0.04, 0.08, 0.06), 0.21, 0.41
        )

        theta_reader = build_problem(xs_path, restart_read=restart_stem)
        theta_solver = TransientSolver(problem=theta_reader, dt=0.1, stop_time=0.55, theta=1.0)
        try:
            theta_solver.Initialize()
            mismatch_rejected = 0
        except Exception:
            mismatch_rejected = 1

        if rank == 0:
            print(f"BDF2_RESTART_MAX_REL_DIFF={diff:.10e}")
            print(f"BDF2_RESTART_SHORT_STEP_MAX_REL_DIFF={short_step_diff:.10e}")
            print(f"BDF2_RESTART_SCHEME_MISMATCH_REJECTED={mismatch_rejected}")
    comm.Barrier()
    if rank == 0:
        shutil.rmtree(restart_dir, ignore_errors=True)
