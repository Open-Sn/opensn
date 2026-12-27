Solvers
=======

The OpenSn solver interface is built around two components:

* a *problem* object that defines the transport model, mesh, groupsets,
  materials, sources, and boundary conditions, and
* a *solver* object that decides how that problem is advanced or iterated.

For linear Boltzmann transport, the most important problem classes are:

* :py:class:`pyopensn.solver.DiscreteOrdinatesProblem`
* :py:class:`pyopensn.solver.DiscreteOrdinatesCurvilinearProblem`

The main solver classes are:

* :py:class:`pyopensn.solver.SteadyStateSourceSolver`
* :py:class:`pyopensn.solver.TransientSolver`
* :py:class:`pyopensn.solver.PowerIterationKEigenSolver`
* :py:class:`pyopensn.solver.NonLinearKEigenSolver`

This section describes what each solver does, how the problem and solver layers
work together, which options belong where, and how transient problems can be
run either with :py:meth:`Execute` or with an explicit Python timestep loop.

.. note::

   GPU support is chosen on the problem side with ``use_gpus=True`` together
   with a compatible sweep path. In practice, solver GPU support depends on
   whether the associated problem configuration supports GPU sweeps.

Overview
========

The usual workflow is:

1. Construct a problem.
2. Construct a solver using that problem.
3. Call :py:meth:`Initialize`.
4. Call :py:meth:`Execute`, or for transient problems, repeatedly call
   :py:meth:`Advance`.

Example:

.. code-block:: python

   from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver

   phys = DiscreteOrdinatesProblem(...)

   solver = SteadyStateSourceSolver(problem=phys)
   solver.Initialize()
   solver.Execute()

.. note::

   The problem owns the transport state. The solver owns the algorithm used to
   advance that state. This distinction matters because you can often reuse the
   same problem with different solvers or switch the problem between
   steady-state, time-dependent, or adjoint modes.

.. note::

   In practice, most user scripts spend more lines constructing the problem than
   constructing the solver. That is expected. The problem captures the physics
   model; the solver choice mainly determines how that model is driven.

Validation and lifecycle
========================

OpenSn validates a problem when it is constructed and revalidates it before every
solver operation. Solver-specific restrictions are separate. For example, external
sources are valid on a fixed-source problem, but a k-eigenvalue solver rejects them.

``Initialize`` must succeed before ``Execute`` or ``Advance``. Calling it again
starts a fresh initialization. A failure leaves the solver uninitialized. Supported
problem changes are checked immediately and before the next solver operation.

Problem construction, setters, and transport-solver calls are collective. Call them
on every rank in the same order with equivalent input.

Several solver objects may drive the same problem sequentially. The transport
state remains in the problem for the next solver. Problem setters affect every
solver that shares the problem. Temporary solver settings are restored on return.

Base Classes
============

All solver objects derive from :py:class:`pyopensn.solver.Solver`, which
provides:

* :py:meth:`Initialize`
* :py:meth:`Execute`
* :py:meth:`Advance`

All transport problems derive from :py:class:`pyopensn.solver.Problem`, and all
linear Boltzmann problems derive from :py:class:`pyopensn.solver.LBSProblem`.

In practice, users usually work with the concrete classes rather than the base
classes, but it is useful to remember that:

* problem methods operate on the transport model and solution state
* solver methods operate on how that state is computed

.. note::

   If something sounds like "what problem am I solving?", it probably belongs on
   the problem object. If it sounds like "how do I advance or iterate that
   problem?", it probably belongs on the solver object.

.. note::

   This split is especially helpful when debugging. If results look physically
   wrong, inspect the problem configuration first. If results look physically
   reasonable but convergence or runtime is poor, inspect the solver and
   groupset iteration settings next.

LBS Problem
===========

:py:class:`pyopensn.solver.LBSProblem` is the shared base for the linear
Boltzmann problem classes. The Python API on this base class provides common
operations such as:

* scalar flux field-function access with
  :py:meth:`pyopensn.solver.LBSProblem.GetScalarFluxFieldFunction`
* derived field-function access with
  :py:meth:`pyopensn.solver.LBSProblem.CreateFieldFunction`
* current time and timestep queries with :py:meth:`GetTime` and
  :py:meth:`GetTimeStep`
* fission diagnostics with :py:meth:`ComputeFissionRate` and
  :py:meth:`ComputeFissionProduction`
* read-only views of the local flux moments, in node, moment, group order, with
  :py:meth:`GetPhiOldLocal` and :py:meth:`GetPhiNewLocal` (a copy when the problem has
  several groupsets)
* flux/source I/O helpers
* source and material reassignment with :py:meth:`SetPointSources`,
  :py:meth:`SetVolumetricSources`, and :py:meth:`SetXSMap`
* transport-mode changes with :py:meth:`SetAdjoint` and :py:meth:`SetForward`

.. note::

   These common methods are available regardless of which specific LBS solver
   you pair with the problem. This is why postprocessing and source/material
   updates are usually described at the problem level rather than at the solver
   level.

Discrete Ordinates Problem
==========================

:py:class:`pyopensn.solver.DiscreteOrdinatesProblem` is the standard Cartesian
discrete ordinates problem class.

Its constructor takes the main transport-model inputs:

* ``mesh``
* ``num_groups``
* ``groupsets``
* ``xs_map``
* ``boundary_conditions``
* ``point_sources``
* ``volumetric_sources``
* ``options``
* ``sweep_type``
* ``time_dependent``
* ``use_gpus``

The most important constructor inputs are:

* ``groupsets``: partitions all energy groups into ordered, contiguous ranges and
  defines the angular quadrature and iterative behavior for each range
* ``xs_map``: maps mesh block ids to cross sections
* ``boundary_conditions``: defines vacuum, reflecting, isotropic, or arbitrary
  inflow boundaries
* ``options``: controls restart behavior, verbosity, precursor usage, angular
  flux storage, and other global settings. The across-groupset (AGS) controls
  are solver parameters, not problem options.

Problem options available in Python include:

* ``max_mpi_message_size``
* ``max_mpi_outstanding_sends``
* ``restart_writes_enabled``
* ``write_delayed_psi_to_restart``
* ``write_angular_flux_to_restart``
* ``read_restart_path``
* ``read_initial_condition_path``
* ``write_restart_path``
* ``write_restart_time_interval``
* ``use_precursors`` (alias ``delayed_neutrons``)
* ``use_source_moments``
* ``save_angular_flux``
* ``adjoint``
* ``verbose_inner_iterations``
* ``verbose_outer_iterations``
* ``dsa_void_sigma_tr`` (see :doc:`iterative_methods`)
* ``field_function_prefix_option``
* ``field_function_prefix``
* ``fused_aao_sweep`` and ``fused_aao_lanes`` for GPU ``"AAH"`` sweeps (see
  :doc:`discrete_ordinates_problems`)
* ``sweep_setup_threads`` for sweep ordering and supported FLUDS setup (see
  :doc:`discrete_ordinates_problems`)

``use_precursors`` controls whether delayed-neutron precursor treatment is kept
active for the problem. When it is not given, it is ``True`` if the active
cross-section map has a fissionable material and ``False`` otherwise, and each
:py:meth:`SetXSMap` call re-evaluates it. This should usually stay
enabled for transient and k-eigen workflows unless you explicitly want a
prompt-only model. With ``use_precursors=False``, delayed neutrons are omitted
from steady-state and k-eigenvalue solves as well as from transients, which
lowers :math:`k_\text{eff}` by approximately the delayed fraction (a k-eigenvalue
solve gives the prompt eigenvalue). Every solve on a problem uses the same
model, so a steady state is an equilibrium of the transient that follows it.
``delayed_neutrons`` is an alias of ``use_precursors``; give only one of the two
names.

``read_restart_path`` reads a full restart for continuing a compatible solve.
``read_initial_condition_path`` reads restart data as an initial condition (the
two options are alternatives; setting both is rejected); this
is the option to use when a :py:class:`pyopensn.solver.TransientSolver` should
start from a separately written steady-state restart. The initial condition is
loaded once per problem, by the first ``TransientSolver.Initialize()``. Calling
``Initialize()`` again, or initializing another transient solver on the same
problem, continues from the problem's current state. Full transient
continuation restarts require angular flux state. If the problem has delayed
sweep angular state, including partitioned parallel, reflected-boundary, or
cyclic-sweep cases, continuation also requires delayed sweep angular-flux
buffers in the restart. The steady-state initial-condition path can reconstruct
angular state from flux moments if ``write_angular_flux_to_restart`` or
``write_delayed_psi_to_restart`` were disabled in the steady run.

Current steady-state restart files store cell IDs, node coordinates, and
cellwise flux moments and precursor values. They can be read with a different
MPI rank count or mesh partition, provided the mesh, discretization, groups,
moments, and adjoint mode are compatible. This also applies when a steady-state
restart supplies a transient initial condition. With a different rank count or
partition, the reader does not load the saved angular flux or the delayed
angular flux. A transient that starts from such a restart reconstructs its
angular state from the flux moments. Keep the original rank count and partition
to reuse the saved angular state when ``save_angular_flux`` is enabled.

The ``moment_harmonics`` dataset lists the degree and order of each moment.
The reader matches harmonics by these labels, including the previous time
level of a BDF2 restart. The same set of harmonics can appear in a different
order. Older files without labels require the original moment order.

Full transient restarts also contain local and delayed angular-flux state
whose layout depends on the sweep decomposition. Read such a restart with
the same MPI rank count and partition used to write it. Restart files in
the legacy rank-local format have the same restriction.

A steady solve can use the saved moments as an initial guess with a
different quadrature or groupset partition. If the stored angular layout
does not match, the reader warns and clears both local and lagged angular
flux for all groupsets. If only some writer files with angular data for
a groupset match its layout, the reader rejects the inconsistent restart.
A delayed-flux dataset in a file with angular metadata must also have
its layout fingerprint.

When reusing saved angular flux, use the same groupset energy ranges,
ordered directions and quadrature weights. Two rules with the same number
of angles can assign different directions to the stored values. This also
applies to a steady restart that supplies angular flux to a transient.
The reader rejects such a restart if its quadrature or groupset partition
differs, also when the rank count or mesh partition changes.
For a new quadrature, write a steady initial condition with both
``write_angular_flux_to_restart`` and ``write_delayed_psi_to_restart``
disabled so the transient reconstructs its angular state from moments.
Reconstruction preserves the saved scalar flux. The angular distribution
and its higher moments are approximate and can change with the rule.

Restart files with angular data record the groupset count in
``psi_num_groupsets``. For each stored groupset, the
``psi_first_group_gsN`` and ``psi_last_group_gsN`` attributes give the
inclusive group range, where ``N`` is the zero-based groupset index.
The rank-local ``psi_quadrature_gsN`` dataset contains four doubles per
direction in angular-flux order, the three unit-vector components followed
by the normalized weight. The reader warns when an older file lacks this
information. For such files, check the quadrature against the original
input before continuing.

A given ``use_precursors`` value is treated as user intent and persists across later
:py:meth:`SetXSMap` calls, even if the current cross-section map temporarily has
no precursor-bearing material. If cross sections are swapped, existing
precursor concentrations are remapped by spatial node and precursor-family
index, and the decay constants, yields, and emission spectra of the new material
apply from the next step on. New families start at zero and removed families are
discarded. The warning reports the global sum of the absolute discarded nodal
concentrations. If a swap assigns a cell a material without precursors, that
cell's precursor concentrations are discarded, and precursor families
reintroduced by a later swap start from zero. Without a given value, a swap to a
map with no fissionable material sets ``use_precursors`` to ``False`` and
discards all precursor concentrations, and the warning reports their sum in the
same way.

If any fissionable material in the active map contains precursor data and
``use_precursors=True``, then all fissionable materials in that map must
contain precursor data. Non-fissionable materials may have zero precursors.

.. note::

   Restart state is primarily problem-owned. The common restart payload stores
   flux moments, time metadata, precursor data, and any required
   discrete-ordinates angular state. Solver types can add only the small extra
   pieces they need on top of that common payload. Restart reads occur during
   :py:meth:`Initialize`. Timed restart dumps can be written by solvers that
   execute over multiple outer iterations or timesteps, such as
   :py:class:`pyopensn.solver.PowerIterationKEigenSolver` and
   :py:class:`pyopensn.solver.TransientSolver`.

.. note::

   Most numerical iteration settings that control transport sweeps live in the
   ``groupsets`` entries, not on the outer solver object. The main exception is
   :py:class:`pyopensn.solver.NonLinearKEigenSolver`, which has its own internal
   nonlinear and linear tolerance settings.

.. note::

   A good first mental split is:

   * ``groupsets`` control transport iteration and angular treatment,
   * ``xs_map`` and sources define the physics being solved,
   * ``options`` control global problem behavior such as restarts, verbosity,
     precursor treatment, and stored output.

Time-Dependent and Steady-State Modes
-------------------------------------

:py:class:`pyopensn.solver.DiscreteOrdinatesProblem` can operate in either
steady-state or time-dependent mode.

Use:

* :py:meth:`SetTimeDependentMode`
* :py:meth:`SetSteadyStateMode`
* :py:meth:`IsTimeDependent`

Important behavior:

* transient solves require the problem to be in time-dependent mode
* steady-state and k-eigenvalue solves require the problem to be in steady-state
  mode
* switching modes preserves sources and boundary conditions, unlike
  :py:meth:`SetAdjoint`, which clears sources and boundary sources

.. note::

   If you are moving from a steady-state solve into a transient solve, a common
   pattern is:

   1. solve the steady-state problem,
   2. call :py:meth:`SetTimeDependentMode`,
   3. construct and initialize a :py:class:`pyopensn.solver.TransientSolver`.

.. note::

   Mode is part of the problem state, not part of the solver object. That is
   why a solver may reject a problem that is otherwise fully defined if the
   problem is currently in the wrong mode.

.. note::

   For time-dependent mode, the problem must have been created with
   ``save_angular_flux=True``.

Angular-Flux-Specific Features
------------------------------

:py:class:`pyopensn.solver.DiscreteOrdinatesProblem` also provides:

* :py:meth:`SetBoundaryOptions`
* :py:meth:`GetPsi`
* :py:meth:`GetAngularFieldFunctionList`
* :py:meth:`ComputeLeakage`

Important requirement:

* if you need stored angular fluxes or angular flux field functions, enable
  ``options={"save_angular_flux": True}`` when creating the problem

.. note::

   ``save_angular_flux=True`` stores the angular flux, which workflows such as
   transient solves need, and increases memory use. ``ComputeLeakage`` does not
   need it. It uses the face outflow tallies and the incident boundary fluxes.

DiscreteOrdinatesCurvilinearProblem
-----------------------------------

:py:class:`pyopensn.solver.DiscreteOrdinatesCurvilinearProblem` is the
curvilinear companion to the Cartesian problem class.

It uses the same general structure as
:py:class:`pyopensn.solver.DiscreteOrdinatesProblem`, but is intended for
curvilinear geometry and currently requires:

* a cylindrical mesh with ``GLCProductQuadrature2DRZ`` quadrature, or
* a 1D spherical mesh with ``GLProductQuadrature1DSpherical`` quadrature

This problem type is experimental, and it should be treated that way in
production workflows.

CPU RZ and 1D spherical curvilinear solves support both ``sweep_type="AAH"`` and
``sweep_type="CBC"``. Use ``AAH`` as the default, particularly when cyclic sweep
dependencies are possible. Both sweep types can break spatial sweep cycles with
``allow_cycles=True``, as in Cartesian geometry. A 1D spherical mesh has no
spatial sweep cycles. RZ meshes can have spatial sweep cycles.

.. note::

   The curvilinear problem class is best used when the mesh and quadrature are
   already being chosen with cylindrical geometry in mind. It is not just a
   cosmetic variant of the Cartesian problem.

Steady-State Source Solver
==========================

:py:class:`pyopensn.solver.SteadyStateSourceSolver` is the standard source-driven
steady-state transport solver.

Use it when:

* the problem is not time-dependent, and
* you want the solution driven by fixed volumetric sources, point sources, and
  boundary conditions rather than an eigenvalue solve

Constructor
-----------

The constructor takes:

* ``problem``: an existing :py:class:`pyopensn.solver.DiscreteOrdinatesProblem`
  or :py:class:`pyopensn.solver.DiscreteOrdinatesCurvilinearProblem`
* ``max_ags_iterations``, ``ags_tolerance``, ``ags_convergence_check`` and
  ``ags_groupset_order``: the across-groupset (AGS) controls, used only with
  more than one groupset or with CSDA positron annihilation photons (see
  :doc:`csda`). ``max_ags_iterations`` defaults to ``100`` per
  transport solve (see :doc:`iterative_methods`)

GPU support
-----------

This solver can run with GPU acceleration when the associated
:py:class:`pyopensn.solver.DiscreteOrdinatesProblem` is configured for GPU
sweeps. In practice, that means:

* ``use_gpus=True`` on the problem (both ``sweep_type="AAH"`` and
  ``sweep_type="CBC"`` support GPU acceleration), and
* a non-curvilinear, non-time-dependent problem.

Example:

.. code-block:: python

   phys = DiscreteOrdinatesProblem(...)
   solver = SteadyStateSourceSolver(problem=phys)
   solver.Initialize()
   solver.Execute()

How It Operates
---------------

At a high level, the steady-state solver:

1. checks that the problem is in steady-state mode,
2. optionally reads restart data,
3. calls the AGS solver attached to the problem,
4. optionally writes restart data,
5. optionally computes precursor fields,
6. in adjoint mode, reorients the solution (swaps each direction's angular flux
   with that of its opposite direction and multiplies each flux moment of
   degree :math:`\ell` by :math:`(-1)^\ell`), and
7. updates the completed transport state and balance information

If the transport solve stops at its iteration limit, the solver logs a warning
and keeps the unconverged result. :py:meth:`IsConverged` returns whether the
last :py:meth:`Execute` converged, and :py:meth:`GetNumSweeps` returns the
cumulative number of sweeps.

The corresponding balance summary is available from
:py:meth:`ComputeBalanceTable`.

When CSDA is enabled, the balance table replaces ``balance`` with
``csda_particle_deposition_rate``, ``csda_particle_balance``, the energy
production, inflow, and outflow rates, and ``csda_energy_balance``. See :doc:`csda` for the CSDA balance definitions and
convergence guidance.

.. note::

   This is the simplest outer solver in the LBS stack. Most of the numerical
   work is still being done by the groupset solves configured on the problem and
   the AGS iteration that this solver controls.

.. note::

   If a steady-state solve is unexpectedly slow, the most likely tuning targets
   are still the groupset iterative settings and acceleration options on the
   problem, not the steady-state solver object itself.

.. note::

   This solver is the standard baseline for source-driven transport. If the problem
   is not intrinsically an eigenvalue or transient problem, this is usually the
   first solver to reach for.

Adjoint Steady-State Solves
---------------------------

The same steady-state solver is also used for adjoint transport solves.

An adjoint solution answers a different question than a forward solution.
Instead of computing the particle field produced by a physical source, it
computes the importance of particles to a response of interest. That is why
adjoint solves are useful in detector analysis, response calculations,
importance studies, and related sensitivity workflows.

In OpenSn, an adjoint solve is still a steady-state transport solve, but the
problem is placed in adjoint mode so that the transport operator, materials,
and source interpretation are all treated in the adjoint sense.

Adjoint calculations are supported only for Cartesian geometries. OpenSn
rejects adjoint mode for cylindrical and spherical coordinate systems because
their angular-redistribution terms require dedicated discrete-adjoint sweeps.
Adjoint mode also requires the standard angular operators
(``operator_method='standard'``); Galerkin quadratures are rejected because
transposing the cross sections does not, in general, give the exact discrete
adjoint of the Galerkin scattering operator.

There are two common ways to enable adjoint mode:

* set ``options={"adjoint": True}`` when constructing the problem, or
* call :py:meth:`pyopensn.solver.LBSProblem.SetAdjoint(True)` before solving

Typical pattern:

.. code-block:: python

   phys = DiscreteOrdinatesProblem(
       ...,
       options={"adjoint": True},
   )

   solver = SteadyStateSourceSolver(problem=phys)
   solver.Initialize()
   solver.Execute()

or:

.. code-block:: python

   phys = DiscreteOrdinatesProblem(...)
   phys.SetAdjoint(True)
   phys.SetVolumetricSources(volumetric_sources=adjoint_sources)
   phys.SetBoundaryOptions(boundary_conditions=adjoint_boundaries)

   solver = SteadyStateSourceSolver(problem=phys)
   solver.Initialize()
   solver.Execute()

Important behavior:

* adjoint mode is a property of the problem, not of the solver object
* if :py:meth:`SetAdjoint(True)` changes the current mode, OpenSn performs a
  mode reset
* that reset reinitializes materials in adjoint mode, clears point and
  volumetric sources and isotropic and arbitrary boundaries (which become
  vacuum), keeps vacuum and reflecting boundaries, and zeroes scalar and angular
  flux state
* after such a mode change, the desired adjoint sources and boundary sources
  must be applied before solving

At the end of the steady-state solve, OpenSn reorients the adjoint solution. The
adjoint is computed with the forward sweeps, so the angular flux stored for
direction :math:`\vec{\Omega}_n` is the adjoint flux for
:math:`-\vec{\Omega}_n`. Reorientation swaps each direction's angular flux with
that of its opposite direction and multiplies each flux moment of degree
:math:`\ell` by :math:`(-1)^\ell`, so forward and adjoint quantities with the same direction index refer to the same
direction (see :doc:`../theory/adjoint`).

.. note::

   Time-dependent adjoint problems are not supported. Adjoint mode is therefore
   a steady-state Cartesian capability in the current solver stack.

.. note::

   A useful mental model is: the solver algorithm does not become a different
   object in adjoint mode. Instead, the same steady-state solve is applied to a
   problem whose transport data and source interpretation have been switched to
   the adjoint form.

Transient Solver
================

:py:class:`pyopensn.solver.TransientSolver` advances a
:py:class:`pyopensn.solver.DiscreteOrdinatesProblem` in time.

Use it when:

* the problem is in time-dependent mode, and
* you want a backward Euler, Crank-Nicolson, other theta-scheme, or BDF2
  transient update

Supported problems
------------------

Transient solves do not currently support curvilinear (RZ or 1D spherical) geometry, adjoint
mode, or GPU acceleration with ``sweep_type="CBC"``. A problem with any of these is rejected when
it is created with ``time_dependent=True`` or switched with ``SetTimeDependentMode()``.

With ``use_gpus=True`` and ``sweep_type="AAH"``, the transient sweeps run on the GPU with either
the all-at-once scheduler or ``options.fused_aao_sweep=True``. They solve the same theta-scheme
equations as the CPU sweeps, so the two agree to floating-point rounding and iteration tolerance.

Constructor
-----------

The transient solver constructor takes:

* ``problem``: an existing
  :py:class:`pyopensn.solver.DiscreteOrdinatesProblem`
* ``dt``: timestep size, default ``2.0e-3``
* ``stop_time``: final execution time, default ``0.1``
* ``theta``: time differencing parameter of the theta scheme, default ``0.5``
* ``time_scheme``: ``"theta"`` (default) or ``"bdf2"``
* ``initial_state``: ``"existing"`` or ``"zero"``
* ``verbose``: enable or disable transient log output
* ``max_ags_iterations``, ``ags_tolerance``, ``ags_convergence_check`` and
  ``ags_groupset_order``: the across-groupset (AGS) controls, used only with
  more than one groupset. ``max_ags_iterations`` defaults to ``100`` per time step
  (see :doc:`iterative_methods`)

.. important::

   Transient problems require ``save_angular_flux=True`` in the problem
   options. Set this on the
   :py:class:`pyopensn.solver.DiscreteOrdinatesProblem` before constructing the
   :py:class:`pyopensn.solver.TransientSolver`.

The problem stores one copy of the angular flux. Every sweep of a step reads it
as the state at the start of the step. After the groupsets converge, one more
sweep per groupset replaces it with the state at the end of the step. With a
Krylov inner method (GMRES, FGMRES, BiCGSTAB, or multi-iteration PETSc
Richardson), this sweep replaces the final sweep that the method needs anyway.
With ``classic_richardson``, and with ``petsc_richardson`` limited to one
iteration (``l_max_its = 1``), it is one sweep per groupset per step more than
the iterations themselves. On a GPU, the angular flux stays on the device
between steps and is copied to the host once per step, after that sweep.

An error raised before a step completes leaves the problem at the start of the
step: the time, the scalar flux, and the precursors are restored. If the error
comes from one of the final sweeps, or from the work that follows them before
the step completes, the groupsets already swept hold the angular flux at the
end of the step, and the solver cannot restore it. The problem then marks its
angular flux as mixed. Until the angular flux is replaced, :py:meth:`Advance`
and :py:meth:`Execute` of every transient solver on the problem raise an error,
and the problem writes no restart data. The ranks agree on this, so a step that
fails on some ranks only makes every rank raise the error at the next
:py:meth:`Advance`, :py:meth:`Execute`, or restart write.
:py:meth:`Initialize` with ``initial_state="zero"`` or with restart data
replaces the angular flux, and so does any solve that completes, such as a
steady-state solve after ``SetSteadyStateMode()``. ``initial_state="existing"``
keeps the angular flux and does not.

When a step completes, the time and the step count advance. Errors raised after
that do not undo the step: an error from the balance table that
``compute_balance=True`` prints at the end of :py:meth:`Advance`, from a
post-advance callback, or from a restart write. The problem then holds the state
at the end of the step, and calling :py:meth:`Advance` again takes the next step
instead of repeating this one.

The module also exposes:

* ``pyopensn.solver.BackwardEuler = 1.0``
* ``pyopensn.solver.CrankNicolson = 0.5``

Choosing the time scheme
------------------------

All schemes cost one transport solve per step.

* Backward Euler (``theta=BackwardEuler``) is first order and L-stable: it
  damps every mode, including the fast ones, without oscillation, but it needs
  small steps for accuracy.
* Crank-Nicolson (``theta=CrankNicolson``) is second order and has the smallest
  error of the three for smooth solutions. It is not L-stable: modes much
  faster than the time step are not damped and can oscillate from step to step,
  for example after a sudden change of a source or a material.
* BDF2 (``time_scheme="bdf2"``) is second order and L-stable. Use it when steps
  much larger than the fastest time scales are wanted with second-order
  accuracy. For smooth solutions and constant steps, the leading term of its
  error is about four times that of Crank-Nicolson. With varying steps, the
  ratio depends on the step ratios.

The :doc:`time discretization tutorial
<../tutorials/numerical_methods/time_discretization/time_schemes>` compares the
three schemes on problems with exact solutions.

BDF2 uses the two previous time levels, so it stores one more copy of the
angular flux, the scalar flux, and the precursors than the theta scheme. Its
first step after :py:meth:`Initialize` is a backward-Euler step, which keeps
the transient second-order accurate. A solver that resumes from a checkpoint
with compatible BDF2 history continues with BDF2 steps (see below). Each later
step must be less than :math:`1 + \sqrt{2} \approx 2.414` times the previous
one, the stability limit of variable-step BDF2. In :py:meth:`Advance`, a step
of :math:`1 + \sqrt{2}` times the previous one or more raises an error.
:py:meth:`Execute` instead limits each step to twice the previous one, so after
a shorter step, such as the shortened last step of an earlier
:py:meth:`Execute` or of the run that wrote the restart data, the steps double
until they reach ``dt``. Shrinking the step is always allowed.

If the transport solve of a BDF2 step raises an error, the solver keeps the
state at the start of the step. The previous time level is lost, so the next
step is a backward-Euler step. A step rejected before its solve, such as a step
that grows too much, keeps the previous time level, so the next step is still a
BDF2 step.

The previous time level belongs to the BDF2 solver. If another solver or Python
code changes the problem's state between its steps, the transient must start
again from the changed state with a backward-Euler step. :py:meth:`Initialize`
does this only with ``initial_state="existing"`` and without
``read_restart_path``. With ``initial_state="zero"``, it zeroes the state and
starts at time 0 instead. To continue from the changed state, construct a new
solver with ``initial_state="existing"`` and initialize it. With
``read_restart_path``, every :py:meth:`Initialize` reads the restart data again
and discards the changed state, so do not change the state of such a problem
between BDF2 steps.

A BDF2 restart includes the previous time level, so the resumed solver
continues with BDF2 steps. If a final post-advance callback changes the size of
the precursor array with :py:meth:`~pyopensn.solver.LBSProblem.SetXSMap`, the
restart omits the previous level and the resumed solver starts with a
backward-Euler step.

The restart stores the solver's nominal ``dt`` even after a shortened step,
so the resumed steps can grow back to ``dt``.

Meaning of ``initial_state``:

* ``"existing"``: start from the current problem state and the problem's current
  time. A second transient solver on the same problem therefore continues where
  the first one stopped; give it a later (absolute) ``stop_time``.
* ``"zero"``: zero the scalar flux, precursor state, and stored angular fluxes
  and start a new transient at time 0

Restart data (``read_restart_path``) and a pending initial condition
(``read_initial_condition_path``) set both the state and the time instead.

.. note::

   ``initial_state="existing"`` is the usual choice when a transient begins
   from a previously computed steady-state or eigenvalue solution.

.. note::

   ``initial_state="zero"`` is mostly useful for controlled studies where the
   transient should begin from a clean zero field rather than from whatever
   state the problem currently holds.

Using Execute
-------------

The simplest transient pattern is:

.. code-block:: python

   phys.SetTimeDependentMode()

   solver = TransientSolver(
       problem=phys,
       dt=1.0e-3,
       stop_time=0.1,
       theta=BackwardEuler,
   )
   solver.Initialize()
   solver.Execute()

During :py:meth:`Execute`, the solver repeatedly advances from the problem's
current time until it reaches ``stop_time``. ``stop_time`` is an absolute time:
if the problem is already at ``stop_time``, no steps are taken and a warning is
logged, and a ``stop_time`` earlier than the current time raises an error.

Important behavior:

* the last timestep is shortened automatically if needed so the solver lands
  exactly on ``stop_time``
* a theta-scheme step solves for the state at :math:`t^n + \theta\Delta t` and
  a BDF2 step for the state at :math:`t^{n+1}`. Time-dependent sources and
  boundary conditions (including on/off windows) are evaluated there: at the
  end of the step for backward Euler and BDF2 and at the midpoint for
  Crank-Nicolson (see :doc:`../theory/time_discretization`)
* pre- and post-advance callbacks, if registered, are called around each
  internal timestep

.. note::

   This transient path assumes the problem was created with
   ``options={"save_angular_flux": True}``. Without that option, transient
   setup is invalid.

Use:

* :py:meth:`SetPreAdvanceCallback`
* :py:meth:`SetPostAdvanceCallback`

for work such as adaptive timestep changes, output, or diagnostics.
A call to :py:meth:`SetTimeStep` updates the solver's nominal ``dt``
until the next such call or a restart read, including when called from a
callback. A pre-advance callback changes the step about to be taken. A
post-advance callback changes the next step. The latest nominal value
remains in effect after :py:meth:`Execute` and is stored in a restart.
Shortening a step at ``stop_time`` or for the BDF2 growth limit leaves
the nominal value unchanged.

Example:

.. code-block:: python

   solver = TransientSolver(problem=phys, dt=1.0e-3, stop_time=0.05)
   solver.Initialize()
   ff = phys.GetScalarFluxFieldFunction()

   def post_advance():
       print("time =", phys.GetTime())
       for field in ff:
           field.Update()

   solver.SetPostAdvanceCallback(post_advance)
   solver.Execute()

.. note::

   The callback-based ``Execute`` path is the most convenient when the timestep
   loop is conceptually owned by the solver and Python is only observing or
   lightly adjusting the run.

.. note::

   A good rule is: if you can describe the transient as "run to this final time
   and do a little work each step," use ``Execute``. If you instead think "each
   next step depends on Python decisions made after the previous one," use a
   manual loop.

Using an Explicit Python Timestep Loop
--------------------------------------

You can also drive the transient manually with :py:meth:`Advance`.

This is useful when:

* the timestep size depends on Python-side logic,
* material maps or sources are being changed between steps,
* output logic is easier to express directly in Python, or
* you want explicit control over exactly when each timestep is taken

Pattern:

.. code-block:: python

   phys.SetTimeDependentMode()

   solver = TransientSolver(problem=phys, dt=1.0e-3, theta=CrankNicolson)
   solver.Initialize()
   ff = phys.GetScalarFluxFieldFunction()

   for step in range(num_steps):
       if step < 10:
           solver.SetTimeStep(1.0e-4)
       else:
           solver.SetTimeStep(5.0e-4)

       solver.Advance()

       print("time =", phys.GetTime())
       print("fission production =", phys.ComputeFissionProduction("new"))

       for field in ff:
           field.Update()

Important points:

* :py:meth:`Initialize` must be called before the first :py:meth:`Advance`
* :py:meth:`SetTimeStep` and :py:meth:`SetTheta` act on subsequent calls to
  :py:meth:`Advance`. A BDF2 solver rejects :py:meth:`SetTheta` and a step
  that grows by a factor of :math:`1 + \sqrt{2}` or more, so the jump from
  ``1.0e-4`` to ``5.0e-4`` in the example above needs intermediate steps
* in a manual loop, *you* decide when to stop
* in a manual loop, ``stop_time`` is not the main control variable unless you
  choose to use it in your own Python logic
* transient problems still require ``options={"save_angular_flux": True}`` on
  the problem object
* a time step whose transport solve stops at its iteration limit logs a warning
  and continues. :py:meth:`IsConverged` stays ``False`` from that step until the
  next :py:meth:`Initialize`, so checking it after each :py:meth:`Advance`
  finds the first such step

.. note::

   The explicit Python loop is usually the better design when the transient is
   being coupled to user logic, control rules, or parameter changes between
   timesteps. It keeps the sequencing visible in the script.

.. note::

   The two transient styles are complementary. ``Execute`` is better when the
   time march is conceptually fixed and Python only needs hooks. A manual
   ``Advance`` loop is better when Python is actively steering the run.

Balance Table
-------------

:py:meth:`ComputeBalanceTable` of the steady-state, transient, power-iteration,
and nonlinear k-eigenvalue solvers summarizes where particles are produced and
lost. The rates are integrals over the whole domain and all groups:

* ``production_rate``: fixed, fission, and precursor sources (scaled by
  :math:`1/k_\text{eff}` in a k-eigenvalue solve),
* ``absorption_rate``: :math:`\sum_g\int\sigma_{a,g}\phi_{0,g}\,dV`,
* ``inflow_rate`` and ``outflow_rate``: the particles entering and leaving
  through the boundaries, and
* ``balance``: ``production_rate + inflow_rate - absorption_rate -
  outflow_rate``.

Cross sections that give a transfer between groups of different particle
species (neutron to photon, for example) make the absorption of a coupled
problem easy to misread: the neutron that is removed by a capture and the
photon that this capture produces appear in different groups. The table of a
typed problem therefore reports each species separately, together with the
rate at which the species gains particles from the others.

Typed problems
~~~~~~~~~~~~~~

A problem is *typed* when at least one group of its materials has a known
particle species (``neutron``, ``photon``, ``electron``, or ``positron``; see
:doc:`materials_xs`). A problem without particle types reports its table
exactly as before. Within a typed problem the
absorption cross section inferred from the total and the scattering matrix
when the cross sections are loaded subtracts only the transfers between
groups of the same species, as given by the cross sections' own particle
types. A transfer to another species is not subtracted as scattering: the
receiving species gains a source (``cross_species_transfer_rate`` below), and
the sending species keeps the loss in its absorption.

For each species :math:`s` the table holds

* ``absorption_rate``, ``production_rate``, ``inflow_rate``, and
  ``outflow_rate``: the same rates, restricted to the groups of :math:`s`
  (the absorption uses the absorption cross section of the species' own
  groups),
* ``cross_species_transfer_rate``:

  .. math::

     X_s = \sum_{\text{cells}}\;\sum_{g\in s}\;\sum_{h\notin s}
     S_{0}[g\leftarrow h]\,\phi_{0,h}\,V,

  the P0 transfers from groups of other species into the groups of :math:`s`.
  It is a gain of :math:`s`; the loss is already in the absorption of the
  sending species. This P0 part is not scaled by :math:`1/k_\text{eff}`, and
* ``annihilation_photon_rate``: present when the problem has a CSDA
  annihilation coupling into a group of the species (see :doc:`csda`); it is
  0.0 when no positron emits. Its ``cross_species_transfer_rate`` includes
  these photons, scaled by the balance table's scaling factor as the
  total's production is (:math:`1/k_\text{eff}` in the eigenvalue solvers),
  and this key holds that part. The total counts the photons once, in
  ``production_rate``, and nets only the P0 transfers out of its absorption.
  The sum over the species of ``cross_species_transfer_rate`` less
  ``annihilation_photon_rate`` is therefore the total's transfer,
* ``inactive_transfer_rate``: present when a material has more groups than the
  problem transports (see below), and
* ``balance``: ``production_rate + inflow_rate + cross_species_transfer_rate -
  absorption_rate - outflow_rate``, less ``inactive_transfer_rate`` when
  present, which vanishes for a converged steady state.

The top-level rates keep their names and meaning for every problem. In a typed
problem ``absorption_rate`` is net of the cross-species transfers: the sum of
the species' absorption rates, less the sum of their P0 transfer rates, which
is what the same data give when the absorption is inferred over all groups,
and less the part of the inactive transfer that the species' absorption already
counts (see below). The annihilation photons are not netted out, since the
total counts them in ``production_rate``. So
``production_rate + inflow_rate - absorption_rate - outflow_rate`` equals the
total ``balance`` for a problem without omitted groups, and scripts that read
only the top-level entries work unchanged. With omitted groups the total
``balance`` is that sum less the total ``inactive_transfer_rate``. The preCICE
recipe of :doc:`precice_coupling`, which takes the source rate from
``production_rate + inflow_rate``, is unchanged.

Omitted groups
~~~~~~~~~~~~~~

When a material has more groups than the problem transports, the total
``inactive_transfer_rate`` (see :doc:`discrete_ordinates_problems`) is split by
species. A transfer from a simulated group into an omitted group of the same
species is not in the absorption, which counts transfers between groups of one
species only, so it stays out of the species' absorption and the species
subtracts it, as ``inactive_transfer_rate``, in its balance. A transfer into an
omitted group of another species is already a loss in the absorption of the
sending species, so it is not subtracted again; the total's absorption is net
of it. The species balances then add up to the total balance. The split follows
the absorption of the balance: the material's particle types in a forward
solve and the problem's in an adjoint solve.

A forward material without particle types has no species of its own for its
omitted groups. All its transfers into omitted groups are then assigned to the
sending group's species as inactive transfer, and none of them is netted out of
the total's absorption.

Adjoint mode
~~~~~~~~~~~~

In an adjoint solve the transfer matrices are transposed. A transfer from the
neutron to the photon group in the forward problem becomes a gain of the
*neutron* table, ``cross_species_transfer_rate`` is evaluated with the
transposed matrices, and the absorption of a species subtracts the transposed
entries between its own groups only. The totals are the same as for the
all-species adjoint table of the same data.

Python dictionary and log
~~~~~~~~~~~~~~~~~~~~~~~~~

For a problem without particle types the dictionary returned by
:py:meth:`ComputeBalanceTable` is unchanged. For a typed problem it has the
same top-level keys and one more, ``species``: a dictionary from the species
name to a dictionary with the keys ``absorption_rate``, ``production_rate``,
``inflow_rate``, ``outflow_rate``, ``cross_species_transfer_rate``, and
``balance``, plus ``inactive_transfer_rate``, ``annihilation_photon_rate``,
``uncollided_outflow_rate``, and CSDA and inventory entries where they apply. The
species are in the order of their first groups.

.. code-block:: python

   table = solver.ComputeBalanceTable()
   total_balance = table["balance"]
   for name, rates in table["species"].items():
       print(name, rates["cross_species_transfer_rate"], rates["balance"])

In a CSDA problem the ``balance`` key is omitted in the total and in every
species table, which report ``csda_particle_balance`` instead (see
:doc:`csda`); the example then raises ``KeyError``. Read
``table.get("balance")`` or the CSDA keys in that case.

The problem resolves the species of its groups once, when it is initialized. If
the materials change afterwards, for example by reloading cross sections in
place, the solvers and :py:meth:`ComputeBalanceTable` resolve the species again
and raise an error (on every rank) when the resolved map differs from the one
the problem fixed, or when the materials no longer resolve to a map; in the
second case the error reports the problem found in the materials. Re-initialize
the problem, for example by calling :py:meth:`SetXSMap` again. A reload that
leaves the resolved map unchanged passes this check, unless it leaves a
material without particle types with fission data outside the neutron groups or
a zeroth-moment transfer between groups of different species, which a new
problem refuses too. The check covers only the species (see "Particle Types and
Coupled Neutron-Photon Data" in :doc:`materials_xs`).

With ``compute_balance`` set, the log is printed at the end of :meth:`Execute`
(and after each step of a transient). It shows the total block as before,
followed by one block for each species of a typed problem.

Worked example
~~~~~~~~~~~~~~

Take two groups on a reflecting slab of 10 cm, 10 cells, with a unit source
in the neutron group. The neutron group (``neutron``) has total cross section
1.0, self-scatter 0.5, and absorption 0.5. The photon group (``photon``) has
total cross section 0.1, self-scatter 0.02, and absorption 0.08. The
neutron-to-photon transfer is 0.3. The scalar fluxes are 2.0 and 7.5. A
forward solve gives the following rates, per unit cross-section area:

.. list-table::
   :header-rows: 1

   * - Table
     - absorption
     - production
     - transfer
     - balance
   * - neutron
     - 10.0
     - 10.0
     - 0.0
     - 0.0
   * - photon
     - 6.0
     - 0.0
     - 6.0
     - 0.0
   * - total
     - 10.0
     - 10.0
     - (none)
     - 0.0

The photons have no source of their own (production 0.0): their gain of 6.0
is the transfer from the neutron group, which equals their absorption. The total
absorption is :math:`10.0 + 6.0 - 6.0 = 10.0`, equal to the production, so
the total balances without counting the photons twice. In the adjoint solve of
the same data with a unit adjoint source in the photon group, the neutron table
reads absorption 37.5, production 0.0, and transfer 37.5, the photon table
absorption 10.0, production 10.0, and transfer 0.0, and the total absorption
is :math:`37.5 + 10.0 - 37.5 = 10.0`.

Balance Reporting
-----------------

:py:meth:`TransientSolver.ComputeBalanceTable` returns a global timestep balance
summary that includes:

* absorption, production, inflow, and outflow rates
* transfer to omitted energy groups when a material includes more groups
  than the problem transports
* initial and final inventory
* predicted and actual inventory change
* inventory residual

The rates are evaluated at :math:`t^n + \theta\Delta t`, where the theta scheme
satisfies the discrete balance exactly, so the inventory residual is at the level
of the iterative tolerances for any ``theta``. For BDF2 the rates are evaluated
at the end of the step, and the predicted inventory change includes the change
carried over from the previous step (see :doc:`../theory/time_discretization`).
The inventory residual is again at the level of the iterative tolerances. This is often the most direct way
to check that a transient step is behaving sensibly. Pass
``compute_balance=True`` to print this table after every timestep, as the
steady-state and k-eigenvalue solvers print theirs after :meth:`Execute`.

In a typed problem (see `Typed problems`_ above) each species' table in the
``species`` dictionary also holds the five inventory entries, summed over the
species' own groups: ``initial_inventory``, ``final_inventory``,
``predicted_inventory_change``, ``actual_inventory_change``, and
``inventory_residual``. The predicted change of a species is, for the theta
scheme, the timestep multiplied by its ``balance``, which includes its
``cross_species_transfer_rate``; for BDF2 it is :math:`\theta_n \Delta t\,`
times its ``balance`` :math:`+ w (N_s^n - N_s^{n-1})`, with :math:`N_s` the
inventory of the species' own groups; the actual change is ``final_inventory -
initial_inventory``, and the residual is the actual minus the predicted change.
Under BDF2 each species table carries the history term from its own groups'
inventory, as the total does, so the species entries sum to the total. The theta
scheme balances each group, and the same-species absorption together with the
cross-species transfer makes the balance of each species exact in the same way,
so every species closes at the level of the iterative tolerances, as the total
does. The logged species blocks list the same entries. A problem without
particle types reports only the total.

.. note::

   When a transient result looks suspicious, the balance table is often the
   fastest sanity check because it summarizes whether the step is behaving like
   a physically consistent inventory update.

Power Iteration k-Eigen Solver
==============================

:py:class:`pyopensn.solver.PowerIterationKEigenSolver` solves the k-eigenvalue
problem with outer power iteration.

Use it when:

* you need a standard k-eigenvalue solve, and
* the usual power-iteration convergence behavior is acceptable

Constructor
-----------

The constructor takes:

* ``problem``: an existing
  :py:class:`pyopensn.solver.DiscreteOrdinatesProblem` or
  :py:class:`pyopensn.solver.DiscreteOrdinatesCurvilinearProblem`
* ``max_iters``: maximum power iterations
* ``k_tol``: tolerance on the estimated relative error of ``k_eff``: the
  relative change of ``k_eff`` between power iterations divided by
  :math:`1-\rho`, with :math:`\rho` the estimated convergence rate; values
  below ``1.0e-12`` are treated as ``1.0e-12``
* ``fission_source_tol``: tolerance on the estimated error of the fission-source
  shape (default ``1.0e-6``, ``0`` disables the test): the root-mean-square
  relative change of the cell fission sources, normalized by the total fission
  production, divided by :math:`1-\rho`. Every fissionable cell counts in the
  mean, but a cell whose previous source is not positive adds no change, so a
  cell that has just started to produce is not tested in that iteration
* ``flux_tol``: tolerance on the estimated error of the flux with CMFD
  acceleration (default ``1.0e-6``, ``0`` disables the test): the relative L2
  change of all flux moments, normalized by the total fission production,
  divided by :math:`1-\rho` (see :doc:`cmfd_acceleration`)
* ``reset_phi0``: whether to reset scalar fluxes to 1.0 before solving
* ``max_ags_iterations``, ``ags_tolerance``, ``ags_convergence_check`` and
  ``ags_groupset_order``: the across-groupset (AGS) controls, used only with
  more than one groupset. ``max_ags_iterations`` defaults to ``1`` per power
  iteration (see :doc:`iterative_methods`)

The problem must be in steady-state mode and have no external sources: no
volumetric or point sources, no external source moments
(``options={'use_source_moments': True}``), and no isotropic (nonzero) or
arbitrary boundary conditions. External sources make the problem a fixed-source problem, whose
solution is not an eigenvector. ``Initialize`` and ``Execute`` raise
``ValueError`` otherwise. To run a k-eigenvalue and a fixed-source calculation
on the same problem, clear the sources for the eigenvalue solve, for example
``problem.SetVolumetricSources(clear_volumetric_sources=True)``. The same
requirements apply to :py:class:`pyopensn.solver.NonLinearKEigenSolver`.

GPU support
-----------

This solver can run with GPU acceleration when the associated
:py:class:`pyopensn.solver.DiscreteOrdinatesProblem` is configured for GPU
sweeps. The same problem-side restrictions apply as for steady-state source
solves: GPU use requires ``use_gpus=True`` on a supported non-curvilinear
problem. Both ``sweep_type="AAH"`` and ``sweep_type="CBC"`` support GPU
acceleration.

Example:

.. code-block:: python

   solver = PowerIterationKEigenSolver(
       problem=phys,
       max_iters=500,
       k_tol=1.0e-8,
   )
   solver.Initialize()
   solver.Execute()
   print(solver.GetEigenvalue())

How It Operates
---------------

At a high level, the solver:

1. optionally resets the starting scalar flux
2. forms the fission source from the current iterate
3. solves the transport problem with the problem's AGS/groupset iteration
4. updates ``k_eff``
5. repeats until the relative eigenvalue change is below
   :math:`(1-\rho)\,` ``k_tol`` in two consecutive iterations, the
   fission-source change is below :math:`(1-\rho)\,` ``fission_source_tol``
   unless ``fission_source_tol`` is ``0``, and the acceleration method, if any,
   allows convergence, or until ``max_iters`` is reached. CMFD requires the last
   three corrections to have been all applied or all skipped. With CMFD the
   relative L2 change of the production-normalized flux moments must also be
   below :math:`(1-\rho)\,` ``flux_tol`` unless ``flux_tol`` is ``0``. A
   change below the round-off level :math:`100\epsilon`, about ``2.2e-14``, also passes its test. The
   convergence rate :math:`\rho` is estimated from the change of the
   production-normalized flux between iterations. A single small change also
   occurs where an accelerated eigenvalue sequence overshoots and turns around,
   so one is not taken as convergence. The eigenvalue can settle while the
   fission source still changes, which the fission-source test detects. That
   test sees only the fission production of fissionable cells, so it does not
   detect a change of the flux in cells that do not fission
6. checks a converged solution (see :ref:`keigen-solution-checks`)
7. in adjoint mode, reorients the solution: each direction's angular flux is
   swapped with that of its opposite direction and each flux moment of degree
   :math:`\ell` is multiplied by :math:`(-1)^\ell` (see :doc:`../theory/adjoint`). This happens after the final restart dump, so
   restart data holds the unreoriented iterate.

This solver uses the groupset inner solver configured on the problem and its
own AGS settings.

.. note::

   Power iteration is usually the first k-eigen method to try because it uses
   the same problem configuration style as steady-state source solves and is
   easy to reason about.

.. note::

   If a power-iteration run converges too slowly, first look at the transport
   iteration quality on the problem and the quality of the starting state before
   reaching for a different eigen solver.

.. note::

   In many workflows, power iteration is also used as the "reference" eigen
   solve because its iteration history is easy to interpret and compare against
   other methods.

Balance reporting with :py:meth:`ComputeBalanceTable` uses
``1 / k_eff`` scaling on the production term.

.. _keigen-flux-normalization:

Flux normalization
------------------

A k-eigenvalue solve determines the flux only up to a constant factor, and
OpenSn does not normalize it to a physical level. The scale left in the problem
depends on the solver, the acceleration method, and the starting flux: power
iteration keeps the scale implied by its initial guess, while the nonlinear
solver and SMM normalize the fission production to the eigenvalue. Ratios,
shapes, ``k_eff``, and the relative balance are unaffected, but absolute
quantities computed afterward are not comparable between solvers. This includes
power, reaction rates, leakage, balance-table rates, postprocessor values, and
flux moments written to files.

Normalize these quantities explicitly. ``power_normalization_target`` in
:py:meth:`pyopensn.solver.LBSProblem.CreateFieldFunction` scales only the field
function that call returns; it does not change the problem's flux or any other
output. To normalize other quantities, obtain the factor from
:py:meth:`pyopensn.solver.LBSProblem.ComputeFieldFunctionPowerScaleFactor` and
multiply each output you want normalized by it.

.. _keigen-solution-checks:

Checks of a k-Eigenvalue Solution
---------------------------------

A solve that meets its convergence criteria is checked before it is reported as
converged:

* **Fundamental mode.** The fundamental mode is the only one whose fission
  source has one sign everywhere. If more than 0.1% of the fission production
  has the opposite sign of the rest, the solution is a higher mode, or a
  fundamental mode whose discretization does not preserve positivity, as
  discontinuous elements in optically thick cells do. The solve is then
  reported as not converged. Power iteration without acceleration from a
  fission source of one sign, such as the flat start, is not checked. With a
  discretization that preserves positivity it cannot converge to a higher
  mode: it is linear, and the start has a component along the fundamental
  mode that grows relative to every other mode. Discontinuous elements in
  optically thick cells do not preserve positivity, so for them this is not a
  proof, but the check would report their fundamental mode as a higher mode,
  so it is not run for them either. An accelerated power iteration and the nonlinear
  solver are checked, because their coarse or Newton solves are nonlinear and
  no such argument holds for them. So is a power iteration that starts from a
  fission source of both signs.

  The check is a diagnostic, not a proof. A higher mode is orthogonal to the
  positive fundamental adjoint, so each sign carries at least
  :math:`w_{min} / (w_{min} + w_{max})` of its fission production, with
  :math:`w` the importance of fission neutrons born in a cell. The 0.1%
  threshold therefore detects every higher mode whose importance varies by
  less than a factor of 999 over the fissile cells, and misses higher modes
  with larger variation, which loosely coupled cores can have. The threshold
  itself is a choice: discontinuous elements in optically thick cells give a
  correct fundamental mode a negative part that grows with the cell thickness,
  so no threshold separates both cases. When a solve is reported as not
  converged for this reason, decide which case applies. Refine the optically
  thick cells, or compare ``k_eff`` with an unaccelerated power iteration from
  the flat start, which converges to the fundamental mode but may need many
  more iterations.
* **Fixed point of the power iteration.** When an accelerated power iteration
  meets its criteria, one power iteration without acceleration must change
  ``k_eff`` and the fission source by at most twice ``k_tol`` and
  ``fission_source_tol``. The limits are never below round-off, about
  :math:`2 \times 10^{-14}`, and the ``k_eff`` limit is at least
  :math:`2 \times 10^{-12}`. With ``fission_source_tol=0`` the fission source
  is not compared. With CMFD the relative L2 flux change must also be within
  twice ``flux_tol`` or round-off, unless ``flux_tol`` is ``0``. The limits use the configured tolerances even after
  a failed check has tightened those of the accelerated iteration. A larger change shows that the accelerated iterate is
  not a fixed point of the power iteration to the tolerances. The criteria of an
  accelerated iteration can pass before it gets there, for example when its
  ``k_eff`` comes from the acceleration and stops changing first. After a larger
  change the iteration continues from the updated iterate, with its tolerances
  divided by the ratio of the change to its limit. If a check fails while those
  tolerances are already at round-off, the accelerated iteration converges to a
  state that is not a fixed point of the power iteration, and it stops without
  convergence. SMM does this: it returns the eigenvalue of its low-order
  problem, which differs from the transport eigenvalue by the error of the
  low-order discretization. Each check is a power iteration without
  acceleration, with as many sweeps as an accelerated update, and it counts as a
  power iteration. If it passes, the accelerated solution is the result,
  unchanged.

  The check is a fixed-point test on ``k_eff`` and the fission source, not a
  bound on the error in either direction. A change of ``k_eff`` can come from a
  fission-source shape error while ``k_eff`` itself is exact. And one power
  iteration reduces a slowly converging error component only slightly: at a
  dominance ratio :math:`\rho` near one, a fission-source shape error ``e``
  changes by only about :math:`(1-\rho)\,e`. A shape error far above the
  tolerance can therefore pass. Establish the accuracy of a solution of such a
  problem against an analytic, manufactured, or independently computed
  reference.

A failed check warns and leaves
:py:meth:`pyopensn.solver.PowerIterationKEigenSolver.IsConverged` (or
:py:meth:`pyopensn.solver.NonLinearKEigenSolver.IsConverged`) False.

Power iteration also reports its estimated convergence rate :math:`\rho`, which
:py:meth:`pyopensn.solver.PowerIterationKEigenSolver.GetConvergenceRate`
returns, and the estimated errors of ``k_eff`` and of the fission source, the
last changes divided by :math:`1-\rho`. Without acceleration, and with inner
solves that converge in every power iteration, :math:`\rho` estimates the
dominance ratio :math:`k_2/k_1`. With fewer inner iterations it also includes
the convergence of the scattering source, and with acceleration it is the rate
of the accelerated iteration. A dominance ratio close to one means a problem
whose fission source converges slowly and whose second mode is close to the
fundamental.

Nonlinear k-Eigen Solver
========================

:py:class:`pyopensn.solver.NonLinearKEigenSolver` solves the k-eigenvalue
problem with a nonlinear solve strategy rather than outer power iteration.

Use it when:

* you want a nonlinear k-eigen solve,
* you need its convergence behavior, or
* you want a small number of initial power iterations before entering the
  nonlinear solve

Constructor
-----------

The constructor takes:

* ``problem``: an existing :py:class:`pyopensn.solver.DiscreteOrdinatesProblem`
  or :py:class:`pyopensn.solver.DiscreteOrdinatesCurvilinearProblem`
* nonlinear tolerances:
  ``nl_abs_tol``, ``nl_rel_tol``, ``nl_sol_tol``, ``nl_max_its``
* linear tolerances:
  ``l_abs_tol``, ``l_rel_tol``, ``l_div_tol``, ``l_max_its``
* GMRES controls:
  ``l_gmres_restart_intvl``, ``l_gmres_breakdown_tol``
* ``reset_phi0``
* ``num_initial_power_iterations``
* ``max_ags_iterations``, ``ags_tolerance``, ``ags_convergence_check`` and
  ``ags_groupset_order``: the across-groupset (AGS) controls, used only with
  more than one groupset. ``max_ags_iterations`` defaults to ``100`` per initial
  power iteration (see :doc:`iterative_methods`)

GPU support
-----------

This solver does not currently provide a supported GPU execution path.

Example:

.. code-block:: python

   solver = NonLinearKEigenSolver(
       problem=phys,
       nl_abs_tol=1.0e-8,
       nl_max_its=50,
       l_abs_tol=1.0e-8,
       l_max_its=50,
       num_initial_power_iterations=3,
   )
   solver.Initialize()
   solver.Execute()
   print(solver.GetEigenvalue())

As with power iteration, the flux scale is arbitrary; see
:ref:`keigen-flux-normalization`.

Newton's method converges to an eigenpair near its starting flux, which need
not be the fundamental mode. A converged solve is checked for a higher mode as
described in :ref:`keigen-solution-checks`.

.. _nlke-restart-options:

Restart options
---------------

:py:class:`pyopensn.solver.NonLinearKEigenSolver` reads ``read_restart_path``
during ``Initialize()``. The next ``Execute()`` starts from the saved flux and
eigenvalue instead of a flat flux, even with ``reset_phi0=True``. The saved
eigenvalue must be finite and positive. A reset of the problem's flux before
that ``Execute()``, such as a mode change with ``SetAdjoint``, discards the
restart, and ``reset_phi0`` applies again. With
``restart_writes_enabled=True``, it writes a restart when the nonlinear solve
ends. It writes no timed restarts during the solve. The restart data match
those of :py:class:`pyopensn.solver.PowerIterationKEigenSolver`, so either
solver can resume from a restart written by the other.

Groupsets and DSA
-----------------

``NonLinearKEigenSolver`` supports one or more groupsets. When multiple
groupsets are present, the nonlinear residual operates over the full set of
groupsets and the groupset-to-groupset coupling is part of the nonlinear solve.

WGDSA and TGDSA preconditioning are currently supported only for single-groupset
nonlinear k-eigen solves. A nonlinear k-eigen solve with multiple groupsets must
run without groupset WGDSA/TGDSA enabled.

Important distinction:

* this solver does **not** use the groupset ``inner_linear_method`` setting for
  its internal nonlinear linearizations
* instead, it uses its own solver-level nonlinear and linear tolerance
  parameters
* the Python API exposes GMRES-specific controls for those internal linear
  solves, but does not expose an alternative internal linear method choice

.. note::

   This distinction is easy to miss. If a nonlinear k-eigen run needs tuning,
   look first at the ``nl_*`` and ``l_*`` options on
   :py:class:`pyopensn.solver.NonLinearKEigenSolver`, not at the groupset inner
   solver method.

Statuses and errors
-------------------

Like the other PETSc-backed transport solvers, this solver reports PETSc
convergence reasons through its final status and log output. Iteration limits,
function-evaluation limits, and failed PETSc convergence reasons are reported as
solver statuses rather than exceptions. :py:meth:`IsConverged` returns whether
the nonlinear solve of the last :py:meth:`Execute` converged, and
:py:meth:`GetNumSweeps` returns the cumulative number of sweeps, including those
of the initial power iterations.

Invalid numerical states that are not valid solver iterates, such as
non-positive or non-finite fission production in the initial or final state, are
treated as errors. Invalid states encountered inside the SNES residual are
reported to PETSc as function-domain errors so the PETSc line search can
backtrack or terminate with the appropriate SNES reason.

.. warning::

   The nonlinear solver's internal GMRES controls have the same memory tradeoff
   as groupset GMRES. Larger ``l_gmres_restart_intvl`` values retain more Krylov
   vectors and can materially increase memory usage on large problems.

.. note::

   A practical way to choose between the two k-eigen solvers is to start with
   power iteration unless you already know you need the nonlinear method's
   behavior or controls. That keeps the initial setup simpler.

As with power iteration, :py:meth:`ComputeBalanceTable` uses
``1 / k_eff`` scaling on the production term.

In adjoint mode, the solution is reoriented after the nonlinear solve: each
direction's angular flux is swapped with that of its opposite direction and each
flux moment of degree :math:`\ell` is multiplied by :math:`(-1)^\ell` (see :doc:`../theory/adjoint`).

Initialization Order and Common Patterns
========================================

A few patterns are worth making explicit.

Steady-state source solve:

.. code-block:: python

   phys = DiscreteOrdinatesProblem(...)
   solver = SteadyStateSourceSolver(problem=phys)
   solver.Initialize()
   solver.Execute()

Steady-state k-eigen solve:

.. code-block:: python

   phys = DiscreteOrdinatesProblem(...)
   solver = PowerIterationKEigenSolver(problem=phys)
   solver.Initialize()
   solver.Execute()

Steady-state to transient handoff:

.. code-block:: python

   phys = DiscreteOrdinatesProblem(...)

   ss = SteadyStateSourceSolver(problem=phys)
   ss.Initialize()
   ss.Execute()

   phys.SetTimeDependentMode()

   tr = TransientSolver(problem=phys, dt=1.0e-3, initial_state="existing")
   tr.Initialize()
   tr.Execute()

Manual transient loop:

.. code-block:: python

   phys.SetTimeDependentMode()
   tr = TransientSolver(problem=phys, dt=1.0e-3)
   tr.Initialize()

   while phys.GetTime() < 0.1:
       tr.Advance()

.. note::

   The most common initialization mistake is trying to use a solver against a
   problem that is in the wrong mode. Steady-state and k-eigen solvers require a
   steady-state problem; the transient solver requires a time-dependent problem.

.. note::

   The second most common mistake is forgetting that ``Initialize()`` is part of
   the contract. In OpenSn, initialization is not just a formality; it sets up
   solver state, restart behavior, and mode-dependent internals before the first
   solve step.

Field Functions and Solver Output
=================================

Problem objects, not solver objects, own the field-function accessors.

Common post-solve access patterns are:

* :py:meth:`pyopensn.solver.LBSProblem.GetScalarFluxFieldFunction`
* :py:meth:`pyopensn.solver.LBSProblem.CreateFieldFunction`
* :py:meth:`pyopensn.solver.DiscreteOrdinatesProblem.GetAngularFieldFunctionList`

For transient problems:

* if you are using :py:meth:`Execute`, query or export field functions in a
  post-advance callback
* if you are using a manual Python loop, query or export them after each call to
  :py:meth:`Advance`
* if you reuse field-function objects across solves or timesteps, call
  ``Update()`` before exporting or interpolating them

.. note::

   This is another reason to keep the distinction between problem and solver
   clear: the solver advances the state, but the problem is where you inspect
   the resulting transport fields.

.. note::

   In the API, these field functions are part of the problem-side output
   interface. That makes them easy to use from any solver, but it also means
   the decision to store certain outputs, such as angular flux, is made in the
   problem configuration.
