=================
Iterative Methods
=================

Overview
========

OpenSn’s linear Boltzmann solver uses several levels of iteration. The most
important distinction for users is that not all iteration controls live in the
same place.

There are three levels to keep in mind:

1. inner groupset solves
2. across-groupset iterations
3. solver-specific outer iterations, such as k-eigenvalue iterations

In an OpenSn input, the inner groupset solver is selected in each groupset block,
while across-groupset controls are parameters of the solver.

Example:

.. code-block:: python

   phys = DiscreteOrdinatesProblem(
       mesh=grid,
       num_groups=20,
       groupsets=[
           {
               "groups_from_to": (0, 9),
               "angular_quadrature": quad,
               "inner_linear_method": "petsc_gmres",
               "l_abs_tol": 1.0e-6,
               "l_max_its": 200,
               "gmres_restart_interval": 30,
           },
           {
               "groups_from_to": (10, 19),
               "angular_quadrature": quad,
               "inner_linear_method": "petsc_gmres",
               "l_abs_tol": 1.0e-6,
               "l_max_its": 200,
               "gmres_restart_interval": 30,
           },
       ],
       xs_map=[{"block_ids": [0], "xs": xs}],
   )
   solver = SteadyStateSourceSolver(
       problem=phys,
       max_ags_iterations=100,
       ags_tolerance=1.0e-6,
       ags_convergence_check="residual",
   )

For most users, the practical questions are:

- which inner solver should be used in each groupset?
- should DSA be enabled?
- does the problem need multiple groupsets and AGS control?
- is the top-level solver a steady-state solve, a transient solve, a power
  iteration k-eigen solve, or a nonlinear k-eigen solve?


Where the Iteration Controls Live
=================================

Groupset controls
-----------------

These are specified inside each entry of ``groupsets=[...]``:

- ``inner_linear_method``
- ``l_abs_tol``
- ``l_max_its``
- ``gmres_restart_interval``
- ``allow_cycles``
- ``apply_wgdsa``
- ``wgdsa_l_abs_tol``
- ``wgdsa_l_max_its``
- ``wgdsa_verbose``
- ``wgdsa_petsc_options``
- ``wgdsa_solver_policy``
- ``wgdsa_direct_solve_threshold``
- ``wgdsa_boundary_closure``
- ``wgdsa_h_perp_convention``
- ``apply_tgdsa``
- ``tgdsa_l_abs_tol``
- ``tgdsa_l_max_its``
- ``tgdsa_verbose``
- ``tgdsa_petsc_options``
- ``tgdsa_solver_policy``
- ``tgdsa_direct_solve_threshold``
- ``tgdsa_boundary_closure``
- ``tgdsa_h_perp_convention``

These settings control the solve performed within a single groupset.

Problem-level controls
----------------------

These are specified in the problem ``options`` block:

- ``verbose_inner_iterations`` controls inner solver details, including WGS and AGS iterations.
- ``verbose_outer_iterations`` controls outer solver progress, including PI/NLKE iterations and
  transient step summaries.

These settings control how much iteration information is printed.

Solver-level controls
---------------------

Every transport solver (:py:class:`pyopensn.solver.SteadyStateSourceSolver`,
:py:class:`pyopensn.solver.TransientSolver`,
:py:class:`pyopensn.solver.PowerIterationKEigenSolver` and
:py:class:`pyopensn.solver.NonLinearKEigenSolver`) takes the across-groupset
(AGS) controls:

- ``max_ags_iterations``
- ``ags_tolerance``
- ``ags_convergence_check``
- ``ags_groupset_order``

They control how the solver coordinates multiple groupsets, and they apply only
while that solver executes. Two solvers of the same problem can use different
values. ``max_ags_iterations`` defaults to ``100`` for the steady-state and
transient solvers and for the initial power iterations of the nonlinear solver.
It defaults to ``1`` per power iteration for the power iteration solver. With a
single groupset these controls have no effect, except in a CSDA problem with
positron annihilation, whose annihilation source AGS iterates (see :doc:`csda`).

They are solver parameters, not problem options. A problem rejects them in its
``options``.

A within-groupset solve that stops at its own iteration limit is treated as an
inexact inner solve: the across-groupset iteration continues until
``ags_tolerance`` is met or ``max_ags_iterations`` is reached. The steady-state
and transient solvers print a warning when their transport solve ends without
converging (the across-groupset iteration with several groupsets, otherwise the
within-groupset solve).

Some solvers add their own iteration settings.

For :py:class:`pyopensn.solver.PowerIterationKEigenSolver`:

- ``max_iters``
- ``k_tol``
- ``fission_source_tol``
- ``flux_tol`` (CMFD only)
- ``reset_phi0``

For :py:class:`pyopensn.solver.NonLinearKEigenSolver`:

- ``nl_abs_tol``
- ``nl_rel_tol``
- ``nl_sol_tol``
- ``nl_max_its``
- ``l_abs_tol``
- ``l_rel_tol``
- ``l_div_tol``
- ``l_max_its``
- ``l_gmres_restart_intvl``
- ``l_gmres_breakdown_tol``
- ``reset_phi0``
- ``num_initial_power_iterations``

Inner Groupset Methods
======================

The available groupset inner methods are:

- ``"classic_richardson"``
- ``"petsc_richardson"``
- ``"petsc_gmres"``
- ``"petsc_fgmres"``
- ``"petsc_bicgstab"``

These are selected with ``inner_linear_method`` in each groupset.

Example:

.. code-block:: python

   groupset = {
       "groups_from_to": (0, 9),
       "angular_quadrature": quad,
       "inner_linear_method": "petsc_gmres",
       "l_abs_tol": 1.0e-6,
       "l_max_its": 300,
       "gmres_restart_interval": 50,
   }

What these methods are solving
------------------------------

For a discrete ordinates groupset, the inner iteration repeatedly applies the
inverse transport sweep operator and updates the groupset flux moments until the
chosen convergence criterion is met.

The main difference between the available methods is how that fixed-point or
linear solve is managed:

- ``classic_richardson`` performs an explicit source iteration loop in OpenSn
  code
- the ``petsc_*`` methods use PETSc Krylov solvers wrapped around the sweep
  operator

As a practical rule, PETSc methods are usually the better starting point for
difficult problems. ``classic_richardson`` is simple and useful, but it is
generally the least robust option on strongly scattering or otherwise difficult
systems unless acceleration is also enabled.

``classic_richardson``
----------------------

This is OpenSn’s explicit source-iteration style method. On each iteration it:

- rebuilds the groupset source from the current iterate
- applies the inverse transport sweep
- optionally applies WGDSA and TGDSA corrections
- checks convergence using pointwise changes in ``phi`` and delayed angular flux

Why use it:

- simple algorithmic behavior
- useful for debugging and method studies
- pairs naturally with DSA for source-iteration style solves
- by far the least memory-intensive of the groupset inner solver methods

Why not use it by default:

- usually slower and less robust than Krylov methods on harder problems
- convergence can deteriorate badly for optically thick or highly scattering
  cases without acceleration
- in fixed-source and time-dependent solves, fission within the groupset is
  lagged by one iteration like scattering. WGDSA and TGDSA do not correct it, so
  a problem with a multiplication factor close to one converges at about that
  factor per iteration. The Krylov methods converge fission with the rest of the
  groupset operator.

Example:

.. code-block:: python

   {
       "groups_from_to": (0, 0),
       "angular_quadrature": quad,
       "inner_linear_method": "classic_richardson",
       "l_abs_tol": 1.0e-8,
       "l_max_its": 200,
   }

``petsc_richardson``
--------------------

This uses PETSc’s Richardson iteration around the transport operator.

Why use it:

- useful when a simple stationary iteration is desired but with PETSc-managed
  setup and convergence handling

A special case worth knowing:

- **if ``inner_linear_method="petsc_richardson"`` and ``l_max_its=1``, the code
  effectively performs a single sweep-style update**

For most problems, this is not the first PETSc method to try. GMRES is usually
the stronger default.

``petsc_gmres``
---------------

This uses PETSc GMRES around the transport operator.

For most steady-state transport problems, this is the best general-purpose
starting choice.

Why use it:

- usually the most robust of the groupset solver methods
- often the best choice for difficult scattering-dominated problems
- works with DSA preconditioning

Relevant control:

- ``gmres_restart_interval`` controls how many Krylov vectors GMRES keeps
  before it restarts

.. warning::

   GMRES can incur substantial memory usage because it stores restart vectors.
   Increasing ``gmres_restart_interval`` increases the Krylov storage footprint,
   so use larger values only when the convergence benefit justifies the extra
   memory.

Example:

.. code-block:: python

   {
       "groups_from_to": (0, 19),
       "angular_quadrature": quad,
       "inner_linear_method": "petsc_gmres",
       "l_abs_tol": 1.0e-6,
       "l_max_its": 300,
       "gmres_restart_interval": 30,
   }

``petsc_fgmres``
----------------

This uses PETSc flexible GMRES (FGMRES) around the transport operator, with
the preconditioner applied on the right.

Why use it:

- with ``apply_wgdsa`` or ``apply_tgdsa`` when the DSA diffusion system is
  solved iteratively. The iterative solve stops at the relative tolerance
  ``wgdsa_l_abs_tol``/``tgdsa_l_abs_tol``, so the DSA preconditioner differs
  slightly between applications. Standard GMRES assumes a fixed preconditioner
  and can then report convergence while the transport solution is still in
  error. Flexible GMRES remains exact. With standard GMRES, the transport error
  follows the DSA tolerance once that tolerance is looser than ``l_abs_tol``.
  A groupset that uses ``petsc_gmres`` or ``petsc_bicgstab`` with such a DSA
  tolerance prints a warning suggesting ``petsc_fgmres``. The warning compares
  only the tolerances. A direct diffusion solve, which the default ``"auto"``
  policy chooses for small systems on one MPI process, is the same in every
  application, and standard GMRES is then exact. Setting ``wgdsa_l_abs_tol`` and
  ``tgdsa_l_abs_tol`` no larger than ``l_abs_tol`` also avoids the error, at the
  cost of tighter diffusion solves.

It uses ``gmres_restart_interval`` like GMRES and stores about twice as many
restart vectors. Its residual test uses the unpreconditioned residual scaled by
the right-hand-side norm. Without a DSA preconditioner it behaves like
``petsc_gmres``.

``petsc_bicgstab``
------------------

This uses PETSc BiCGStab around the transport operator.

Why use it:

- as an alternative to GMRES when memory or restart behavior is undesirable
- as a solver-choice experiment for problems where GMRES is not ideal

In most common workflows, GMRES is still the more typical choice.


Convergence Controls
====================

Groupset tolerance and iteration count
--------------------------------------

Each groupset has:

- ``l_abs_tol``: default ``1.0e-6``
- ``l_max_its``: default ``200``

These control the inner solve stopping behavior.

For PETSc-based groupset methods, the residual printed in the log is the scaled
residual used by OpenSn’s custom convergence test for WGS solves.

For ``classic_richardson``, the convergence test is based on pointwise changes
in the solution, together with a spectral-radius estimate, which the log prints
as ``rho_est`` (see `The convergence-rate estimate rho_est`_). The change must
be below :math:`1-\rho` times ``l_abs_tol``. A solve that follows an earlier
solve of the same groupset, in a later AGS pass, power iteration or time step,
tests its first change at the latest rate that an earlier solve measured from
a change above round-off, since one change alone does not measure the rate.
The change of each flux moment is measured relative to the scalar flux at the same node and group,
or to the moment itself when it is larger. The angular fluxes lagged at opposing
reflecting boundaries and broken sweep cycles must also change by less than
``l_abs_tol``, each measured relative to the scalar flux where the sweep reads
it, or to the lagged value itself when it is larger.

The test is relative at every node, so it also covers values close to zero, such
as the small negative fluxes that the spatial discretization produces in
optically thick cells. Such a value can change sign between iterations while the
downscatter source is still reaching the lower groups of the groupset. The
printed change is then close to 2 and the rate estimate close to 1, although the
rest of the flux has nearly converged. The change falls once the source has
reached every group. These values must meet the same relative tolerance as the
rest of the flux, so they can add a few iterations.

``l_abs_tol``
^^^^^^^^^^^^^

This is the main convergence tolerance for the groupset inner solve.

What it tests:

- for PETSc-based groupset methods, it tests the scaled WGS residual used by
  the OpenSn convergence check
- for ``classic_richardson``, it is the stopping tolerance for the pointwise
  flux-change test used by the Richardson iteration machinery

Reasonable values:

- ``1.0e-6`` is a good default for most production runs
- ``1.0e-4`` to ``1.0e-5`` is often acceptable for setup, debugging, or quick
  parameter studies
- ``1.0e-7`` to ``1.0e-8`` is reasonable when eigenvalues, localized
  responses, or balance quantities need tighter transport convergence

If the solve repeatedly reaches the outer iterations while the inner residual is
still large, the inner tolerance is probably too loose for that problem.

``l_max_its``
^^^^^^^^^^^^^

This is the hard cap on the number of groupset inner iterations.

What it tests:

- nothing by itself; it is a safeguard that stops the inner solve if the chosen
  convergence test is not met in time

Reasonable values:

- ``200`` is a good default
- ``100`` to ``300`` is a normal range for most problems
- higher values can be justified for very difficult scattering-dominated
  problems, but routinely hitting the cap usually means the method, groupset
  structure, or acceleration setup needs attention

For ``AAH``, SMM and SCDSA k-eigenvalue acceleration reject ``l_max_its=1``.
For ``CBC``, the restriction applies when the global count of delayed angular
degrees of freedom is nonzero. This includes both local and remote cycle cuts
and lagged reflecting boundaries. A rank with no delayed fluxes must use the
same setting as the other ranks.

What tolerance to choose
------------------------

As a practical rule:

- use looser tolerances while setting up and debugging a model
- tighten tolerances when k-eigenvalues, localized responses, or balance
  quantities need to be resolved accurately
- if outer iterations are still moving substantially, over-solving the inner
  iterations may not be the best use of work

This is especially important in multi-groupset and eigenvalue problems, where
the inner solve is only one part of the total iteration process.

GMRES restart interval
----------------------

``gmres_restart_interval`` applies to both ``petsc_gmres`` and ``petsc_fgmres``.

Smaller restart values use less Krylov storage but may slow or degrade
convergence. Larger restart values can improve robustness but cost more memory
and work per restart cycle.

What it tests:

- it does not change the convergence test directly
- it controls how many GMRES Krylov vectors are retained before restart

Reasonable values:

- ``30`` is a good default
- ``20`` to ``50`` is a reasonable first range
- larger values such as ``60`` to ``100`` can help difficult problems if the
  extra memory is acceptable

.. note::

   On large production cases, the memory cost of GMRES restart vectors can be a
   practical limiter. If memory grows too much, reduce
   ``gmres_restart_interval`` first before assuming the only fix is more
   hardware.

``allow_cycles``
----------------

``allow_cycles`` controls whether sweep cycles are allowed in the groupset.

For most users, this is not the first iterative-method parameter to tune, but it
is part of the groupset solve setup and can matter on meshes whose sweep
dependencies contain cycles.
See :doc:`groupsets` for CBC cycle checks. AAH and CBC also lag the incoming
angular flux on one boundary of each opposing reflecting pair regardless of
``allow_cycles``. The iterative solver updates the delayed angular unknowns
and the flux moments together.
SCDSA and SMM k-eigenvalue acceleration need more than one sweep per
iteration because of these lagged angular fluxes. See ``l_max_its`` above.

Across-Groupset Iteration
=========================

When a problem has multiple groupsets, OpenSn may perform across-groupset
iterations, usually abbreviated AGS.

The relevant controls are parameters of the solver (see
`Solver-level controls`_):

- ``max_ags_iterations``
- ``ags_tolerance``
- ``ags_convergence_check``
- ``ags_groupset_order``

What AGS does
-------------

AGS coordinates repeated solves of the groupsets until the full multigroup
solution is consistent across groupset boundaries.

In OpenSn, AGS:

- executes each WGS solver in sequence, in the order set by ``ags_groupset_order``
- tests the residual of the coupled system that the groupset solves measure
  (the default), or the change of the full ``phi`` iterate between passes (see
  `ags_convergence_check`_)
- stops when the AGS tolerance is satisfied or the iteration limit is reached
- stops after the first pass when the cross sections make that pass exact (see
  `When one pass is exact`_), and otherwise logs why it iterates (see
  `Why the AGS iterates`_)

Why this matters:

- if the problem has only one groupset, AGS is irrelevant, except in a CSDA
  problem with positron annihilation, whose annihilation source AGS iterates
  (see :doc:`csda`)
- if the problem has multiple groupsets, AGS is part of the main solve
  algorithm, not just a logging detail
- in fixed-source and time-dependent solves with fission, fission that emits
  from one groupset into another is iterated by AGS at about the multiplication
  factor of the problem per pass, which can take hundreds of passes (see
  :doc:`groupsets`)

.. _iterative_ags_one_pass:

When one pass is exact
----------------------

Each groupset solve uses the latest flux of every other groupset. The
groupsets solved before it in the same pass give their new flux. The groupsets
solved after it give the flux of the previous pass, and only these sources are
out of date at the end of a pass. One pass over the groupsets therefore solves
the coupling between them exactly when no groupset receives a source from a
groupset solved after it.

Groupsets are coupled through:

- scattering, the transfer matrices of every Legendre moment, including
  reactions that produce secondary particles. In an adjoint problem the
  transfer matrices are transposed, so the coupling runs in the opposite
  direction in energy.
- fission, in fixed-source and time-dependent solves with fissionable
  materials, when fission emits from one groupset into another. A power
  iteration holds the fission source fixed during each transport solve, so
  there only scattering counts.
- continuous slowing down. A CSDA problem always iterates (see
  `Why the AGS iterates`_).

OpenSn checks the cross sections of every block before each transport solve.
Only transfers between the groups the problem simulates count, so a library
with more groups than the problem is checked on the simulated groups alone.
Every rank holds the same cross sections and reaches the same decision.

When one pass is exact, the AGS iteration stops after the first pass in which
every groupset solve converges. It does not test the change between passes,
since that would take a second pass that only continues the converged groupset
solves. The accuracy of the result is then that of the groupset solves, so set
``l_abs_tol`` for the accuracy you need. ``l_abs_tol`` bounds the residual
relative to the whole groupset, so where the flux or the importance is many
decades below its peak, the local error can be far larger than ``l_abs_tol``.
In an adjoint of a thick shield whose importance falls by ten decades,
``l_abs_tol = 1.0e-6`` left the importance in some cells far from the detector
wrong by more than a factor of 100, while ``1.0e-10`` agreed with a much
tighter solve to within a factor of 2 everywhere. Tighten ``l_abs_tol`` for deep-penetration
problems and compare with a tighter solve.

Common cases:

.. list-table::
   :header-rows: 1
   :widths: 40 25 35

   * - Problem and cross sections
     - Groupset order
     - AGS passes
   * - Forward, downscatter only
     - ``"ascending"`` or ``"auto"``
     - one
   * - Forward, upscatter confined to one groupset
     - ``"ascending"`` or ``"auto"``
     - one
   * - Forward, upscatter and downscatter across the same groupset boundary
     - any
     - iterates to ``ags_tolerance``
   * - Adjoint, downscatter only in the forward cross sections
     - ``"descending"`` or ``"auto"``
     - one
   * - Adjoint, upscatter confined to one groupset
     - ``"descending"`` or ``"auto"``
     - one
   * - Adjoint, scattering between groupsets
     - ``"ascending"``
     - iterates, at least one pass per groupset
   * - Fixed-source or time-dependent, fission across groupsets
     - any
     - iterates, slowly near criticality (see :doc:`groupsets`)
   * - CSDA
     - any
     - iterates

A groupset with upscatter among its own groups converges that upscatter in its
own solve, so upscatter confined to one groupset does not prevent one pass. The
power iteration k-eigen solver makes one AGS pass per power iteration by
default whether or not the pass is exact (see :ref:`iterative_power_iteration`).

``ags_groupset_order``
----------------------

Allowed values are:

- ``"ascending"`` (the default): groupset 0 first, from high to low energy
- ``"descending"``: the last groupset first, from low to high energy
- ``"auto"``: ascending in forward mode and descending in adjoint mode

The order decides which coupling one pass resolves. Scattering that lowers the
energy makes a forward groupset depend on the groupsets above it in energy, so
ascending order solves every source before it is needed. In adjoint mode the
transfer matrices are transposed. The importance of a groupset depends on the
groupsets below it in energy, the coupling runs the other way, and descending
order solves every source before it is needed. Ascending order in an adjoint
problem carries the importance up by one groupset per pass, so it needs at
least as many passes as there are groupsets, and the AGS iteration then runs
until ``ags_tolerance`` is met.

Use ``"auto"`` for adjoint problems with several groupsets, and for problems
that switch between forward and adjoint mode with ``SetAdjoint``: it follows
the mode. The default is ``"ascending"`` so that existing inputs solve in the
same order as before. ``"descending"`` is rarely useful in forward mode.

.. code-block:: python

   problem = DiscreteOrdinatesProblem(
       mesh=grid,
       num_groups=44,
       groupsets=[
           {"groups_from_to": (0, 11), "angular_quadrature": quad},
           {"groups_from_to": (12, 23), "angular_quadrature": quad},
           {"groups_from_to": (24, 35), "angular_quadrature": quad},
           {"groups_from_to": (36, 43), "angular_quadrature": quad},
       ],
       xs_map=xs_map,
       volumetric_sources=[response],
       options={"adjoint": True},
   )
   solver = SteadyStateSourceSolver(problem=problem, ags_groupset_order="auto")

Here every group that receives upscatter is in the last groupset, so the
adjoint is solved in one pass, from groups 36-43 up to groups 0-11.

.. _iterative_ags_iterates:

Why the AGS iterates
--------------------

When one pass is not exact, the AGS log says why on rank 0 before the first
pass. The message is part of the verbose AGS output, which
``verbose_inner_iterations`` controls and which is on by default, and it
appears only in problems that iterate across groupsets: those with more than
one groupset or with CSDA positron annihilation photons. The AGS solver belongs to
the problem, so the message is printed again only when the reason changes. A
power iteration, a sequence of time steps, or repeated ``Execute`` calls print
it once, and a problem switched between forward and adjoint mode prints the
reason for the new mode.

The messages are:

.. code-block:: text

   AGS will iterate because group 100 scatters into group 93 in an earlier groupset. Put groups 69-166 in one groupset for a single pass.
   AGS will iterate because group 63 scatters into group 0 in an earlier groupset (adjoint). Set ags_groupset_order = "auto" for a single pass.
   AGS will iterate because fission couples the groupsets.
   AGS will iterate because CSDA is enabled.
   AGS will iterate because the problem has a lagged across-groupset source.

The first part names one transfer that prevents a single pass. Group numbers
are problem group indices, with group 0 at the highest energy. "Group 100
scatters into group 93 in an earlier groupset" means that the scattering source
of group 93 comes from group 100, which is solved after it, so group 93 sees
the group 100 flux of the previous pass. In an adjoint problem the message ends
with "(adjoint)" and refers to the transposed transfer matrix: "group 63
scatters into group 0" means that the importance of group 0 depends on group 63,
because group 0 scatters into group 63 in the forward problem. The named
transfer is the first one found and is usually one of many.

The second part gives one change that removes all of them:

- When the reverse order is exact with the same groupsets, the message names
  the ``ags_groupset_order`` value that gives it. This is ``"auto"`` when the
  reverse order is the default of the problem's mode, as for an adjoint
  problem solved in ascending order.
- Otherwise it lists the group ranges that must each lie in one groupset, in
  the current order. In ascending order, a transfer up in energy, from group
  :math:`g'` into a group :math:`g < g'`, is solved in one pass only when
  groups :math:`g` through :math:`g'` share a groupset. Overlapping ranges are
  merged, so each range runs from the lowest group that receives such a
  transfer to the highest group that sends one. In descending order the same
  holds for transfers down in energy. Several ranges read "Put groups 10-12 and
  36-43 each in one groupset". When the ranges cover every group, the message
  reads "Use one groupset for a single pass".

The ranges are the least that one pass requires. Any groupsets that keep each
range together give one pass, and splitting any range makes the AGS iterate
again. The groups outside the ranges can be divided freely.

Fission and CSDA are reported without a suggestion. Fission couples every group
to every other, so no groupset split solves it in one pass. Use one groupset for
fixed-source and time-dependent problems with fission (see :doc:`groupsets`).
A CSDA problem always iterates. Each contiguous block of charged-particle
groups must stay within one groupset, which problem validation enforces, and no
other grouping is suggested for it. A problem with one groupset iterates only
when it has a lagged across-groupset source, such as CSDA positron annihilation
photons, which changes in every pass. Its message names that source.

Iterating is not an error. The AGS iteration converges the coupling to
``ags_tolerance`` (see :ref:`iterative_ags_tolerance`), and the message only
says why the solve takes more than one pass and how to avoid it.

.. _iterative_ags_single_pass_design:

Designing groupsets for a single pass
-------------------------------------

Several groupsets solved in one exact pass give the same solution as one
groupset. Each groupset solve keeps its Krylov vectors only while it runs, so
the memory of a Krylov inner method is set by the largest groupset instead of
all groups. The groupsets without upscatter also tend to converge in fewer
iterations than the groupset with it, which can make the whole solve faster.
To set them up:

1. Find the groups that take part in upscatter: the lowest group that receives
   upscatter and the highest group that sends it, over all materials. Put these
   groups, and every group between them, in one groupset. In a thermal library
   this is the thermal groupset.
2. Divide the remaining groups into groupsets as needed for memory or for
   different inner settings.
3. Give the solver ``ags_groupset_order="auto"``. It solves forward problems
   from high to low energy and adjoint problems from low to high energy.
4. Run the problem. If the log says that the AGS will iterate, apply the
   suggestion in that message.

For example, in a 44-group library for water, concrete, and air, the
highest-energy group that receives upscatter is group 36, and the upscatter
comes from groups up to 43. Groups 36-43 must then share a groupset. The groupsets ``(0, 11)``, ``(12, 23)``, ``(24, 35)``, and
``(36, 43)`` then give one pass in forward and adjoint mode with ``"auto"``.

Keep the other groupset rules in mind. With TGDSA, keep every group that
receives upscatter in the same groupset (see :doc:`groupsets`). With CSDA, each block of charged-particle groups must be in
one groupset. In fixed-source and time-dependent problems with fission, use one
groupset.

.. _iterative_ags_convergence_check:

``ags_convergence_check``
-------------------------

Allowed values are:

- ``"residual"`` (the default): the residual of the coupled multigroup system,
  in the measure of the groupset solves
- ``"pointwise"``: the largest change of any flux moment between passes,
  relative to the local flux
- ``"l2"``: the L2 norm of the change of all flux moments between passes, in
  the units of the flux

``residual`` tests the residual of the coupled multigroup system. Each groupset
solve starts from the latest flux of every groupset and first measures how far
that iterate is from solving the equations of its groupset, in the measure of
its own convergence test:

- for the PETSc inner methods, the relative residual that ``l_abs_tol`` bounds.
  When the norm of the right-hand side, or of the preconditioned right-hand
  side, is at most :math:`10^{-25}`, the residual is not divided by it, as in
  the test of ``l_abs_tol``.
- for ``classic_richardson``, the larger of two changes of its first
  iteration, the pointwise change of the flux moments divided by
  :math:`1-\rho`, and the unscaled pointwise change of the lagged angular
  fluxes, which its own test also requires to be below ``l_abs_tol``. Here
  :math:`\rho` is the convergence rate of its iterations, since its own test
  scales ``l_abs_tol`` by :math:`1-\rho`. A solve that converges in too few
  iterations to estimate :math:`\rho` uses the rate of an earlier solve of the
  same groupset, as its own test does. A groupset that has never measured a
  rate, such as one with ``l_max_its = 1``, reports the unscaled change, like a
  single PETSc Richardson iteration. When the latest rate estimate of a
  groupset is 1 and the change of the flux moments is above round-off, it
  reports an infinite residual, which stops the AGS iteration from converging
  on that pass. The estimate is the larger of the last two ratios, clamped to
  1, so it can be 1 while the latest change still falls. The infinite residual
  is then conservative: with a rate of 1 the change bounds no error. A change
  at round-off is not scaled.
- for a single PETSc Richardson iteration (``l_max_its = 1``), the L2 norm of
  the change of its sweep divided by the L2 norm of the swept unknowns. The
  unknowns are the flux moments of the groupset and, when the sweep lags
  angular fluxes at reflecting boundaries or in sweep cycles, those angular
  fluxes, as in the vectors of the other PETSc methods. When the swept
  unknowns are zero, the residual is 0 if the starting unknowns are also zero
  and 1 otherwise.

A ``classic_richardson`` groupset with ``l_max_its = 0`` makes no iteration,
measures nothing, and reports an infinite residual.

The AGS iteration stops after a pass in which the largest of these residuals is
below ``ags_tolerance``, or below the round-off level
:math:`100\,\epsilon_{\text{machine}}` when ``ags_tolerance`` is smaller than
that. ``ags_tolerance`` then bounds the residuals that the groupset solves start
from, in the same measure in which ``l_abs_tol`` bounds the residual of one
groupset, and the two tolerances compare directly. The groupsets are solved in
turn, so each residual belongs to the iterate that its groupset starts from,
with the flux that the groupsets before it already updated in the same pass.
The residual of the iterate that the pass returns can differ from them by the
coupling to those later updates. When the groupsets use
different inner methods, each groupset is measured by its own method, so the
test requires every groupset to meet ``ags_tolerance`` in the measure in which
it meets ``l_abs_tol``.

A residual bounds the error only up to the conditioning of the system, as for
``l_abs_tol``. When the groupsets are strongly coupled, the error relative to
the flux can exceed the residual by a factor of order :math:`1/(1-\varrho)`,
where :math:`\varrho` is the convergence rate of the AGS iteration that the log
prints as ``rho_est`` (see `The convergence-rate estimate rho_est`_), and by
more when several groupsets feed the same group. Tighten ``ags_tolerance``
accordingly when the error must be bounded.

``pointwise`` and ``l2`` test the change of the flux between passes.

``pointwise`` measures the largest change of any flux moment at any node and in
any group, relative to the local scalar flux of that group or to the moment
itself, whichever is larger. It is relative, so the test does not depend on how
the source is normalized, on the number of nodes, or on how much flux a group
carries: every group, including the low-flux ones, is converged to
``ags_tolerance``.
Values close to zero are included, so the test can read close to 2 in early
passes, as described for ``classic_richardson`` above.

``l2`` measures the L2 norm of the change of all flux moments over all spatial
unknowns. The norm is not normalized by the flux or weighted by volume, so
``ags_tolerance`` is in the units of the flux, the test tightens as the mesh is
refined, and the groups with the most flux dominate it. Scaling the source down
loosens it: a low-flux group can stop far from converged while the test passes.

Both change checks stop when the change is below :math:`(1-\varrho)\,`
``ags_tolerance``, where :math:`\varrho` is the estimated convergence rate, so
that the remaining error, about :math:`\varrho/(1-\varrho)` times the last
change, stays near the tolerance even when the groupsets are strongly coupled.
The change tested is the larger of the latest change and the change expected
from the previous one, :math:`\varrho` times the previous change, so that one
unexpectedly small step of an accelerated iteration does not stop it. A change
below the round-off level stops the iteration whatever the rate: for
``pointwise`` and ``classic_richardson`` that level is
:math:`100\,\epsilon_{\text{machine}}`, and for ``l2`` it is
:math:`100\,\epsilon_{\text{machine}}` times the L2 norm of the flux.

The change between passes also includes the error that the groupset solves
leave, and it measures that error differently from them. The PETSc inner
methods bound a residual relative to the whole groupset, while ``pointwise``
measures the change relative to the local flux. Where the flux is many decades
below its peak, the change can stay above ``ags_tolerance`` long after the
coupling has converged (see `ags_tolerance`_). The ``residual`` check measures
the same quantity as the groupset solves and does not stall this way.

Choosing a check
^^^^^^^^^^^^^^^^

``residual`` is the default because it measures the AGS iteration in the terms
in which the groupset solves measure themselves:

- ``ags_tolerance`` and ``l_abs_tol`` bound the same quantity, for every inner
  method and for groupsets that use different methods, so the two tolerances
  can be set consistently.
- It cannot stall on the error that the groupset solves leave, so it does not
  need an ``l_abs_tol`` tighter than ``ags_tolerance``.
- It is relative, so it does not depend on how the source is normalized,
  unless a right-hand side norm is at most :math:`10^{-25}` and the residual
  is left unscaled. The PETSc measure is a ratio of L2 norms over the
  unknowns, not weighted by volume, so refining the mesh can change it. It is
  unchanged only when refinement replicates every value of the residual and of
  the right-hand side equally, and uneven refinement shifts weight toward the
  refined region.
- The groupset solves measure the residuals anyway, so the test costs no extra
  sweeps and keeps no copy of the flux between passes. Only a single PETSc
  Richardson iteration does extra work: it copies its starting unknowns during
  the solve and computes one more global norm, of their change.

Use ``pointwise`` when the flux must be converged relative to its local value
everywhere, for example when a response is computed where the flux is many
decades below its peak. The residual of a groupset is a norm over the whole
groupset, so such regions contribute little to it. The ``pointwise`` check
stops only when the error that the groupset solves leave is below its own test,
so set ``l_abs_tol`` well below ``ags_tolerance`` (see `ags_tolerance`_).
``classic_richardson`` tests the same pointwise change within each groupset.
``pointwise`` was the default in earlier versions, so set it to reproduce their
stopping behavior.

Use ``l2`` only when the flux scale and the mesh are fixed and an absolute
tolerance in the units of the flux is wanted.

The convergence-rate estimate rho_est
-------------------------------------

With ``verbose_inner_iterations`` enabled, each AGS iteration line and each
``classic_richardson`` iteration line prints ``rho_est``, an estimate of the
rate at which the iteration converges:

.. code-block:: text

   AGS iteration = 0, residual = 1.000000e+00, rho_est = 0.0000; WGS = converged
   AGS iteration = 1, residual = 4.873438e-01, rho_est = 0.4873; WGS = converged
   AGS iteration = 2, residual = 3.166044e-01, rho_est = 0.6497; WGS = converged
   ...
   AGS iteration = 100, residual = 3.140345e-04, rho_est = 0.9504; WGS = converged

Each line also prints the quantity that its iteration tests: ``residual``,
``pw_change`` or ``l2_change`` for the AGS iteration, and ``phi_change`` for
``classic_richardson``. ``rho_est`` is the ratio of that quantity to its value
on the previous line, or the larger of the last two such ratios once there are
two, limited to the range from 0 to 1. Taking the larger ratio keeps one
unusually small ratio of an irregular iteration, such as one accelerated by
DSA, from lowering the estimate. The first iteration has no previous value. It
prints 0 on an AGS line. A ``classic_richardson`` solve starts from the latest
rate that an earlier solve of the same groupset measured from a change above
round-off. A solve that ended at round-off measured no new rate, so the next
solve starts from the rate kept before it. A groupset with no such rate prints
0. The summary printed when an iteration stops at its iteration limit or
fails, and the warning printed when a solver does not converge, include the
last ``rho_est`` that at least two iterations measured.

Once the slowest mode of the iteration dominates, the tested quantity falls by
a factor of ``rho_est`` per iteration, so ``rho_est`` estimates the spectral
radius :math:`\varrho` of the iteration. It approaches a constant after the
first few iterations. Use it to judge:

- how many more iterations the solve needs: about
  :math:`\ln(\texttt{tol}/r)/\ln\varrho` to reduce the current value
  :math:`r` to the tolerance. A rate of 0.9 takes about 22 iterations per
  decade, and a rate of 0.99 about 230.
- how far the iterate is from the solution: the error is of order
  :math:`r/(1-\varrho)` for a residual and :math:`\varrho/(1-\varrho)` times
  the last change for a change
- whether the iteration converges at all: a ``rho_est`` that stays at 1.0000
  means very slow convergence or a recent step in which the tested quantity did
  not decrease. The printed value is rounded, so a rate of 0.99996 also prints
  as 1.0000, and the estimate keeps the larger of the last two ratios.

With the change checks and in ``classic_richardson``, the rate is part of the
test: the change must be below :math:`1-\varrho` times the tolerance, apart
from the round-off exception above. With the
``residual`` check it is only a diagnostic. The AGS iteration stops when the
residual meets ``ags_tolerance``, whatever the rate.

An AGS ``rho_est`` close to 1 has one of two causes:

- The groupsets are strongly coupled: groups that scatter strongly into each
  other are in different groupsets, as with upscatter among thermal groups, or
  fission couples the groupsets in a fixed-source or time-dependent problem
  close to critical. Put the coupled groups in one groupset, where the
  groupset solve and its acceleration resolve the coupling (see
  `Designing groupsets for a single pass`_).
- The residuals have reached the tolerance of the groupset solves. A PETSc
  groupset solve that starts within its own tolerance stops after a single
  sweep, and a ``classic_richardson`` solve does when its first change passes
  its test at the rate kept from earlier solves. Each pass then advances such
  a groupset by one source iteration, and ``rho_est`` rises to the rate of
  source iteration. The groupset iteration lines then show solves that stop at
  iteration 0. The residual that a ``classic_richardson`` solve records uses
  its latest rate, so a recorded residual below its tolerance does not by
  itself mean that the solve took one sweep. Keep ``ags_tolerance`` at or
  above ``l_abs_tol`` (see `ags_tolerance`_).

A ``classic_richardson`` ``rho_est`` close to 1 is the rate of the groupset
iteration itself, set by the scattering that the iteration lags (see
`l_abs_tol`_). WGDSA and TGDSA reduce it, or a Krylov method converges it
faster.

.. _iterative_ags_tolerance:

``ags_tolerance``
-----------------

This is the stopping tolerance for the AGS iteration.

What it tests:

- with the ``residual`` check, the largest residual of the coupled system that
  the groupset solves measure
- with the ``pointwise`` and ``l2`` checks, the change between successive full
  multigroup ``phi`` iterates across AGS passes

The check is selected by ``ags_convergence_check``.

Reasonable values:

- ``1.0e-6`` is a good default
- ``1.0e-5`` is often sufficient for debugging or coarse studies
- ``1.0e-7`` to ``1.0e-8`` may be appropriate when strong cross-groupset
  coupling must be converged tightly

In general, the groupset inner solves should be at least as tight as the AGS
solve.

With the ``residual`` check, set ``ags_tolerance`` at or above ``l_abs_tol`` of
the groupsets. A groupset solve that starts below ``l_abs_tol`` stops after a
single sweep: a PETSc solve takes no iteration and only the sweep that rebuilds
its angular flux follows, and ``classic_richardson`` stops after its first
iteration when that change passes its test at the rate kept from earlier
solves. That sweep reduces the residual by one source iteration per pass, so
an ``ags_tolerance`` below ``l_abs_tol`` is met only at the rate of source
iteration, which ``rho_est`` then shows (see
`The convergence-rate estimate rho_est`_).

With the ``pointwise`` and ``l2`` checks, the change between AGS iterates
includes the error that the inner solves leave, so the AGS iteration cannot
stop until that error is below its own test. Compare the two in the same terms:

- With the PETSc inner methods, ``l_abs_tol`` bounds the relative residual of a
  groupset solve, not its error. A groupset whose iteration converges at rate
  :math:`\rho` leaves an error of up to about ``l_abs_tol`` :math:`/(1-\rho)`
  relative to the flux. :math:`\rho` is the convergence rate of the whole
  groupset iteration. Without acceleration it is set by everything the
  iteration lags: the within-group scattering, the scattering between the groups
  of the groupset and, in fixed-source and time-dependent solves, the fission
  within the groupset. Two groups that scatter strongly into each other converge
  slowly even without within-group scattering. WGDSA reduces the within-group
  part and TGDSA the part that scattering between the groups couples.
  ``classic_richardson`` already scales its test by :math:`1-\rho`.
- The ``l2`` check is absolute. ``ags_tolerance`` is in the units of the flux,
  so compare it with that relative error times the L2 norm of the flux. The
  ``pointwise`` check is relative.
- The AGS test also scales ``ags_tolerance`` by :math:`1-\varrho`.

When one pass is exact, the AGS iteration stops after that pass without testing
the change between passes, and the accuracy is that of the groupset solves (see
`When one pass is exact`_).

With the change checks, when the groupsets are coupled and the inner error is
above the AGS test, the AGS iteration does not stop at the inner tolerance. It
runs slowly. A groupset
whose PETSc solve starts below ``l_abs_tol`` takes no Krylov iteration, but the
sweep that rebuilds its angular flux after the solve still applies one source
iteration to it. Each AGS pass
then advances that groupset by one source iteration, and the AGS iteration can
take tens of passes or reach ``max_ags_iterations``. The log shows this as
groupsets that converge at iteration 0 while the AGS change decreases slowly.
Tighten
``l_abs_tol``, add DSA to the groupsets with strong scattering, loosen
``ags_tolerance``, or use the ``residual`` check, which stops when the coupled
system meets the tolerance of the inner solves.

``max_ags_iterations``
----------------------

This is the hard cap on AGS passes in one transport solve.

What it tests:

- nothing by itself; it simply limits the total number of across-groupset
  iterations

Defaults:

- ``100`` for the steady-state and transient solvers, and in each initial power
  iteration of the nonlinear k-eigen solver
- ``1`` in each power iteration of the power iteration k-eigen solver

Reasonable values for fixed-source and time-dependent solves:

- ``100``
- ``20`` to ``50`` is often enough for easier multi-groupset problems
- if this limit is reached regularly, the real issue is usually strong
  cross-groupset coupling, an overly aggressive groupset split, or the need for
  tighter inner solves

Example:

.. code-block:: python

   solver = SteadyStateSourceSolver(
       problem=phys,
       max_ags_iterations=100,
       ags_tolerance=1.0e-6,
       ags_convergence_check="residual",
   )


DSA Options
===========

The groupset-level acceleration toggles are:

- ``apply_wgdsa``
- ``apply_tgdsa``

with associated controls:

- ``wgdsa_l_abs_tol``
- ``wgdsa_l_max_its``
- ``wgdsa_verbose``
- ``wgdsa_petsc_options``
- ``wgdsa_solver_policy``
- ``wgdsa_direct_solve_threshold``
- ``wgdsa_boundary_closure``
- ``wgdsa_h_perp_convention``
- ``tgdsa_l_abs_tol``
- ``tgdsa_l_max_its``
- ``tgdsa_verbose``
- ``tgdsa_petsc_options``
- ``tgdsa_solver_policy``
- ``tgdsa_direct_solve_threshold``
- ``tgdsa_boundary_closure``
- ``tgdsa_h_perp_convention``

In void groups, whose transport cross section is below the problem option
``dsa_void_sigma_tr`` (default ``1e-12`` 1/cm) in magnitude, every diffusion acceleration
method uses the diffusion coefficient ``V/S``, with ``V`` the volume of a
connected region of the material's cells and ``S`` the area of its faces that
border another material or a boundary that is not reflecting. In r-z and 1D
spherical geometry, ``V`` and ``S`` are those of the revolved region. A void region
bounded by scattering walls carries the error by streaming over a distance of
the size of the region, which ``V/S`` represents. Real materials, including thin
gases, use ``1/(3 sigma_tr)``. Raise ``dsa_void_sigma_tr`` to treat a thin
material as a void as well. With ``dsa_void_sigma_tr=0`` no group is void, and a
true void keeps the limited coefficient ``1/(3e-12)``. The option changes only
the convergence of the iterations, not the converged solution. A material whose
cells form several separate regions uses the largest ``V/S`` of its regions in
all of them: a larger coefficient only slows the convergence in the smaller
regions, while a much smaller one can make the iteration diverge in the larger
ones. Give separate void regions of very different sizes their own materials
for the best convergence. See :ref:`theory_dsa_void_diffusion`.

WGDSA
-----

WGDSA stands for within-group diffusion synthetic acceleration. Enabling
``apply_wgdsa`` creates one MIP diffusion solve for the groupset. After each
groupset iteration, it corrects the scalar flux of every group with the
solution of a one-group diffusion problem whose source is the change of that
group's within-group scattering source. The groups are not coupled in the
correction unless ``wgdsa_energy_coupling`` is set. Then WGDSA solves one
diffusion problem per group in energy order, coupled by the in-groupset
scattering of the corrections (see :doc:`groupsets`). In a groupset with
charged-particle groups and ``csda_enabled``, WGDSA always uses this form, with
the CSDA slowing-down added (see :doc:`csda`). With
``classic_richardson`` the correction is applied after each sweep. With the
PETSc methods it is the preconditioner.

Why use it:

- to accelerate inner iterations that are slow because of within-group
  scattering in optically thick regions
- with any inner method: it is the correction step of Richardson iteration and
  the preconditioner of the Krylov methods

WGDSA controls:

- ``wgdsa_energy_coupling``: couple the corrections of the groupset groups
  in energy
- ``wgdsa_l_abs_tol``: residual tolerance of the iterative diffusion solve,
  relative to the norm of its right-hand side
- ``wgdsa_l_max_its``: maximum iterations of the iterative diffusion solve
- ``wgdsa_solver_policy``: PETSc solver setup policy for the WGDSA diffusion
  solve. ``"auto"`` uses direct PETSc LU on one MPI process for systems at or
  below ``wgdsa_direct_solve_threshold`` global unknowns, and conjugate
  gradients preconditioned by BoomerAMG otherwise. ``"direct"`` and
  ``"iterative"`` force those paths. ``"petsc_options"`` takes the KSP/PC setup
  from ``wgdsa_petsc_options``.
- ``wgdsa_direct_solve_threshold``: maximum global WGDSA diffusion unknown count
  for the automatic direct solve. The count is the number of spatial nodes times
  the number of groups in the groupset, or the number of spatial nodes for the
  per-group systems of an energy-coupled or CSDA groupset. The default is ``20000``.
- ``wgdsa_petsc_options``: PETSc options for the diffusion solver, without
  the options prefix, for example ``"-ksp_type gmres"`` (see :doc:`groupsets`).

The direct solve ignores ``wgdsa_l_abs_tol`` and ``wgdsa_l_max_its``.
``-ksp_rtol`` and ``-ksp_max_it`` in ``wgdsa_petsc_options`` or
``PETSC_OPTIONS`` replace them.

Reasonable values:

- start with ``wgdsa_l_abs_tol=1.0e-4`` and ``wgdsa_l_max_its=30`` with
  ``classic_richardson`` or ``petsc_fgmres``
- with ``petsc_gmres`` or ``petsc_bicgstab`` and an iterative diffusion solve,
  use a ``wgdsa_l_abs_tol`` no larger than ``l_abs_tol`` (see
  ``petsc_fgmres`` above)
- if WGDSA is clearly helping but not converging tightly enough, reduce the
  tolerance to ``1.0e-5`` or raise the iteration cap modestly

TGDSA
-----

TGDSA stands for two-grid diffusion synthetic acceleration. Enabling
``apply_tgdsa`` builds, per material, the energy spectrum of the slowest error
mode of the groupset's iteration in energy and diffusion cross sections
collapsed with it. It solves one one-group diffusion problem whose source is the
change of the scattering between the groups of the groupset. In a forward
problem, the correction of a group's scalar flux is the solution times the
spectrum. In adjoint mode, the spectrum weights the source, and the correction
is the solution itself. Like WGDSA, TGDSA is applied after each sweep with
``classic_richardson`` and in the preconditioner with the PETSc methods. It acts
after WGDSA when both are enabled. It requires a groupset with at least two
groups and is not supported with CSDA.

In adjoint mode with exact diffusion solves, TGDSA uses the transpose of the
forward map from the residuals of the groups to their corrections (see
:ref:`theory_two_grid`). ``classic_richardson`` leaves an adjoint flux that is
exactly zero uncorrected, because the correction would keep it from converging.
The exception is a groupset in which the collapsed absorption of a material of
the problem, used or not, is negative beyond roundoff, as strong (n,2n)
production can make it. Zeros are corrected there too, and TGDSA can fail to
converge. A group whose solution is zero but which starts from a nonzero flux
can be corrected, so use a new problem for a new adjoint source. The Richardson
methods usually need about as many sweeps as for the forward problem, but they
can need more, and they can fail to converge, above all with TGDSA alone and
fission close to critical. With TGDSA alone, ``petsc_richardson`` can need
thousands of sweeps when the adjoint flux of some groups is zero. Without WGDSA,
Richardson iteration with TGDSA can also report convergence with a wrong flux, in
forward and in adjoint mode: in a group that hardly converges by itself, the flux
can change by less than the tolerance per sweep right after a correction that is
far from its solution. This was seen in a group with a scattering ratio of
0.99999 or more in a cell 1e6 mean free paths thick. Use TGDSA together with
WGDSA in adjoint problems, since WGDSA accelerates each group by itself.
``petsc_fgmres`` is the robust choice.
With ``petsc_gmres`` and an iterative diffusion solve, the DSA tolerances must
be tight enough (see ``petsc_fgmres`` above).

TGDSA controls:

- ``tgdsa_l_abs_tol``: residual tolerance of the iterative two-grid diffusion
  solve, relative to the norm of its right-hand side
- ``tgdsa_l_max_its``: maximum iterations of the iterative two-grid diffusion
  solve
- ``tgdsa_solver_policy``: PETSc solver setup policy for the TGDSA diffusion
  solve, with the same choices and behavior as ``wgdsa_solver_policy``.
- ``tgdsa_direct_solve_threshold``: maximum global TGDSA diffusion unknown count
  for the automatic direct solve. The TGDSA system has one unknown per spatial
  node. The default is ``20000``.

Reasonable values:

- the same starting values as WGDSA are usually sensible:
  ``tgdsa_l_abs_tol=1.0e-4`` and ``tgdsa_l_max_its=30``, with the same caveat
  for ``petsc_gmres`` and ``petsc_bicgstab``
- TGDSA is a correction solve, so very tight tolerances are usually unnecessary

Why use it:

- to accelerate the error that scattering between the groups of a groupset
  couples across them, which within-group acceleration does not correct, for
  example in thermal groups with upscattering

Practical guidance
------------------

For many problems:

- start without DSA
- if convergence is too slow, enable WGDSA in groupsets whose groups scatter
  strongly within themselves
- enable TGDSA in a groupset that contains thermal upscattering, usually
  together with WGDSA
- keep every group that receives upscatter in the groupset that has TGDSA

See :ref:`groupsets_choosing_dsa` for when to use each correction and how to lay
out groupsets for TGDSA.

DSA is most useful when there is an actual iteration problem to solve. It is
not automatically beneficial for every easy case.

Example:

.. code-block:: python

   {
       "groups_from_to": (0, 39),
       "angular_quadrature": quad,
       "inner_linear_method": "petsc_fgmres",
       "l_abs_tol": 1.0e-6,
       "l_max_its": 200,
       "apply_wgdsa": True,
       "wgdsa_l_abs_tol": 1.0e-4,
       "wgdsa_l_max_its": 30,
       "wgdsa_verbose": False,
   }


Solver-Specific Outer Iteration
===============================

Steady-state source solves
--------------------------

For a standard steady-state source problem, the main iteration controls are the
groupset inner method and, when multiple groupsets are present, AGS.

Example:

.. code-block:: python

   ss_solver = SteadyStateSourceSolver(problem=phys)
   ss_solver.Initialize()
   ss_solver.Execute()

Transient solves
----------------

For transient problems, each timestep calls into the same underlying transport
iteration machinery. That means the groupset inner method and AGS settings still
matter, but now they matter per timestep.

If a transient run is unexpectedly expensive, the first iterative-method
settings to examine are usually:

- the chosen groupset inner method
- the inner tolerance
- whether angular flux storage is enabled for the transient formulation

.. _iterative_power_iteration:

Power iteration k-eigen solve
-----------------------------

:py:class:`pyopensn.solver.PowerIterationKEigenSolver` adds its own outer
iteration on top of the transport solve.

Relevant parameters:

- ``max_iters``
- ``k_tol``
- ``fission_source_tol``
- ``flux_tol`` (CMFD only)
- ``reset_phi0``

What it does:

- sets the fission source from the previous iterate
- performs the transport solve through AGS and the groupset inner solves, with
  up to ``max_ags_iterations`` across-groupset passes, one by default
- updates ``k_eff``
- repeats until the relative eigenvalue change is below
  :math:`(1-\rho)\,` ``k_tol`` in two consecutive power iterations, the
  fission-source change is below :math:`(1-\rho)\,` ``fission_source_tol``
  unless ``fission_source_tol`` is ``0``, with CMFD the normalized flux change
  is below :math:`(1-\rho)\,` ``flux_tol`` unless ``flux_tol`` is ``0``, and the
  acceleration method, if any, allows convergence, or until ``max_iters`` is
  reached. A change below
  :math:`100\epsilon`, about ``2.2e-14``, also passes its test, because
  round-off cannot resolve smaller changes
- checks a converged solution for a higher mode, unless it is unaccelerated
  and started from a fission source of one sign, and, with acceleration, with
  one power iteration without acceleration (see :ref:`keigen-solution-checks`)

``k_tol`` is the tolerance on the estimated relative error of the eigenvalue.
A power iteration converging at rate :math:`\rho` changes :math:`k` by only
about :math:`1-\rho` times its error per iteration, so the relative change
:math:`|k_n - k_{n-1}| / k_n` must be below :math:`(1-\rho)\,` ``k_tol``, with
:math:`\rho` estimated from the change of the production-normalized flux. For a
problem with a dominance ratio close to one this takes more iterations than a
test on the change alone, which stops with an error of about :math:`1/(1-\rho)`
times ``k_tol``. The test must hold for two consecutive iterations, because an
accelerated eigenvalue sequence can overshoot and show one small change where it
turns around. ``1.0e-8`` to
``1.0e-10`` is a reasonable production range, with ``1.0e-10`` being common
when a fairly tight ``k_eff`` is desired.

``fission_source_tol`` is the tolerance on the estimated error of the
fission-source shape. The fission production of each fissionable cell is
divided by the total production, and the fission-source change is the
root-mean-square of the relative changes of these cell sources between power
iterations. A cell whose previous source is not positive adds nothing to the
sum but counts as a cell. The change must be below :math:`(1-\rho)\,`
``fission_source_tol``, with the same :math:`\rho` as for ``k_tol``. The
eigenvalue is insensitive to small errors of the flux shape, so it can settle
while the shape, and the pin powers, still change. This happens with
accelerated iterations whose eigenvalue comes from a converged low-order
problem, and in large, loosely coupled cores. The default, ``1.0e-6``, bounds
the estimated root-mean-square error of the cell fission sources. The test sees
only the fission production of fissionable cells, not the flux elsewhere. It is
on by default, so a run can take more power iterations than with the eigenvalue
test alone, or reach ``max_iters`` where that test would have stopped. ``0``
disables it, which leaves only the eigenvalue test.

``flux_tol`` applies only with CMFD acceleration. It is the tolerance on the
estimated error of the flux: the relative L2 change of all flux moments, each
iterate divided by its total fission production, must be below
:math:`(1-\rho)\,` ``flux_tol``. With one sweep per update, a change can take
several power iterations to reach a fissile group, and neither the eigenvalue
nor the fission sources see it until then. The default is ``1.0e-6``, and ``0``
disables the test. See :doc:`cmfd_acceleration` for its limits.

With more than one groupset, each power iteration makes up to
``max_ags_iterations`` across-groupset passes, one by default. The fission source of a power iteration is itself only an
estimate, so converging the scattering coupling between groupsets inside each
power iteration does not change the converged eigenpair; it only adds sweeps.
With a single pass, the power iteration converges the coupling between
groupsets together with the fission source, and its rate estimate, taken from
the change of the flux, includes both. Strong upscattering split across many
groupsets can slow the power iteration; a few passes per power iteration then
reduce the number of power iterations.

``max_iters`` is the hard cap on power iterations. ``500`` to ``1000`` is a
reasonable starting range. If that cap is reached often, the issue is usually
not the cap itself but the overall transport convergence strategy.

Example:

.. code-block:: python

   keigen = PowerIterationKEigenSolver(
       problem=phys,
       max_iters=500,
       k_tol=1.0e-10,
   )
   keigen.Initialize()
   keigen.Execute()

Nonlinear k-eigen solve
-----------------------

:py:class:`pyopensn.solver.NonLinearKEigenSolver` uses a separate nonlinear
solve path.

Relevant parameters:

- nonlinear tolerances: ``nl_abs_tol``, ``nl_rel_tol``, ``nl_sol_tol``,
  ``nl_max_its``
- linear tolerances inside the nonlinear solve: ``l_abs_tol``, ``l_rel_tol``,
  ``l_div_tol``, ``l_max_its``
- GMRES controls for the nonlinear linearization solves:
  ``l_gmres_restart_intvl`` and ``l_gmres_breakdown_tol``
- optional warm start via ``num_initial_power_iterations``

Why use it:

- when the nonlinear eigenvalue solve is preferred over plain power iteration
- when convergence behavior of the nonlinear method is better suited to the
  problem

This is a different top-level algorithm from groupset WGS iteration. Its
internal linear solves are controlled by the ``l_*`` parameters on
``NonLinearKEigenSolver``, not by the groupset ``inner_linear_method`` or the
groupset ``l_*`` settings.

The nonlinear k-eigen solver supports multiple groupsets, but WGDSA/TGDSA
preconditioning is currently restricted to single-groupset nonlinear k-eigen
solves.

.. important::

   This is different from the other solver paths discussed in this section.
   ``NonLinearKEigenSolver`` uses its own internal linear solve. If a nonlinear
   k-eigen run needs tuning, start with the solver-level ``nl_*`` and ``l_*``
   parameters on :py:class:`pyopensn.solver.NonLinearKEigenSolver`, not with
   the groupset inner-solver settings.

What the main nonlinear controls do:

- ``nl_abs_tol``: absolute nonlinear residual tolerance
- ``nl_rel_tol``: relative nonlinear residual tolerance
- ``nl_sol_tol``: solution-update tolerance for the nonlinear solve
- ``nl_max_its``: hard cap on nonlinear iterations

Reasonable values:

- ``1.0e-8`` is a sensible starting point for ``nl_abs_tol`` and
  ``nl_rel_tol``
- ``25`` to ``50`` is a reasonable starting range for ``nl_max_its``
- ``nl_sol_tol`` is usually left at its default unless there is a specific
  reason to tune the solution-update criterion

What the internal linear controls do:

- ``l_abs_tol``: absolute tolerance for the linear solve inside each nonlinear
  step
- ``l_rel_tol``: relative tolerance for that same linear solve
- ``l_div_tol``: divergence guard for the linear solve
- ``l_max_its``: hard cap on linear iterations inside each nonlinear step
- ``l_gmres_restart_intvl``: restart size for the internal GMRES solve
- ``l_gmres_breakdown_tol``: breakdown guard for that GMRES solve

Reasonable values:

- ``1.0e-8`` is a reasonable starting value for ``l_abs_tol`` and
  ``l_rel_tol``
- ``50`` is a reasonable first value for ``l_max_its``
- ``30`` is a good default for ``l_gmres_restart_intvl``
- ``l_div_tol`` and ``l_gmres_breakdown_tol`` are usually left at their
  defaults unless the nonlinear linearization is clearly running into solver
  pathologies


Choosing a Method
=================

For most users, a sensible starting progression is:

1. Start with ``petsc_gmres``.
2. Use the default AGS settings unless there is a clear need to change them.
3. If convergence is slow on scattering-dominated problems, enable WGDSA.
4. If the groups of a groupset upscatter, enable TGDSA as well, and keep the
   whole upscatter range in that groupset (see :ref:`groupsets_choosing_dsa`).
5. Use ``classic_richardson`` when a simple source-iteration style method is
   specifically desired.

Keep in mind that ``petsc_gmres`` is not memory-free: the restart interval sets
how many Krylov vectors are retained between restarts, so aggressive values can
materially increase memory usage.

If the problem is easy, these choices may not matter much. If the problem is
difficult, the best improvements usually come from:

- a better inner method
- appropriate DSA
- sensible groupset decomposition
- tolerances that match the real accuracy target


Examples
========

Single groupset with GMRES
--------------------------

.. code-block:: python

   groupsets = [
       {
           "groups_from_to": (0, 9),
           "angular_quadrature": quad,
           "inner_linear_method": "petsc_gmres",
           "l_abs_tol": 1.0e-6,
           "l_max_its": 200,
           "gmres_restart_interval": 30,
       }
   ]

Classic Richardson with WGDSA
-----------------------------

.. code-block:: python

   groupsets = [
       {
           "groups_from_to": (0, 19),
           "angular_quadrature": quad,
           "inner_linear_method": "classic_richardson",
           "l_abs_tol": 1.0e-8,
           "l_max_its": 200,
           "apply_wgdsa": True,
           "wgdsa_l_abs_tol": 1.0e-4,
           "wgdsa_l_max_its": 30,
       }
   ]

Two groupsets with AGS control
------------------------------

.. code-block:: python

   phys = DiscreteOrdinatesProblem(
       mesh=grid,
       num_groups=40,
       groupsets=[
           {
               "groups_from_to": (0, 19),
               "angular_quadrature": quad,
               "inner_linear_method": "petsc_gmres",
               "l_abs_tol": 1.0e-6,
               "l_max_its": 200,
           },
           {
               "groups_from_to": (20, 39),
               "angular_quadrature": quad,
               "inner_linear_method": "petsc_gmres",
               "l_abs_tol": 1.0e-6,
               "l_max_its": 200,
           },
       ],
       xs_map=[{"block_ids": [0], "xs": xs}],
   )
   ss_solver = SteadyStateSourceSolver(
       problem=phys,
       max_ags_iterations=100,
       ags_tolerance=1.0e-6,
       ags_convergence_check="residual",
   )

Power iteration k-eigen solve
-----------------------------

.. code-block:: python

   keigen = PowerIterationKEigenSolver(
       problem=phys,
       max_iters=1000,
       k_tol=1.0e-10,
       reset_phi0=True,
   )

Nonlinear k-eigen solve
-----------------------

.. code-block:: python

   keigen = NonLinearKEigenSolver(
       problem=phys,
       nl_abs_tol=1.0e-8,
       nl_rel_tol=1.0e-8,
       nl_max_its=50,
       l_abs_tol=1.0e-8,
       l_rel_tol=1.0e-8,
       l_max_its=50,
       l_gmres_restart_intvl=30,
       num_initial_power_iterations=5,
   )


Recommendations
===============

- Use ``petsc_gmres`` as the default first choice unless there is a specific
  reason to prefer another method.
- Remember that GMRES stores restart vectors, so aggressive restart sizes can
  significantly increase memory usage.
- Use ``classic_richardson`` when a simple source-iteration style solve is
  desired, especially for studies and debugging.
- Treat AGS settings as important only when the problem has multiple groupsets
  or CSDA positron annihilation.
- Try WGDSA before TGDSA when the main issue is slow scattering convergence.
- Tighten tolerances only as far as the quantities of interest actually require.
- Revisit the iterative-method settings when changing problem difficulty,
  groupset structure, or solver type. A choice that is good for a fixed-source
  problem may not be the best one for a transient or k-eigen solve.
