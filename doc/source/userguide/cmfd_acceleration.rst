=================
CMFD Acceleration
=================

Coarse-mesh finite difference (CMFD) acceleration speeds up
:py:class:`pyopensn.solver.PowerIterationKEigenSolver` through
:py:class:`pyopensn.solver.CMFDAcceleration`.

Each power iteration runs a transport update, one sweep of every groupset by default. CMFD then
restricts the transport scalar flux and the face partial currents to a coarse mesh and coarse
energy groups. It solves the coarse k-eigenvalue problem and scales the transport flux moments of
each coarse cell and coarse group, the scalar flux and the higher moments alike, by the ratio of
the coarse solution to the restricted scalar flux. It scales the lagged angular fluxes that the
next sweep reads, at opposing reflecting boundaries and where a sweep cycle is broken, by the same
ratios. It also applies those ratios to saved angular fluxes and face outflow tallies.
CMFD changes only the iterative path. A converged CMFD solution is the converged transport
solution.

The method is fixed. Users choose only the coarse mesh and the number of coarse energy groups:

* The coarse operator uses the partial-current (pCMFD) closure, which reproduces both transport
  partial currents on every coarse face. In OpenSn's tests it stayed stable unrelaxed on
  optically thin and thick coarse cells, where the net-current closure oscillated or diverged.
  This is an observed result, not a guarantee: one sweep per update can still oscillate (see
  ``sweeps_per_update`` below).
* A correction is made only when the coarse eigenproblem is certified to have a positive
  fundamental mode: the restricted transport flux is positive in every energy group that a fission
  chain can supply, the coarse operator is an M-matrix, and the coarse production is nonnegative
  (see `Skipped Corrections`_).
* The coarse eigenproblem is solved by a Wielandt-shifted power iteration. Its first iteration is
  unshifted, and its Collatz-Wielandt upper bound on the eigenvalue is the shift of the rest. With
  exact solves the shift is at or above the fundamental eigenvalue and the iteration converges to
  the fundamental mode. The computed solves are inexact, so the shift can fall below it by their
  error, and a correction whose coarse solution is not positive is skipped (see the theory
  manual). The tolerance of the coarse solve is a fraction of the change the
  transport update made, so the coarse solve error does not limit the outer iteration.
* Corrections are unrelaxed. A correction whose coarse linear solve fails, or whose coarse
  eigensolve does not converge, is skipped, and that power iteration keeps the transport update.
* The coarse linear solver is chosen from the size of the coarse system (see below).

The :doc:`CMFD tutorials <../tutorials/numerical_methods/cmfd/index>` show these behaviors on the
C5G7 benchmark core.

Basic Usage
===========

.. code-block:: python

   from pyopensn.solver import CMFDAcceleration, PowerIterationKEigenSolver

   cmfd = CMFDAcceleration(problem=phys)
   solver = PowerIterationKEigenSolver(problem=phys, acceleration=cmfd,
                                       k_tol=1.0e-8, fission_source_tol=1.0e-6)
   solver.Initialize()
   solver.Execute()

The defaults aggregate about 32 fine cells per coarse cell within each MPI rank and keep up to 16
coarse energy groups. For lattice problems, a pin-resolved coarse mesh converges faster and
does not depend on the partitioning:

.. code-block:: python

   cmfd = CMFDAcceleration(
       problem=phys,
       coarse_mesh={"type": "reactor_lattice", "origin": [-10.71, -10.71],
                    "pitch": [1.26, 1.26], "shape": [17, 17],
                    "axial_edges": [0.0, 2.0, 4.0, 6.0]},
       coarse_groups=16,
   )

Groupsets for CMFD use one sweep per transport update. Set
``inner_linear_method="classic_richardson"``, ``l_max_its=1`` and a small ``l_abs_tol`` on each
groupset, or leave the groupset settings as they are: CMFD sets every groupset to
``sweeps_per_update`` iterations while the solver runs and restores the settings afterwards.

Choosing The Coarse Mesh
========================

``coarse_mesh`` takes a string, which selects a type with its defaults, or a dict with a
``"type"`` key and that type's parameters. Only ``"local_aggregation"``,
``"global_aggregation"`` and ``"identity"`` have defaults and work as strings. The three overlays,
``reactor_lattice``, ``cartesian`` and ``logical_volumes``, need a dict with their geometry.
Unknown types and keys are errors.

``"local_aggregation"`` or ``{"type": "local_aggregation", "size": 32}``
  Connected aggregates of about ``size`` fine cells within each MPI rank. This is the default
  and the general choice for unstructured meshes. Aggregates may contain several materials.
  They follow face connectivity, not axial layers, so on extruded meshes prefer a lattice or
  Cartesian coarse mesh.

``{"type": "global_aggregation", "size": 32}``
  Connected aggregates that may span MPI ranks, which reduces the number of small aggregates at
  rank boundaries. Each coarse cell is owned by the rank holding most of its fine cells, with
  ties going to the lower rank. Other ranks keep membership records for restriction and
  prolongation. It gathers distributed cell and face metadata at setup, so it costs more memory
  and communication than local aggregation. Neither aggregation type repartitions the transport
  mesh.

``{"type": "reactor_lattice", "origin": [x0, y0], "pitch": [px, py], "shape": [nx, ny], "axial_edges": [...]}``
  One coarse cell per face-connected part of the transport cells in each lattice cell and axial
  layer, covering :math:`[x_0,x_0+n_xp_x]\times[y_0,y_0+n_yp_y]`. ``origin`` is the lower-left
  lattice corner, not a pin center. Without ``axial_edges``, each connected column is one coarse
  cell. Transport cells whose centroids lie outside the lattice are rejected.

``{"type": "cartesian", "x_edges": [...], "y_edges": [...], "z_edges": [...]}``
  One coarse cell per face-connected part of the transport cells in each Cartesian box. Each edge
  list is optional and strictly increasing, and at least one is required. A given list must cover every transport-cell centroid along its axis:
  with ``x_edges=[0, 1]``, a centroid at ``x = 1.25`` is an error. An omitted list leaves that
  axis undivided and unrestricted. Use it for nonuniform pitches, symmetry cuts through pins and
  assembly gaps.

``{"type": "logical_volumes", "volumes": [lv, ...]}``
  One coarse cell per connected part of each logical volume. Each transport-cell centroid must
  lie in exactly one volume. Holes and overlaps are rejected. Rectangular logical volumes include
  their boundaries, so do not place a boundary through a cell centroid.

``"identity"``
  One coarse cell per transport cell. It is meant for testing and small problems.

The lattice, Cartesian and logical-volume coarse meshes classify transport cells by centroid,
so they do not depend on the MPI decomposition. Each region gives one coarse cell per
face-connected part of the transport cells in it, so a region in two disconnected parts gives two
coarse cells and an empty region gives none. A coarse cell may span ranks. It is owned by the
rank owning its fine cell with the smallest global id.

Two nonconvex coarse cells can have their centroids at the centroid of their common face.
There is then no diffusion distance across the face, and CMFD rejects the mesh at setup.
CMFD treats a centroid as on the face when its distance from the face centroid is within the
rounding error of the two centroids. This error grows with the coordinate magnitude and with
the number of transport cells in a coarse cell, so far from the origin a small separation can
be indistinguishable from rounding. Moving the coordinate origin closer to the mesh can help.

The lattice and Cartesian coarse meshes have planes, so CMFD checks them against the transport
mesh at setup. Logical volumes have no planes and get neither check. CMFD logs the number of
coarse cells and the number of fine faces between coarse cells that do not lie on a coarse-mesh
plane. A nonzero count means the transport mesh does not conform to the coarse mesh. The coarse
currents are still exact sums of fine-face currents, but the coarse cells have ragged
boundaries. CMFD also warns about intervals narrower than a tenth of the median width along
their axis, which give poorly scaled coarse rows. Merge such an interval into a neighbor.

The coarse mesh sets both the cost of the coarse solve and the convergence rate. Smaller coarse
cells converge in fewer power iterations, down to the limit set by the transport mesh (see
:ref:`cmfd-optically-thick`). A pin-cell coarse mesh with one coarse cell per transport axial
layer is the recommended choice for reactor lattices.

Spatial homogenization
----------------------

CMFD coefficients are homogenized from the constituent fine cells of every
coarse cell, whether the coarse mesh is ``"identity"``, material pure, or
mixed material. For a fine cell :math:`i` and transport group :math:`g`,
define the integrated scalar flux

.. math::

   \Phi_{i,g}=\int_{V_i}\phi_g(\mathbf r)\,dV,
   \qquad
   W_{C,G}=\sum_{i\in C}\sum_{g\in G}\Phi_{i,g},

where :math:`C` is a coarse cell and :math:`G` is a CMFD energy group.
OpenSn collapses a transfer coefficient, such as scattering or production, as

.. math::

   \Sigma^C_{G\leftarrow G'} =
   \frac{\displaystyle\sum_{i\in C}\sum_{g\in G}\sum_{g'\in G'}
   \Sigma^i_{g\leftarrow g'}\Phi_{i,g'}}{W_{C,G'}}.

The removal coefficient uses total interaction minus within-:math:`G`
scattering in the numerator. These signed weights preserve the fine-mesh
reaction, transfer, and production rates of the transport iterate exactly,
including where the scalar flux is negative, so the converged CMFD operator
reproduces the transport balance. No sign or positivity condition is imposed
on the collapsed coefficients; for example, transport-corrected data with a
negative self-scatter are homogenized as given.

The fine cells of :math:`C` that share a material block :math:`m` form one
material region with flux integral
:math:`\Phi_{C,m,g}=\sum_{i\in C,\,m(i)=m}\Phi_{i,g}`. The rates above are
linear in the flux, so they are the same summed over fine cells or over
regions. The magnitudes below are taken after this sum, as
:math:`|\Phi_{C,m,g}|`.

:math:`W_{C,G}` is replaced only when it is non-finite or when the signed fluxes cancel to
roundoff,

.. math::

   |W_{C,G}| \le 64\epsilon \sum_{m\in C}\sum_{g\in G}|\Phi_{C,m,g}| ,

which includes :math:`W_{C,G}=0`. OpenSn then uses the physical volumes
:math:`V_i=\sum_n V_{i,n}` in place of :math:`\Phi_{i,g}` for that coarse group,
and the coarse rates of that group no longer match the transport rates. OpenSn
reports the number of coarse energy groups using this fallback once per
execution. The operator assembled at the start of each solver ``Execute()``,
before any transport iterate exists, uses volume weights throughout.

The diffusion coefficient only sets the interface coupling that the current
correction completes, so it uses the region magnitudes :math:`|\Phi_{C,m,g}|`
(equal to :math:`\Phi_{C,m,g}` wherever that integral is positive), which keeps
it positive. OpenSn first spatially homogenizes the transport cross section for
each fine group, with :math:`\Sigma_{tr,m,g}` that of material :math:`m`,

.. math::

   \overline{\Sigma}_{tr,C,g} =
   \frac{\sum_{m\in C}\Sigma_{tr,m,g}|\Phi_{C,m,g}|}
        {\sum_{m\in C}|\Phi_{C,m,g}|},

forms :math:`D_{C,g}=1/(3\overline{\Sigma}_{tr,C,g})`, and then weights
:math:`D_{C,g}` by :math:`\sum_{m\in C}|\Phi_{C,m,g}|` over the fine groups in
:math:`G`. This order is important: directly averaging material diffusion
coefficients would average the inverse transport cross section and gives a
different result in mixed materials. A group whose homogenized transport cross
section is below the problem option ``dsa_void_sigma_tr`` is void. It instead
weights the diffusion coefficients that the diffusion acceleration methods use
in the materials of the coarse cell, which are ``V/S`` in void groups
(:ref:`theory_dsa_void_diffusion`). Otherwise a homogenized transport cross
section below :math:`10^{-12}` is limited to :math:`10^{-12}`. Each coarse cell
has one diffusion coefficient per coarse group, and both sides of an interface
use it.

Delayed production is included when ``use_precursors=True``. In adjoint mode,
scattering and prompt and delayed production are transposed before
homogenization. The fine-group total cross sections are unchanged, but the
removal coefficient subtracts the within-:math:`G` scattering of the
transposed matrix with the adjoint flux weights. With energy collapse it
therefore differs from the forward removal: in a coarse group of two fine
groups with weights 0.75 and 0.25, a forward transfer of 0.3 from the first
to the second fine group subtracts 0.225, and the transposed transfer
subtracts 0.075. The diffusion coefficient uses the adjoint transport cross
section, which subtracts the P1 in-scatter instead of the P1 out-scatter.

Homogenization is recomputed before every CMFD correction from the
transport iterate of that power iteration. It does not modify the problem's
material cross sections or the fine-mesh transport operator.

Coarse Energy Groups
====================

``coarse_groups`` sets the number of CMFD energy groups. The ``G`` transport groups are split
into consecutive coarse groups of ``ceil(G / coarse_groups)`` groups, with a shorter last group
when that width does not divide ``G``, which can give fewer coarse groups than requested. The
default ``"auto"`` keeps every group when ``G <= 16`` and targets 16 coarse groups otherwise. For
example, 70 groups give 14 coarse groups of 5, and 361 groups give 15 coarse groups of 23 and one
of 16.

Fewer coarse groups make the coarse solve cheaper but couple the spectrum less tightly. On a 3D
assembly with 8 transport groups, 8, 2 and 1 coarse groups converged in 62, 82 and more than 150
updates. Keep at least the default unless the coarse solve dominates the run time.

Convergence
===========

The power iteration solver decides convergence. It requires these tests:

* ``k_tol``: the estimated relative error of k, which is the relative change between power
  iterations divided by ``1 - rho``, with ``rho`` the estimated convergence rate.
* ``fission_source_tol`` (default ``1.0e-6``, ``0`` disables the test): the estimated error of
  the fission-source shape, which is the root-mean-square relative change of the normalized cell
  fission sources divided by ``1 - rho``. Each fissionable cell counts in the mean, but a cell
  whose previous source is not positive adds no change to it.
* ``flux_tol`` (default ``1.0e-6``, ``0`` disables the test): the estimated error of the flux,
  which is the relative L2 change of all flux moments, each iterate divided by its total fission
  production, over all ranks, nodes, groups and moments. The larger of the observed change and
  the change predicted from the previous rate must be below ``(1 - rho) * flux_tol``. With one
  sweep per update, a change can take several updates to reach a fissile group, and until it
  does, k and the cell fission sources do not see it. Fluxes in groups with equal fission rates
  can also be redistributed without changing them. This test catches both, but only in the
  groups and regions that carry a significant part of the norm, since a global L2 norm is
  dominated by the largest fluxes. The final update without acceleration must change this
  normalized flux by at most twice ``flux_tol`` or the round-off level, whichever is larger.

A change below the round-off level, about ``2.2e-14``, also passes its test.

Both k and a global flux norm can settle while individual pin powers still change appreciably.
Leave the cell-source test enabled for results that depend on local fission rates. For a result
in a group or region that carries a small part of the flux, tighten ``flux_tol``: its relative
error can exceed ``flux_tol`` by up to the ratio of the norm of the whole flux to the norm of its
part.
The convergence test is applied once the last three updates were all applied or all skipped,
so that the rate estimate describes one iteration map. An update that follows a change between
applied and skipped corrections never ends the iteration.

``sweeps_per_update`` on the power iteration solver limits the within-group iterations of each
groupset in each across-groupset (AGS) pass. With ``classic_richardson`` an iteration is one
sweep. The PETSc methods make additional sweeps, for the right-hand side and to rebuild the
angular flux, so they sweep more often than the limit. A power iteration makes up to
``max_ags_iterations`` AGS passes, a parameter of the power iteration solver that defaults to 1.
With one pass and ``classic_richardson``, the limit is
the number of sweeps of each groupset between corrections. With ``max_ags_iterations=n`` a
groupset can iterate up to ``n`` times as often. The default is 1, and it gives the fewest total
sweeps. More iterations per update reduce the number of corrections, and so of coarse solves, but
not the number of sweeps. In a scattering medium, 2 iterations per update take 30 to 60 percent
more sweeps than 1 on coarse cells of up to 4 mean free paths, about as many near 8 mean free
paths, and 5 to 10 percent more on thicker cells, in 1D, 2D, and 3D alike. Use more than 1 when
a coarse solve costs about as much as a sweep, or when the power iteration oscillates with 1.

.. _cmfd-optically-thick:

Optically Thick Coarse Cells
============================

With one sweep per update, the power iteration with CMFD converges at a rate that approaches one
as the coarse cells become optically thick. A Fourier analysis of the update, linearized about a
critical infinite medium, gives these rates per update
(``tools/analysis/cmfd_fourier_analysis.py --study keigen`` reproduces them). The sweep uses the
lagged scattering and fission sources, which together have the ratio one at criticality, so the
rates do not depend on the scattering ratio:

.. list-table::
   :header-rows: 1

   * - Coarse-cell thickness (mean free paths)
     - Convergence rate per update
     - Updates per decade of error
   * - 0.5
     - 0.40
     - 2.5
   * - 1
     - 0.58
     - 4.2
   * - 2
     - 0.76
     - 8.4
   * - 3
     - 0.85
     - 14
   * - 5.4
     - 0.93
     - 31
   * - 22
     - 0.993
     - 330

The rate depends on the thickness of the coarse cells and hardly on the number of transport cells in
each. OpenSn's measured rates in infinite media agree with the table to 0.01 from 1 to 16 mean free
paths, for every scattering ratio. The coarse mesh cannot be finer than
the transport mesh, so thick transport cells limit the rate whatever the coarse mesh. After the
first transport update, CMFD estimates each coarse cell's optical thickness along each axis: the
spread of its face centroids along the axis times a transport cross section, :math:`1/(3D)` averaged
with the coarse-group fluxes. It warns once if any coarse cell is thicker than 3 mean free paths,
where 14 or more updates are needed per decade of error, naming the thickest axis and quoting
the rate of the analysis for that thickness. The analysis is for an infinite homogeneous medium,
so the quoted rate indicates the trend, not the rate of the current problem.

The warning also gives the cell size along that axis that keeps the densest of the thick coarse
cells at 2 mean free paths. With one sweep per update, the number of updates more than doubles
each time the coarse cells double in thickness from 2 to 8 mean free paths, from 8 to 20 to 58
per decade of error, in 1D, 2D, and 3D alike, and keeps growing beyond. The remedy is thinner coarse cells, and so
thinner transport cells where the transport cells are as thick as the coarse ones, typically the
axial layers of reactor models. More sweeps per update do not help: they reduce the number of
updates about as much as they add sweeps to each.

.. _cmfd-coarse-linear-solver:

Coarse Linear Solver
====================

CMFD estimates the memory of an LU factorization of the coarse operator with nested-dissection
ordering. If it is at most 1 GiB per MPI rank, CMFD factorizes with SuperLU_DIST or MUMPS, or
with PETSc's own LU on one rank. Otherwise it uses FGMRES with an additive Schwarz
preconditioner and ILU(0) subdomain solves. CMFD logs the choice and the estimate at setup.
Algebraic multigrid is not used: signed transport iterates can make the coarse operator lose the
M-matrix property, and AMG then reports convergence for a wrong solution.

A coarse solve is accepted when its normwise backward error,
:math:`\|b - Ax\|_2 / (\|A\|_F\,\|x\|_2 + \|b\|_2)`, is within the relative tolerance of the
linear solver: the solution is then the exact solution of a system within that relative
tolerance of the coarse one. The norm :math:`\|A\|_F` counts only the rows of the active groups,
those that a fission chain can supply. A solve is also accepted when the norm of its true residual,
:math:`\|b - Ax\|_2`, is within the absolute tolerance of the linear solver, as in PETSc's own
test. The default absolute tolerance, :math:`10^{-200}`, leaves only the backward-error test. A
larger one set with ``petsc_options``, for example ``-ksp_atol 1e-8``, accepts a solve
with residual norm :math:`10^{-9}` whatever its backward error, so choose it below the residual
norms that a solve to the relative tolerance gives. The check uses the true residual, for
iterative and direct solves alike. It does not bound the error of the solution, which can be large for an ill-conditioned
operator. The shifted operator of the coarse eigensolve is nearly singular near convergence, but
the eigensolve uses only the direction of each solution, which a backward stable solve gives
accurately. A solve whose solution and right-hand side have zero norms has no backward error and is
not accepted. A correction whose coarse solve fails is skipped.

``petsc_options`` passes PETSc options to the coarse solver after the automatic choice. They are
given without the options prefix, for example ``petsc_options="-ksp_type fgmres -pc_type asm"``.
The options prefix is the accelerator ``name`` followed by ``_``, ``CMFDAcceleration_`` with the
default name. It identifies the coarse solver in PETSc output and in ``PETSC_OPTIONS``.

On several MPI ranks, a SuperLU_DIST factorization and solve can differ in the last bits from run
to run. ``deterministic_sweeps`` makes only the sweeps reproducible, so CMFD runs with a
SuperLU_DIST coarse solver are not bitwise identical even with that option. Their differences
stay at the round-off level. For bitwise identical runs, set both ``deterministic_sweeps`` and an
iterative coarse solver without a factorization, as in the example above. Setting only
``-ksp_type`` keeps the SuperLU_DIST factorization as the preconditioner.

Multi-Groupset Behavior
=======================

CMFD is one accelerator for the problem, not one per groupset. Each transport update is up to
``max_ags_iterations`` across-groupset passes of the power iteration solver, one by default, with
``sweeps_per_update`` within-group iterations per groupset. CMFD restricts the all-groups scalar
flux to one coarse system, which couples all transport groups whatever the groupsets are, so one
pass per update is enough.

Diagnostics
===========

The outer-iteration log line of the power iteration reports k, its change, the fission-source
change and the sweep count. When a correction is skipped, it adds ``CMFD correction = skipped``
with the reason. With ``verbose_outer_iterations``, the final update without acceleration logs
its changes of k, of the fission source and of the normalized flux, and whether it passed. At setup, CMFD logs the coarse mesh, the coarse groups, the number of coarse
unknowns and the coarse linear solver.

``verbose=True`` adds stable ``CMFD_ACCEL`` lines for the first iterations and every 25th one:

* the coarse-mesh statistics and the coarse-cell optical thickness along each axis,
* a ``CMFD coarse operator`` line with the counts of the operator checks: restricted fluxes that are
  not positive, closures that are not finite, operator entries with the wrong sign for an
  M-matrix, entries of the M-matrix witness :math:`y = A^{-1}\mathbf{1}` or :math:`Ay` that are not
  positive, whether the solve of :math:`Ay = \mathbf{1}` was accepted, and production entries
  that are negative or not finite,
* the operator and transport-current balance residuals,
* per-update correction metrics and the timing of restriction, homogenization, assembly, coarse
  solve, prolongation and transport.

Skipped Corrections
===================

CMFD accelerates the active coarse energy groups, those that a fission chain can supply, directly or
through a chain of scattering transfers. The flux of every other group is zero in the fundamental
mode. For example, if neutrons produce photons and photons cannot produce neutrons, the adjoint flux
of the photon groups is zero. A fissile group that neither fission nor scattering feeds also has zero
flux. An applied correction sets the flux of these groups to zero, so their part of the starting
flux does not delay convergence. The power iteration still tests the full transport solution. If the
cross sections change so that fission supplies such a group, do not continue from this flux (see
:ref:`keigen-starting-flux`).

OpenSn determines the active groups at the start of each solve using the current forward or adjoint
cross sections of all materials on the mesh. The decision is global across MPI ranks and
independent of flux magnitude. A coarse group containing any fine group that a fission chain can
supply is active in every cell. If there is no active group, the problem has no k-eigenvalue, and
the solve stops with an error.

CMFD scales the transport flux of each coarse cell and active group by the ratio of corrected to
uncorrected coarse flux. The partial-current closure divides by the restricted transport fluxes.
CMFD certifies that the coarse problem has a positive fundamental mode only when every active
restricted flux is positive and the coarse operator is an M-matrix. Negative restricted fluxes and partial
currents occur with a discontinuous discretization in optically thick transport cells, for example
in absorbers and in long thin cells. CMFD checks these properties at every update and corrects only
when they hold. The exact coarse solution is then nonnegative, and positive wherever the coarse
operator connects a coarse value to a fission source. The computed solution is that only to the
accuracy of the coarse solves, so CMFD also checks every correction ratio (see
``nonpositive_coarse_ratio`` below). It warns the first time a correction is skipped for
this reason and names the properties that failed, and ``verbose=True`` reports the counts.

CMFD never applies an untrusted correction. A skipped correction keeps the transport update and
its raw k for that power iteration, so the power iteration continues unaccelerated. The reasons
are:

``coarse_operator_not_certified``
  An active restricted transport flux is not positive, or the coarse operator is not shown to be an
  M-matrix, or the coarse production has an entry that is negative or not finite. Refine the transport mesh where its
  cells are optically thick, or use larger coarse cells there.

``coarse_linear_solve_not_converged``
  A coarse linear solve failed: its backward error exceeds the relative tolerance of the linear
  solver, and its residual norm exceeds the absolute tolerance. This includes
  the solve of the M-matrix witness, whose failure leaves the check undecided. Use
  ``petsc_options`` for a stronger solver, or reduce the coarse system with fewer coarse groups or
  larger coarse cells. A solve also fails when the flux is so small that the squares of its
  values underflow, because its norms are then zero. This usually means that the accelerated
  iteration was not converging: k kept changing and the flux shrank with it. A stronger solver
  does not help then. More coarse groups or smaller coarse cells can restore convergence.

``coarse_eigensolve_failed``
  The coarse power iteration broke down, with a coarse fission production or k that is not
  positive and finite, or it did not meet its tolerances within 1000 iterations. It is also not
  attempted when the restricted iterate before the transport update has a coarse fission
  production that is not positive and finite, because its tolerances are then undefined. The
  first case is typical of early updates of adjoint problems, and the second of very slowly
  converging coarse problems. CMFD warns once when the iteration limit is reached.

``nonpositive_coarse_ratio``
  An active coarse solution value is not positive. A certified coarse problem makes the exact solution
  nonnegative, but a value is exactly zero when the coarse operator does not connect it to any
  fission source, for example in a part of the coarse problem that is disconnected from the
  fissile coarse cells. A value can also be negative when the coarse solves are not accurate
  enough to keep the solution nonnegative.

``invalid_k``
  The corrected flux gives a k that is not positive and finite.

``nonfinite_flux``
  A flux moment of the corrected flux, the scalar flux or a higher moment, is not finite. A
  finite negative flux does not skip a correction.

After five consecutive skips CMFD warns that the power iteration proceeds without acceleration.
``CMFDAcceleration.GetNumSkippedCorrections()`` reports the count after a solve.

A skipped correction leaves the power iteration unaccelerated, and an unaccelerated update can
itself fail. A sweep can give non-finite flux moments, which the across-groupset solver detects on
every rank before CMFD runs, with or without acceleration. A finite update can have a fission
production that is zero or negative, for example where thick cells of a discontinuous
discretization give negative fluxes in absorbing regions, and CMFD then reports that it cannot
correct the update. Either way the power iteration stops. It logs the error, reports that it did
not converge (``IsConverged()`` is ``False``), keeps the iterate, the lagged angular fluxes, the
outflow tallies and k of the previous power iteration, sets a stored angular flux to zero because
the failed update overwrote it, and returns normally, so that a script can check the result.

Updates whose correction is skipped are steps of the unaccelerated power iteration. The power
iteration can converge on them once its last three updates were all skipped, the number its
convergence test uses, so a problem whose coarse eigenproblem is never certified, such as one
with a negative restricted transport flux at convergence, converges unaccelerated.

Migrating From Earlier Parameters
=================================

Earlier releases exposed the method's internals as parameters. They were removed, so an input
that sets one of them is rejected:

* ``aggregation_size=n``. Use ``coarse_mesh={"type": t, "size": n}``, with ``t`` the aggregation
  type in use, ``"local_aggregation"`` by default.
* ``group_aggregation_size=s``. Use ``coarse_groups=ceil(G / s)``. This gives the same number of
  coarse groups, but their boundaries can move: with ``G = 7``, ``s = 5`` gave groups of 5 and 2,
  and ``coarse_groups=2`` gives 4 and 3. Iteration counts can then change.
* ``update_wgs_max_its=n``. Use ``sweeps_per_update=n`` on the power iteration solver.
* ``allow_mixed_material_aggregation``. Aggregates may always contain several materials, where
  earlier releases kept each aggregate within one mesh block by default, so the default
  aggregates and the iteration counts change.
* ``current_closure``. CMFD always uses the partial-current closure.
* ``relaxation``. Corrections are unrelaxed.
* ``inactive_iterations``. CMFD corrects every update.
* ``balance_residual_tolerance``. Use ``fission_source_tol`` on the power iteration solver.
* ``coarse_solver_policy``, ``coarse_direct_solve_threshold``, ``l_abs_tol``, ``l_rel_tol`` and
  ``max_iters``. Configure the coarse linear solver with ``petsc_options`` instead.
* ``pi_max_its``, ``pi_k_tol`` and ``pi_phi_tol``. CMFD converges the coarse eigenproblem itself.
* ``update_wgs_abs_tol``, ``correction_max_attempts`` and ``correction_min_damping``. Remove them.

Results change only through the iterative path: a converged solution is the same. Iteration
counts change, mostly downward, because corrections are now unrelaxed and the coarse eigensolve
is converged.

Supported Scope And Limitations
===============================

CMFD supports one or more groupsets, AAH and CBC sweeps on the host and on GPUs, all the coarse
meshes above, reflecting and non-reflecting boundaries, delayed neutrons, adjoint problems,
transport with any scattering order, and problems that solve fewer groups than their cross
sections hold, whose transfers from the groups left out are ignored as in the transport sweep. CMFD itself accelerates the scalar-flux balance.

Current limitations:

* CMFD works with :py:class:`pyopensn.solver.PowerIterationKEigenSolver`, not
  :py:class:`pyopensn.solver.NonLinearKEigenSolver`.
* CMFD is not supported in 1D spherical geometry. The coarse balance uses cell volumes and face
  areas, and in 1D spherical geometry the face areas are spherical while the volumes are slab
  lengths. RZ geometry is supported.
* The angular quadrature of every groupset must integrate the spherical harmonics of the
  scattering source over the unit sphere exactly, through the scattering order of that source,
  the smaller of the scattering orders of the cross sections and of the quadrature. Transport
  truncates the scattering source to the quadrature's order, with a warning, so higher
  cross-section moments do not enter the check. The coarse balance models scattering with the zeroth moment only, and it is the
  restriction of the transport balance only when the angular integral of the discrete source is
  its zeroth moment. A quadrature that aliases a harmonic, for example a product quadrature with
  one polar level per hemisphere and scattering order 4 or more, adds that moment's scattering
  source to the transport balance, and CMFD would converge to another eigenvalue. Setup rejects
  such a quadrature. Increase its polar order or reduce its scattering order. A quadrature that
  aliases only the higher moments of the moment-to-discrete map, which OpenSn warns about, is
  accepted, because the scalar-flux balance does not see them.
* The coarse solve runs on the host with PETSc.
* Each accepted correction scales the flux moments, saved directions and face outflows
  in each cell and energy group. Lagged incoming fluxes use the receiving cell's ratio.
