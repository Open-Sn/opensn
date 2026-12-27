=========
Groupsets
=========

Groupsets are the bridge between the energy-group structure and the transport
iteration strategy. Each groupset:

* covers a contiguous range of energy groups,
* selects an angular quadrature,
* selects the inner linear iteration method for that range,
* controls angle aggregation for that range,
* optionally enables WGDSA and TGDSA for that range.

This section explains what groupsets are, how to write them, when one groupset
is enough, and when a multi-groupset split makes sense.

Overview
========

A groupset answers the question:

"How should OpenSn sweep and iterate this subset of energy groups?"

The main groupset fields exposed in the Python API are:

* ``groups_from_to``
* ``angular_quadrature``
* ``angle_aggregation_type``
* ``inner_linear_method``
* ``l_abs_tol``
* ``l_max_its``
* ``gmres_restart_interval``
* ``allow_cycles``
* ``apply_wgdsa``
* ``wgdsa_l_abs_tol``
* ``wgdsa_l_max_its``
* ``wgdsa_verbose``
* ``wgdsa_petsc_options``
* ``wgdsa_solver_policy``
* ``wgdsa_direct_solve_threshold``
* ``wgdsa_boundary_closure``
* ``wgdsa_h_perp_convention``
* ``apply_tgdsa``
* ``tgdsa_l_abs_tol``
* ``tgdsa_l_max_its``
* ``tgdsa_verbose``
* ``tgdsa_petsc_options``
* ``tgdsa_solver_policy``
* ``tgdsa_direct_solve_threshold``
* ``tgdsa_boundary_closure``
* ``tgdsa_h_perp_convention``

The simplest valid pattern is one groupset covering all groups:

.. code-block:: python

   groupsets = [
       {
           "groups_from_to": (0, num_groups - 1),
           "angular_quadrature": quadrature,
       }
   ]

.. note::

   If you are not sure how to start, start here. One groupset for all groups is
   still the safest first configuration for most problems.

What a Groupset Does
====================

A groupset defines the local transport-iteration behavior for a contiguous
energy-group range.

Conceptually, it bundles together:

* the group range,
* the angular discretization,
* the inner transport iteration,
* optional angle aggregation behavior,
* optional diffusion synthetic acceleration.

That is why groupsets belong to the problem definition rather than to the outer
solver object. They describe how the transport problem is partitioned in energy
and how each energy range is swept and iterated.

.. note::

   A useful mental model is:

   * the problem defines the physical model,
   * the groupsets define how that model is partitioned and iterated in energy,
   * the solver defines the outer algorithm that drives the whole calculation.

Required Core Fields
====================

``groups_from_to``
------------------

``groups_from_to`` is required. It defines the first and last global group
index in the groupset:

.. code-block:: python

   "groups_from_to": (0, 19)

This means the groupset contains groups 0 through 19, inclusive.

Important rules:

* each groupset covers a contiguous energy range,
* groupsets should cover the intended group structure without overlap,
* groups within a groupset should be ordered from high energy to low energy,
* groupsets themselves should also be ordered from high energy to low energy.

``angular_quadrature``
----------------------

``angular_quadrature`` is also required. It defines the angular quadrature used
for the groupset.

Groupsets sharing a quadrature object must use the same angle aggregation type
and ``allow_cycles`` value. For CBC, use the same ordered groupset ranges,
quadrature sharing pattern, angular directions in index order, and sweep
options on all ranks.

Example:

.. code-block:: python

   "angular_quadrature": GLCProductQuadrature3DXYZ(
       n_polar=4,
       n_azimuthal=8,
       scattering_order=1,
   )

The quadrature determines:

* the discrete directions,
* the direction weights,
* the moment operators used with those directions.

All groupsets must use the same scattering order, and their quadratures must
list the same spherical harmonics :math:`(\ell,m)` in the same order. Their
directions and weights may differ. A Galerkin rule can select fewer harmonics
than another rule with the same scattering order, or order them differently.
Compare ``GetMomentToHarmonicsIndexMap()`` of the quadratures if OpenSn
rejects a combination.

See :doc:`angular_quadratures` for the quadrature families and selection rules.

Writing a Minimal Groupset
==========================

A minimal practical groupset often looks like:

.. code-block:: python

   groupsets = [
       {
           "groups_from_to": (0, num_groups - 1),
           "angular_quadrature": quadrature,
           "inner_linear_method": "petsc_gmres",
           "l_abs_tol": 1.0e-6,
           "l_max_its": 200,
       }
   ]

This is a good starting point because it:

* keeps all groups together,
* uses one quadrature,
* makes the inner iteration choices explicit.

Common Optional Groupset Controls
=================================

Angle aggregation
-----------------

The angle-aggregation keyword is:

* ``angle_aggregation_type``

Supported aggregation types exposed in OpenSn are:

* ``"polar"``
* ``"single"`` (default)
* ``"azimuthal"``
* ``"quadrant"``
* ``"octant"``

Example:

.. code-block:: python

   {
       "groups_from_to": (0, num_groups - 1),
       "angular_quadrature": quadrature,
       "angle_aggregation_type": "single",
   }

Practical interpretation:

* ``"single"`` keeps the angle treatment as simple as possible,
* ``"polar"`` is a structured/product-quadrature-oriented choice,
* ``"azimuthal"`` is available when azimuthal grouping is a better fit for the
  chosen curvilinear workflow,
* ``"quadrant"`` combines all directions with the same x/y signs into four
  angle sets on a 2D Cartesian orthogonal mesh, and
* ``"octant"`` combines all directions with the same x/y/z signs into eight
  angle sets on a 3D Cartesian orthogonal mesh.

``"quadrant"`` and ``"octant"`` give the same solution as ``"single"``, up to
iteration tolerance and rounding, and usually sweep faster with less memory.

.. note::

   Angle aggregation is not just a performance knob. It is a sweep-organization
   choice that must remain compatible with both the mesh and the quadrature.
   In particular, fully unstructured 3D meshes require
   ``angle_aggregation_type="single"``, the default.

   Quadrant and octant aggregation require a mesh from
   ``OrthogonalMeshGenerator`` and a quadrature whose directions all lie
   strictly inside one quadrant or octant: :math:`\Omega_x \neq 0` and
   :math:`\Omega_y \neq 0` for ``"quadrant"``, and also :math:`\Omega_z \neq 0`
   for ``"octant"``. This rules out Lebedev quadratures, which include
   directions along the coordinate axes.

   See :doc:`angular_quadratures` for the detailed compatibility rules between
   quadrature family, mesh type, and aggregation type.

Inner linear method
-------------------

The groupset field ``inner_linear_method`` selects the transport inner solver
for that groupset.

Supported values are:

* ``"classic_richardson"``
* ``"petsc_richardson"``
* ``"petsc_gmres"``
* ``"petsc_fgmres"``
* ``"petsc_bicgstab"``

Example:

.. code-block:: python

   {
       "groups_from_to": (0, num_groups - 1),
       "angular_quadrature": quadrature,
       "inner_linear_method": "petsc_gmres",
       "l_abs_tol": 1.0e-6,
       "l_max_its": 200,
       "gmres_restart_interval": 30,
   }

These methods are described in detail in :doc:`iterative_methods`. The main
point here is that the choice is made per groupset.

Core inner-solver controls
~~~~~~~~~~~~~~~~~~~~~~~~~~

The main groupset-level inner controls are:

* ``l_abs_tol``: inner linear absolute tolerance
* ``l_max_its``: maximum inner iterations
* ``gmres_restart_interval``: GMRES restart interval when GMRES is used; it
  also controls how many Krylov vectors are retained before restart and
  therefore affects memory usage

These settings belong together. The method and the tolerances should be chosen
as one configuration, not as unrelated toggles.

.. note::

   Inner tolerances should generally be tighter than the outer tolerances. A
   loose inner solve can make outer iteration look worse than it really is.

.. warning::

   Be deliberate with ``gmres_restart_interval``. Larger values can help some
   hard problems, but GMRES retains more Krylov vectors between restarts as the
   interval grows. On large transport solves this can consume substantial
   memory.

Groupsets are solved one at a time. In a problem with more than one groupset,
each groupset's inner solver frees its Krylov vectors and its other storage
after each solve and allocates them again at its next solve, so only the
groupset being solved holds this storage. A problem with a single groupset
keeps it from one solve to the next. The inner solver saves and restores only
its groupset's part of the source moments, so this storage is the size of the
groupset, not of the whole problem. The across-groupset solver keeps a copy of
the previous scalar flux of all groups only when it measures the change between
passes: with more than one groupset, or when more than one pass is allowed.

Allowing cycles
---------------

``allow_cycles`` controls whether the sweep construction is allowed to break
cyclic dependencies where the chosen sweep path supports that behavior.
The default is ``True``. CBC rejects cell cycles during setup when
``allow_cycles=False``. With an acyclic global cell graph, it needs no spatial
cuts even if rank dependencies are cyclic.

Most users will not need to set this field explicitly, but it belongs to the
groupset because it is part of the transport-sweep behavior for that energy
range.

.. note::

   This is not a routine tuning knob for most users. If you are not dealing
   with sweep-cycle behavior explicitly, leave it at the default.

WGDSA and TGDSA
---------------

Within-Group Diffusion Synthetic Acceleration (WGDSA) and Two-Grid Diffusion
Synthetic Acceleration (TGDSA) are auxiliary solves added to the groupset
transport iteration. Their purpose is to reduce the number of transport
iterations needed for convergence.

The transport sweep is still the main operator. Acceleration does not replace
the transport solve. Instead, it adds a lower-order correction that helps the
iteration converge faster when the unaccelerated transport iteration would
otherwise converge very slowly.

The most common reason that acceleration is needed is diffusive behavior. In
optically thick, strongly scattering problems, ordinary source iteration can
converge very slowly because the remaining error behaves like a low-order,
slowly decaying diffusive mode.

DSA attacks that slow mode by solving an auxiliary diffusion problem for a
correction to the scalar flux. That correction is then projected back into the
transport iteration.

In OpenSn, the DSA paths exposed at the groupset level act on the zeroth moment
of the flux, not on the full angular flux.

WGDSA and TGDSA are enabled per groupset:

* ``apply_wgdsa``
* ``apply_tgdsa``

with associated controls:

* ``wgdsa_l_abs_tol``
* ``wgdsa_l_max_its``
* ``wgdsa_verbose``
* ``wgdsa_petsc_options``
* ``wgdsa_solver_policy``
* ``wgdsa_direct_solve_threshold``
* ``wgdsa_boundary_closure``
* ``wgdsa_h_perp_convention``
* ``tgdsa_l_abs_tol``
* ``tgdsa_l_max_its``
* ``tgdsa_verbose``
* ``tgdsa_petsc_options``
* ``tgdsa_solver_policy``
* ``tgdsa_direct_solve_threshold``
* ``tgdsa_boundary_closure``
* ``tgdsa_h_perp_convention``

``apply_wgdsa``
~~~~~~~~~~~~~~~

For WGDSA, the idea is:

* perform the transport iteration for the groupset,
* for each group of the groupset, take the change of its within-group
  scattering source over that iteration as the source of a one-group diffusion
  problem,
* add the diffusion solution, the correction, to the group's scalar flux.

WGDSA acts on one groupset at a time. After each iteration of a groupset, it
corrects all groups of that groupset with one diffusion solve. That diffusion
system is block diagonal in energy. Each group has its own diffusion
coefficient and removal cross section, and the groups are not coupled. WGDSA
therefore accelerates within-group scattering. The scattering between the groups
of the groupset is lagged by the groupset iteration as well, and the error
mode it couples is the target of TGDSA. See :doc:`../theory/iterative` for the
equations.

With ``wgdsa_energy_coupling``, WGDSA instead solves one diffusion problem per
group, from the highest energy down. The source of each group is the change of
the scattering into it from every group of the groupset, plus the in-groupset
downscatter of the corrections of the groups above it, so the corrections are
coupled in energy like the sweep. The uncoupled correction lets an error pass
down a chain of strongly scattering groups one group per iteration, and the
energy coupling removes that error. It helps most where groups scatter strongly
both within themselves and into the groups below, as in fast-neutron shields of
steel, copper, or tungsten, where it can halve the number of iterations. Each
group has its own diffusion system (see ``wgdsa_solver_policy`` below).
Upscatter of the corrections is not included, so groupsets that are slow
because of thermal upscatter gain less. With energy coupling, check whether
TGDSA still reduces the number of iterations before keeping it.

A groupset that contains charged-particle groups with ``csda_enabled`` always
uses the energy-coupled form. The source of each group then also contains the
CSDA slowing-down of the corrections of the groups above it (see :doc:`csda`).

This is most useful when the groups of the groupset scatter strongly within
themselves in optically thick regions. If source iteration of the groupset is
slow because of such scattering, WGDSA is often the first DSA option to think
about.

The main WGDSA controls are:

* ``wgdsa_energy_coupling``
* ``wgdsa_l_abs_tol``
* ``wgdsa_l_max_its``
* ``wgdsa_verbose``
* ``wgdsa_petsc_options``
* ``wgdsa_solver_policy``
* ``wgdsa_direct_solve_threshold``
* ``wgdsa_boundary_closure``
* ``wgdsa_h_perp_convention``

``wgdsa_solver_policy`` controls the PETSc solver setup for the WGDSA diffusion
correction. ``"auto"`` uses a direct PETSc LU solve when the problem runs on one
MPI process and the global WGDSA diffusion unknown count is at or below
``wgdsa_direct_solve_threshold``, and an iterative solve otherwise. All groups
of the groupset are solved in one system, so the unknown count is the number of
spatial nodes times the number of groups in the groupset. With
``wgdsa_energy_coupling``, or in a groupset with charged-particle groups and
``csda_enabled``, each group has its own system, and the count is that of one
group. On one MPI process, ``"auto"`` can then factor every group of the
groupset. In 3D, that setup can cost more than the iterative solve, so compare
with ``"iterative"``. The iterative solve
is conjugate gradients preconditioned by BoomerAMG. It stops when the residual,
relative to the norm of the right-hand side, is below ``wgdsa_l_abs_tol``, or
after ``wgdsa_l_max_its`` iterations. The direct solve ignores both.
``"direct"`` and ``"iterative"`` force those paths. On more than one MPI
process, ``"direct"`` requires a PETSc build with a parallel LU package.
``"petsc_options"`` lets ``wgdsa_petsc_options`` define the KSP/PC setup. The
default threshold is ``20000`` global unknowns.

OpenSn passes ``wgdsa_petsc_options`` to the groupset's WGDSA solver with
every policy. The options are given without the options prefix, which OpenSn
adds: ``"-ksp_type gmres -pc_type gamg"`` selects GMRES preconditioned by GAMG.
With ``wgdsa_energy_coupling``, or with ``csda_enabled`` and charged-particle
groups in the groupset, WGDSA uses one solver per group, and the options apply
to each. ``-help`` lists the options that the solver reads. ``-ksp_rtol`` and
``-ksp_max_it`` replace the tolerance and iteration limit that
``wgdsa_l_abs_tol`` and ``wgdsa_l_max_its`` set, and ``-ksp_atol`` adds an
absolute tolerance. This holds for options given in ``wgdsa_petsc_options``, in
``PETSC_OPTIONS`` or in a ``.petscrc`` file.

The options prefix of a WGDSA solver is the problem ``name``, ``_gs``, the
groupset index, and ``_wgdsa_``. The groupset index is the position of the
groupset in ``groupsets``, starting at 0. With one solver per group, ``g``, the
global group index and ``_`` follow. For a problem with the default name, the
WGDSA solver of the second groupset has the prefix
``DiscreteOrdinatesProblem_gs1_wgdsa_``, and the solver of group 4 in it has
``DiscreteOrdinatesProblem_gs1_wgdsa_g4_``. The prefix identifies the solver in
PETSc output, such as that of ``-ksp_view``, and in ``PETSC_OPTIONS`` and the
``.petscrc`` files, whose options apply to every solver with that prefix. The
groupset options take precedence over them.

The WGDSA solvers share the OpenSn communicator. Each has its own matrix and
preconditioner. On one MPI rank, the direct solve uses PETSc's own LU
factorization.

PETSc versions before 3.25.6 free the SuperLU_DIST process grid of a second
factorization on a communicator twice. With such a PETSc built with
SuperLU_DIST, a solver that can factor its matrix gets a communicator of its
own. On more than one rank, that is a solver with the ``"direct"`` or
``"petsc_options"`` policy and one whose options, including those of
``PETSC_OPTIONS`` and the ``.petscrc`` files, set ``-ksp_type`` or
``-pc_type``. On one rank, it is only such a solver whose options select
SuperLU_DIST. An MPI implementation supports a limited number of communicators,
so with one solver per group and many groups, such solvers can exhaust them
even on a few ranks.

Each solver puts its options in the PETSc options database only while
it sets up or solves, so they do not reach the solvers of a later problem with
the same name, which have the same prefix. PETSc objects that the solver creates,
such as the block solvers of ``pc_type bjacobi`` and direct solver packages, read
the options too.

``wgdsa_boundary_closure`` sets the boundary condition of the diffusion
correction on every boundary where the incoming angular flux is prescribed
(``"vacuum"``, ``"isotropic"`` and ``"arbitrary"``): the incoming flux is the
same at every iteration, so its error is zero and all three are vacuum
boundaries for the correction. ``"marshak"`` imposes the natural
Marshak condition :math:`\tfrac14\delta + \tfrac12 D\,\partial_n\delta = 0`,
which adds :math:`\tfrac12\int_f \delta\, v` on the face and needs no penalty.
``"dirichlet"`` (OpenSn's original treatment) imposes a zero correction weakly
through the interior-penalty boundary term; under mesh refinement it limits the
SI+DSA spectral radius to about 0.5 on bounded domains, which the Marshak
condition removes. On boundary cells many mean free paths thick the roles
reverse: the transport error vanishes across most of such a cell, which a zero
correction matches, while the Marshak condition leaves a boundary mode with a
spectral radius near 0.47. ``"closure_r"`` (the default) combines the two
strengths, blending two transport-consistent forms face by face,

.. math::

   \beta_f (1 + \theta_f) \int_f \delta\, v
   - \frac{1 - \theta_f}{2} \int_f D\,(\partial_n \delta\, v + \partial_n v\, \delta),

with :math:`\beta_f = \tfrac12 \sum_d w_d |\Omega_d \cdot n_f| / \sum_d w_d` the half-range
moment of the groupset's quadrature. On thin boundary cells
(:math:`\theta_f = 1`) the face term is :math:`2\beta_f \int_f \delta\, v`, the
Marshak condition written with the partial current of the groupset's quadrature
(for an isotropic flux the discrete outgoing current is :math:`\beta_f\phi`,
against :math:`\phi/4` with exact angular integration), so that it matches the
leakage of the discrete sweep. It equals the analytic Marshak term
:math:`\tfrac12 \int_f \delta\, v` only when :math:`\beta_f = 1/4`:
:math:`\beta_f` is 0.253 to 0.261 for GLC product quadratures with four polar
angles and :math:`1/(2\sqrt{3}) \approx 0.289` for an :math:`S_2` slab
quadrature. On cells many mean free paths thick :math:`\theta_f \to 0` gives
the half-range transport form, whose
leakage coefficient matches the transport sweep. The blend is
:math:`\theta_f = \max(\min(1, (s_0/\tau_f)^2), \theta_{coer})` with
:math:`s_0 = 1.5` and :math:`\tau_f = h_f/(3D)` for the diffusion coefficient
:math:`D` used by the correction. Take :math:`\tau_f = \infty` if :math:`D \le 0`.
The length :math:`h_f` is the uncapped face-dependent orthogonal length,
independent of the penalty length convention. The floor :math:`\theta_{coer}`
uses the cell matrices and a safety factor to keep the operator positive definite.

WGDSA uses the group diffusion coefficient, including the P1 transport
correction. In void groups it uses the material coefficient described in
:ref:`theory_dsa_void_diffusion`. TGDSA uses the diffusion coefficient
collapsed with its two-grid spectrum. Both include time absorption when
applicable. With ``"closure_r"`` the floor of the interior penalty is
:math:`\beta_f` of each face instead of 1/4.
``"marshak"`` is the simpler condition: it converges at the same rate as
``"closure_r"`` when every boundary cell is thin, and can save one or two
iterations on boundary cells 2 to 3 mean free paths thick, where the blend lies
between its two forms.
Reflecting boundaries are treated as zero-current (Neumann) boundaries. Of a
pair of opposing reflecting boundaries, the sweep lags the incoming angular
flux of one. In 1D spherical geometry it lags that of the reflecting outer
surface. On such a boundary WGDSA instead imposes the inward partial current of
the change of the lagged flux over the sweep, the part of the error the sweep
has not yet reflected. TGDSA keeps the zero-current condition.
``tgdsa_boundary_closure`` does for TGDSA what ``wgdsa_boundary_closure`` does
for WGDSA.

``wgdsa_h_perp_convention`` sets the penalty length :math:`h_\perp` of the MIP
diffusion operator (penalty ``penalty_factor`` :math:`D/h_\perp` per face,
averaged over the two cells of an interior face). ``"face_side"`` (the default)
uses the face-dependent orthogonal projection of Turcksin and Ragusa
(:math:`3V/A_f` on tetrahedra, :math:`V/A_f` on hexahedra and quadrilaterals,
:math:`2V/A_f` on triangles, :math:`2dV/S` on other cells), capped by four
times the smallest height of the face's PWLD side simplices (the triangles or
tetrahedra between the face, its centroid and the cell centroid), with an extra
factor 2 on interior and boundary faces. PWLD is linear on each side simplex, so
the side height bounds the discrete trace inequality exactly. The cap leaves the
penalty unchanged on tetrahedra (where it equals the face length) and cubes
(where it is twice the face length); on a face with a skinny side simplex
(slivers, near-degenerate quadrilaterals and hexahedra) it raises the penalty to
what the trace inequality requires, which keeps the operator positive definite
where the uncapped lengths make it indefinite and DSA diverge. ``"cell"``
(OpenSn's original treatment) uses the cell-wide lengths :math:`3V/S`
(tetrahedra) and :math:`V/S` (hexahedra), :math:`S` the total surface of the
cell, with the extra factor 2 on polyhedra, and the face-dependent polygon
lengths without it. On a cube of side :math:`a` the two lengths are :math:`a/6`
(``"cell"``) and :math:`a` (``"face_side"``) with the same factor 2, so when the
penalty floor is inactive the ``"cell"`` penalty is six times the
``"face_side"`` one, which slows DSA on cells a few mean free paths thick. On
polygons the ``"cell"`` penalty is half the ``"face_side"`` one and can make the
operator indefinite on strongly distorted cells; ``"face_side"`` applies the
factor 2 to polygons for uniformity with polyhedra and a larger stability
margin. ``tgdsa_h_perp_convention`` does the same for TGDSA.

``apply_tgdsa``
~~~~~~~~~~~~~~~

For TGDSA, the idea is similar, but the correction is built from a two-grid 
style thermal or low-energy collapse rather than from the full multigroup
structure directly. This is intended to accelerate the slow low-energy diffusive
behavior that is common in thermalized systems.

In practice, TGDSA is the more specialized option. It is usually considered
when the lower-energy part of the problem exhibits the classic slow diffusive
convergence behavior and a plain within-group correction is not the whole
story.

The main TGDSA controls are:

* ``tgdsa_l_abs_tol``
* ``tgdsa_l_max_its``
* ``tgdsa_verbose``
* ``tgdsa_petsc_options``
* ``tgdsa_solver_policy``
* ``tgdsa_direct_solve_threshold``
* ``tgdsa_boundary_closure``
* ``tgdsa_h_perp_convention``

``tgdsa_solver_policy``, ``tgdsa_direct_solve_threshold``, ``tgdsa_l_abs_tol``,
``tgdsa_l_max_its`` and ``tgdsa_petsc_options`` have the same meaning for the
TGDSA diffusion correction solve that the corresponding WGDSA options have for
WGDSA. The options prefix of the TGDSA solver is the problem ``name``, ``_gs``,
the groupset index, and ``_tgdsa_``. The TGDSA system has one unknown per
spatial node, whatever the number of groups. The default threshold is ``20000``
global unknowns.

TGDSA follows the two-grid method of :cite:t:`gs-adams1993two` in the Jacobi
form of :cite:t:`gs-ragusa_hanus_TG_2020`. Each groupset iteration lags the
scattering between groups. The slowest error mode of that iteration in an infinite medium is flat in space
with a fixed energy shape :math:`\xi_g`, the eigenvector of the largest
eigenvalue of the infinite-medium iteration matrix. TGDSA solves one
energy-collapsed diffusion problem for the amplitude of that mode and adds
:math:`\xi_g` times the amplitude to each group's scalar flux. The spectrum, the
collapsed diffusion coefficient, and the collapsed absorption cross section are
computed per material when the groupset is initialized, assuming converged
within-group scattering. TGDSA does not accelerate within-group scattering, so
use it with WGDSA (recommended) when within-group scattering is strong.

TGDSA removes only the slowest error mode, which has a single energy shape. In
problems with many thermal groups this mode dominates and TGDSA is very
effective. With few groups and strong scattering both up and down in energy,
the Jacobi iteration can also have an error mode that alternates in sign
between groups and decays just as slowly; TGDSA does not specifically remove
that mode. For
example, with two groups coupled by downscatter and upscatter, the Jacobi
iteration matrix has eigenvalues :math:`\pm\rho`.

TGDSA requires a groupset with at least two groups; it is rejected for a
single-group groupset. A material whose scattering between the groups of the
groupset has no cycle has no slow two-grid mode. This includes a material with
no scattering between the groups, and one with downscatter only or upscatter
only. For such a material a flat two-grid spectrum is used and a warning is
printed. TGDSA is not supported with CSDA.

.. _groupsets_choosing_dsa:

Choosing WGDSA, TGDSA, or both
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

WGDSA and TGDSA correct different parts of the iteration error of a groupset.
They are not alternatives to each other.

* WGDSA corrects the error of within-group scattering. It helps when groups
  scatter strongly within themselves, with :math:`\sigma_{s,g\to g}/\sigma_{t,g}`
  close to one, in regions many mean free paths thick. It works in any
  groupset, including one with a single group.
* TGDSA corrects the error that scattering between the groups of a groupset
  carries around a cycle of groups. In practice the cycle is thermal
  upscattering: a group scatters up to a higher-energy group, which scatters
  back down. TGDSA needs a groupset of at least two groups that contains such a
  cycle. In a groupset with downscatter only, it has no error mode to correct.

Either can be used alone, and the two can be used together. Neither changes the
converged solution. As a rule:

* use WGDSA alone in groupsets without upscatter, such as fast groups, and in
  single-group groupsets,
* use TGDSA alone in an upscattering groupset whose groups do not scatter
  strongly within themselves,
* use both in an upscattering groupset of a strongly scattering moderator, such
  as water, polyethylene or graphite. This is the usual choice for thermal
  groups.

TGDSA computes its spectrum as if within-group scattering were converged, and
it leaves the within-group error to the transport iteration. WGDSA removes that
error, so the two combine well. Which of the two removes more iterations
depends on the material. Strong upscatter between the thermal groups favors
TGDSA. Strong within-group scattering in every group favors WGDSA. Together they
need the fewest iterations.

The two also differ in cost. The TGDSA diffusion problem has one unknown per
spatial node. The WGDSA diffusion problem has one unknown per spatial node and
group of the groupset. With many groups on a small mesh, the WGDSA solve can
cost more than the sweep it accompanies, and it can then save fewer seconds
than it saves iterations.

With a Krylov inner method, both corrections act as the preconditioner, and the
same choices apply. In a thermal groupset of few groups with strong scattering
both up and down in energy, also note the limitation of TGDSA described under
``apply_tgdsa`` above.

Groupset structure with TGDSA
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The groups of one groupset are iterated together. Every iteration sweeps all of
them, and the scattering between them is lagged by one iteration. The groupsets
themselves are solved in order by the across-groupset (AGS) iteration, each with
the latest fluxes of the groupsets before it. The AGS iteration is not
accelerated.

TGDSA corrects only the scattering between groups of the same groupset. Keep
every upscatter cycle inside one groupset. The groupset with TGDSA must start at
or above the highest-energy group that receives upscatter, that is, at a group
index no larger than the smallest index of any group that receives upscatter.
If upscatter crosses a groupset boundary, the AGS iteration carries that
coupling without acceleration and converges slowly.

With every upscatter cycle in one groupset, two layouts work well.

* **One groupset for all groups.** This is the simplest layout. The two-grid
  spectrum is zero in every group that scattering from the upscattering groups
  does not reach, so TGDSA corrects only the thermal groups. Every iteration
  still sweeps the fast groups, although they converge in fewer iterations than
  the thermal ones.
* **A fast groupset and a thermal groupset.** The fast groupset holds the groups
  above the upscatter range, and the thermal groupset holds the rest. No
  neutron scatters from the thermal groupset into the fast one, so the fast
  groupset converges once. In a fixed-source problem without fission, no
  groupset then feeds one solved before it, and the AGS iteration stops after
  the first pass in which every groupset converges. The thermal
  iterations no longer sweep the fast groups. This usually reduces the total
  work, and each groupset's Krylov vectors are smaller. Give the fast groupset
  WGDSA if its groups scatter strongly within themselves, as in hydrogenous
  materials, and the thermal groupset WGDSA and TGDSA.

The second layout is the one to prefer for large group structures. Keep its
AGS tolerance consistent with the inner tolerances (see
:ref:`iterative_ags_tolerance`).

.. _groupsets_dsa_lagged_fluxes:

DSA with lagged angular fluxes and time dependence
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Some incoming angular fluxes are lagged by one iteration and carried as
additional unknowns of the groupset iteration: those on opposing reflecting
boundaries, and those where the sweep breaks a cyclic dependency. ``AAH`` breaks
cycles within a partition and between partitions, and ``CBC`` breaks cycles
between cells. Cycles between partitions occur on
several ranks even for orthogonal meshes. The DSA scalar-flux correction is
applied to all of these lagged angular fluxes as well (as an isotropic
correction evaluated at the face node that reads the lagged value). Without it,
the uncorrected lagged error re-enters on the next sweep and source iteration
with DSA can diverge in highly scattering media; with it, WGDSA and TGDSA remain
effective for both Richardson and Krylov inner solvers. WGDSA also takes the
change of every lagged angular flux over the sweep as a source of its
correction (the inward partial current on the face that reads it), which keeps
it effective in optically thin problems with sweep cycles. TGDSA does not. On
reflecting boundaries, WGDSA also corrects the lagged flux with a term
proportional to that current (see :doc:`../theory/iterative`).

These corrections reduce the error of the lagged fluxes but do not remove it. A
graph partitioner such as ParMETIS, the default, usually produces subdomains
that depend on each other in a cycle for some sweep directions. ``AAH`` orders
whole subdomains, so it lags angular fluxes between them. When the cells are
optically thin and scattering is strong, an inner solve with WGDSA can then take
more iterations on several ranks than on one. The converged solution is the
same. To reduce or remove the lagging between ranks, use one of these settings:

* ``sweep_type="CBC"`` orders the cells instead of the subdomains. It lags no
  angular flux between cells unless the cells themselves form a cycle, which can
  happen on distorted meshes. It then lags the flux on some faces of that cycle,
  within a rank or between ranks. CBC does not support CSDA.
* On an orthogonal mesh, a
  :py:class:`pyopensn.mesh.KBAGraphPartitioner` with one cellset per rank gives
  subdomains without cyclic dependencies, so ``AAH`` lags no angular flux
  between ranks.

The solver log reports the number of lagged angular fluxes of each groupset as
``lagged_unknowns``. This number includes those of opposing reflecting
boundaries.

In time-dependent problems the diffusion operators include the time
absorption :math:`1/(v\theta\Delta t)` of the transport operator and are rebuilt
when the time step or :math:`\theta` changes (see
:doc:`../theory/time_discretization`).

When to think about DSA
~~~~~~~~~~~~~~~~~~~~~~~

DSA is most worth considering when:

* the problem is optically thick,
* scattering is strong,
* the inner groupset solve converges, but very slowly,
* the slow behavior looks diffusive.

DSA is usually less useful as a first response to every difficult problem. If
the groupset split is poor, the quadrature/aggregation combination is invalid,
or the tolerances are inconsistent, adding DSA may only hide the actual setup
problem.

These are groupset-level algorithm choices, not problem-wide switches.

.. note::

   DSA is usually something to add after the baseline groupset is already
   understood. If a problem is not converging, first make sure the groupset
   split, quadrature, aggregation choice, and inner tolerances all make sense.
   Then decide whether DSA is needed.

Single Groupset vs Multiple Groupsets
=====================================

Single groupset
---------------

Use a single groupset when:

* the problem is still being developed,
* the energy structure is modest,
* there is no strong performance reason to split groups,
* the user wants the simplest possible iteration structure.

This is the recommended default starting point.

Multiple groupsets
------------------

Multiple groupsets are useful when:

* the energy structure is large enough to justify a split,
* the user wants different iteration behavior in different energy ranges, such
  as fast groups without upscatter and thermal groups with TGDSA (see
  `Groupset structure with TGDSA`_),
* the problem is part of a workflow that intentionally uses AGS iteration.

Example:

.. code-block:: python

   groupsets = [
       {
           "groups_from_to": (0, 19),
           "angular_quadrature": quadrature,
           "inner_linear_method": "petsc_gmres",
           "l_abs_tol": 1.0e-6,
           "l_max_its": 200,
       },
       {
           "groups_from_to": (20, 39),
           "angular_quadrature": quadrature,
           "inner_linear_method": "petsc_gmres",
           "l_abs_tol": 1.0e-6,
           "l_max_its": 200,
           "apply_tgdsa": True,
           "tgdsa_l_abs_tol": 1.0e-6,
           "tgdsa_l_max_its": 100,
       },
   ]

The main consequence of a groupset split is not just a longer input. It also
introduces another iteration level.

Groupsets and AGS
=================

When there are multiple groupsets, the problem may need across-groupset
iteration to converge the coupling between them.

This is where AGS becomes important.

The AGS controls are parameters of the solver that runs the transport solve
(see :doc:`iterative_methods`):

* ``max_ags_iterations``
* ``ags_tolerance``
* ``ags_convergence_check``
* ``ags_groupset_order``

Practical rule:

* if multiple groupsets are used and there is upscatter coupling across
  groupset boundaries, AGS iteration must be enabled and converged.
* when the groupsets are coupled, converge each groupset well below the AGS
  tolerance. Otherwise the AGS iteration runs slowly, one source iteration per
  pass (see :ref:`iterative_ags_tolerance`).
* when no groupset receives a source from one solved after it, the AGS
  iteration stops after one pass, and the accuracy of the result is that of the
  groupset solves. Set ``l_abs_tol`` for the accuracy you need (see
  :ref:`iterative_ags_one_pass`).
* in adjoint mode, scattering couples a groupset to the groupsets below it in
  energy. Give the solver ``ags_groupset_order="auto"`` so that the groupsets are
  solved from low to high energy and one pass suffices when upscatter stays
  within one groupset.
* when the AGS iteration has to iterate, the log says why before the first
  pass and names the change that gives one pass: the ``ags_groupset_order``
  value or the group ranges that must share a groupset (see
  :ref:`iterative_ags_iterates`).

.. note::

   This is one of the most important groupset design rules in the code. A
   groupset split does not remove the underlying physical coupling. It only
   changes where that coupling is iterated. In general, multiple groupsets are
   not recommended.

Fission couples groupsets as well. In fixed-source and time-dependent solves,
fission within a groupset is part of the groupset's operator, and a Krylov
inner method converges it with the scattering. Fission in one groupset that
emits into another is a source of the AGS iteration instead. With a fast and a
thermal groupset, fission in the thermal groups emits into the fast ones, and
the AGS iteration converges that coupling at about the multiplication factor
of the problem per pass. That takes hundreds of passes at a multiplication
factor of 0.95, and more as it approaches one. In a time step the time
absorption :math:`1/(v\theta\Delta t)` lowers the factor, more for shorter
steps. The AGS iteration is not accelerated. Use one groupset for fixed-source
and time-dependent problems with fission.

The power iteration k-eigenvalue solver is not affected. It performs one AGS
pass per power iteration, and the fission source is the target of its own
iteration and acceleration.

Example Patterns
================

Single groupset for all groups
------------------------------

.. code-block:: python

   groupsets = [
       {
           "groups_from_to": (0, num_groups - 1),
           "angular_quadrature": quadrature,
           "inner_linear_method": "petsc_gmres",
           "l_abs_tol": 1.0e-6,
           "l_max_its": 200,
           "angle_aggregation_type": "single",
       }
   ]

Two groupsets split by energy
-----------------------------

.. code-block:: python

   groupsets = [
       {
           "groups_from_to": (0, fast_last),
           "angular_quadrature": quadrature,
           "inner_linear_method": "petsc_gmres",
           "l_abs_tol": 1.0e-6,
           "l_max_its": 200,
       },
       {
           "groups_from_to": (fast_last + 1, num_groups - 1),
           "angular_quadrature": quadrature,
           "inner_linear_method": "petsc_gmres",
           "l_abs_tol": 1.0e-6,
           "l_max_its": 200,
           "apply_tgdsa": True,
           "tgdsa_l_abs_tol": 1.0e-6,
           "tgdsa_l_max_its": 100,
       },
   ]

Unstructured-mesh groupset
--------------------------

.. code-block:: python

   groupsets = [
       {
           "groups_from_to": (0, num_groups - 1),
           "angular_quadrature": quadrature,
           "angle_aggregation_type": "single",
           "inner_linear_method": "petsc_gmres",
           "l_abs_tol": 1.0e-6,
           "l_max_its": 200,
       }
   ]

Practical Guidance
==================

For most users:

* start with one groupset for all groups,
* use one quadrature per groupset,
* use ``petsc_gmres`` as the default difficult-problem inner method,
* use ``angle_aggregation_type="single"`` for unstructured meshes,
* add WGDSA or TGDSA only when convergence behavior suggests they are needed,
  and choose between them as described in `Choosing WGDSA, TGDSA, or both`_,
* add multiple groupsets only when there is a clear reason to split the energy
  structure,
* with TGDSA, keep every group that receives upscatter in the same groupset,
* with several groupsets, keep the groups that take part in upscatter in one
  groupset and give the solver ``ags_groupset_order="auto"``, so that forward and
  adjoint solves need one AGS pass (see
  :ref:`iterative_ags_single_pass_design`),
* if multiple groupsets and cross-groupset upscatter are present, enable and
  converge AGS,
* keep inner tolerances explicit and tighter than outer tolerances.

.. note::

   When using ``petsc_gmres``, keep an eye on memory usage. The
   ``gmres_restart_interval`` is effectively the number of restart vectors GMRES
   retains, so large values should be chosen intentionally rather than copied
   from another case.

.. note::

   Groupsets are one of the highest-leverage parts of the input. A good groupset
   design makes the rest of the solver configuration easier. A bad groupset
   design can make even a correct problem look unstable or slow.

.. bibliography::
   :style: unsrtalpha
   :filter: False
   :labelprefix: GS
   :keyprefix: gs-

   adams1993two
   ragusa_hanus_TG_2020
