===================
Angular Quadratures
===================

Overview
========

Angular quadratures define the discrete directions, direction weights, and the
moment-to-discrete and discrete-to-moment operators used by the discrete
ordinates solvers.

In Python input files, a quadrature is constructed first and then attached to a
groupset through the ``angular_quadrature`` entry:

.. code-block:: python

   from pyopensn.aquad import GLCProductQuadrature3DXYZ

   quad = GLCProductQuadrature3DXYZ(
       n_polar=4,
       n_azimuthal=8,
       scattering_order=1,
   )

   phys = DiscreteOrdinatesProblem(
       mesh=grid,
       num_groups=1,
       groupsets=[
           {
               "groups_from_to": (0, 0),
               "angular_quadrature": quad,
           }
       ],
       xs_map=[{"block_ids": [0], "xs": xs}],
   )

Every groupset must have an angular quadrature. The solver will reject a
groupset with no quadrature attached. The same quadrature object may be used in
multiple groupsets.

.. important::

   In OpenSn, quadrature weights are normalized so that the full quadrature set
   sums to ``1.0``. This is the convention used throughout the discrete
   ordinates implementation, including boundary-condition inputs and angular
   post-processing. In practical terms, users should work directly with
   OpenSn's quadrature values and should not rescale inputs by factors such as
   ``4*pi`` or ``2*pi`` to compensate for a different weight convention.

How to Choose a Quadrature
==========================

In practice, the selection of a quadrature is driven by three questions:

1. What geometry is being solved?
2. What quadrature family is supported for that geometry?
3. How many moments must be represented accurately?

As a practical rule, most users should begin with a product quadrature. The
other families are useful when there is a specific reason to prefer them, such
as a more symmetric point set on the sphere, a reduced number of azimuthal
angles away from the equator, or local directional refinement.

The quickest selection guide is:

- 1D slab problems:
  start with :py:class:`pyopensn.aquad.GLProductQuadrature1DSlab`.
- 2D Cartesian ``XY`` problems:
  start with :py:class:`pyopensn.aquad.GLCProductQuadrature2DXY`.
- 3D Cartesian ``XYZ`` problems:
  start with :py:class:`pyopensn.aquad.GLCProductQuadrature3DXYZ`.
- 2D ``RZ`` curvilinear problems:
  use :py:class:`pyopensn.aquad.GLCProductQuadrature2DRZ`.
- If you want the simplest and most predictable choice:
  use a product quadrature.
- If you want fewer directions than a full product set while keeping more
  angles near the equator:
  consider a triangular quadrature.
- If you want a highly symmetric spherical point set:
  consider a Lebedev quadrature.
- If you want local angular refinement around selected directions:
  consider an SLDFE square quadrature.

Product Quadratures
===================

These are the standard tensor-product style quadratures used in most OpenSn
transport examples.

If there is no strong reason to do otherwise, this is the family to choose
first. Product quadratures are the most common choice for OpenSn problems and
have the most straightforward relationship between user input and angular
resolution.

Why users usually start here:

- product quadratures are the most familiar and easiest to reason about,
- they work naturally with the standard aggregation choices,
- their angular resolution is controlled directly through ``n_polar`` and, in
  2D and 3D, ``n_azimuthal``,
- they are the best-covered family in standard regression inputs and examples.

If a user wants a reliable baseline quadrature, product quadratures are usually
the right answer.

``GLProductQuadrature1DSlab``
-----------------------------

For 1D slab geometry.

This is the standard choice for 1D slab transport. The main user decision is
simply how many polar directions are needed.

Parameters:

- ``n_polar``: required, must be even.
- ``scattering_order``: required unless ``operator_method='galerkin_one'``.
- ``operator_method``: optional, one of ``'standard'``, ``'galerkin_one'``,
  ``'galerkin_three'``.
- ``verbose``: optional.

Example:

.. code-block:: python

   from pyopensn.aquad import GLProductQuadrature1DSlab

   quad = GLProductQuadrature1DSlab(
       n_polar=32,
       scattering_order=3,
   )

``GLCProductQuadrature2DXY``
----------------------------

For 2D Cartesian ``XY`` geometry.

This is the standard 2D Cartesian choice. It is usually the first quadrature to
try for ordinary ``x-y`` transport problems.

Parameters:

- ``n_polar``: required, must be even.
- ``n_azimuthal``: required, must be a multiple of 4.
- ``scattering_order``: required unless ``operator_method='galerkin_one'``.
- ``operator_method``: optional.
- ``verbose``: optional.

Example:

.. code-block:: python

   from pyopensn.aquad import GLCProductQuadrature2DXY

   quad = GLCProductQuadrature2DXY(
       n_polar=8,
       n_azimuthal=16,
       scattering_order=2,
   )

``GLCProductQuadrature3DXYZ``
-----------------------------

For 3D Cartesian ``XYZ`` geometry.

This is the standard 3D Cartesian choice. Most users solving a conventional 3D
Cartesian problem should begin here unless they already know they want a
different quadrature family.

Parameters:

- ``n_polar``: required, must be even.
- ``n_azimuthal``: required, must be a multiple of 4.
- ``scattering_order``: required unless ``operator_method='galerkin_one'``.
- ``operator_method``: optional.
- ``verbose``: optional.

Example:

.. code-block:: python

   from pyopensn.aquad import GLCProductQuadrature3DXYZ

   quad = GLCProductQuadrature3DXYZ(
       n_polar=4,
       n_azimuthal=8,
       scattering_order=1,
   )

Curvilinear product quadratures
-------------------------------

``GLCProductQuadrature2DRZ``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For 2D cylindrical ``RZ`` problems in
:py:class:`pyopensn.solver.DiscreteOrdinatesCurvilinearProblem`.

This is the product-quadrature path for axisymmetric ``r-z`` problems. If the
problem is curvilinear and the geometry is naturally cylindrical, this is the
normal starting point.

Parameters:

- ``n_polar``: required, must be even.
- ``n_azimuthal``: required, must be a multiple of 4.
- ``scattering_order``: required.
- ``operator_method``: optional, one of ``'standard'`` or ``'galerkin_three'``.
  The quadrature rejects ``'galerkin_one'``.
- ``verbose``: optional.

Example:

.. code-block:: python

   from pyopensn.aquad import GLCProductQuadrature2DRZ

   quad = GLCProductQuadrature2DRZ(
       n_polar=8,
       n_azimuthal=16,
       scattering_order=0,
   )

``GLProductQuadrature1DSpherical``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For 1D spherical problems in
:py:class:`pyopensn.solver.DiscreteOrdinatesCurvilinearProblem` on a 1D mesh
built with ``coord_sys="spherical"``.

The ``n_polar`` Gauss-Legendre directions are ordered by increasing direction
cosine :math:`\mu` and bracketed by zero-weight starting (:math:`\mu=-1`) and
final (:math:`\mu=+1`) directions, which start and end the recursion of the
angular-redistribution term. The weights sum to one. Only the standard moment
operators are available.

Parameters:

- ``n_polar``: required, must be even.
- ``scattering_order``: required (Legendre order of scattering).
- ``verbose``: optional.

Example:

.. code-block:: python

   from pyopensn.aquad import GLProductQuadrature1DSpherical

   quad = GLProductQuadrature1DSpherical(n_polar=16, scattering_order=0)

Triangular quadratures
----------------------

Triangular quadratures reduce the number of azimuthal angles away from the
equator. They are available only for Cartesian problems.

One main reason to choose a triangular quadrature is efficiency. It can reduce
the total number of directions relative to a full product quadrature while still
keeping more angular resolution near the equator, where it is often most useful.

In practice, triangular quadratures are most attractive when:

- a full product quadrature is more expensive than desired,
- the user still wants a direction set that looks broadly product-like,
- resolution near the equatorial region matters more than dense polar coverage
  near the axis.

They are not usually the first quadrature to try, but they can be a good
second choice when a product quadrature works but is more expensive than needed.

``GLCTriangularQuadrature2DXY``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For 2D Cartesian ``XY`` geometry.

Parameters:

- ``n_polar``: required, must be even.
- ``scattering_order``: required unless ``operator_method='galerkin_one'``.
- ``operator_method``: optional.
- ``verbose``: optional.

The maximum number of azimuthal angles at the equator is computed internally as
``2 * n_polar``.

Example:

.. code-block:: python

   from pyopensn.aquad import GLCTriangularQuadrature2DXY

   quad = GLCTriangularQuadrature2DXY(
       n_polar=8,
       scattering_order=2,
   )

``GLCTriangularQuadrature3DXYZ``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For 3D Cartesian ``XYZ`` geometry.

Parameters:

- ``n_polar``: required, must be even.
- ``scattering_order``: required unless ``operator_method='galerkin_one'``.
- ``operator_method``: optional.
- ``verbose``: optional.

The maximum number of azimuthal angles at the equator is computed internally as
``2 * n_polar``.

Example:

.. code-block:: python

   from pyopensn.aquad import GLCTriangularQuadrature3DXYZ

   quad = GLCTriangularQuadrature3DXYZ(
       n_polar=8,
       scattering_order=2,
   )

Lebedev quadratures
-------------------

Lebedev quadratures provide symmetric point sets on the sphere. They are
available only for Cartesian problems.

The main reason to choose a Lebedev quadrature is the symmetry and quality of
the spherical point distribution. It is often attractive when the user wants a
non-product set with good rotational balance.

In practice, users choose a Lebedev quadrature when:

- rotational symmetry of the angular point set matters,
- they want a non-product angular set,
- they want a more isotropic spherical sampling than a tensor-product style
  layout naturally provides.

Lebedev sets are often appealing for problems where the user wants a "balanced"
spherical direction set rather than a polar/azimuthal construction.

``LebedevQuadrature2DXY``
^^^^^^^^^^^^^^^^^^^^^^^^^

For 2D Cartesian ``XY`` geometry. Only upper-hemisphere points are retained.

This is the 2D Cartesian reduction of the Lebedev family.

Every 2D Lebedev set contains the polar direction :math:`(0, 0, 1)`. That
direction has no in-plane component, so in ``XY`` geometry it does not couple to
boundaries or neighboring cells by streaming. For a given source its angular
flux is local, although scattering couples it to other directions. Its weight
does not bound the scalar-flux error: in a pure absorber with isotropic source
:math:`Q`, the polar contribution is :math:`w_p Q/\sigma_t`, which can grow
without bound as :math:`\sigma_t` approaches zero. At exactly zero total cross
section the local steady equation is singular. For any ``XY`` groupset whose
quadrature has a direction with no in-plane component (every 2D Lebedev set),
OpenSn therefore rejects a total cross section :math:`\sigma_t \le 0` in any of
the groupset's groups, both when the problem is constructed and when the
cross-section map is replaced with ``SetXSMap``. A rejected ``SetXSMap`` call
leaves the existing cross sections in place. The check also applies to
time-dependent problems, although the time term makes each step's local
equation well-posed, because reconstructing the initial angular flux and any
return to steady-state mode use the steady equation. Scattering-dominated
problems can be less sensitive to the polar direction, but angular refinement
is still needed to assess accuracy. OpenSn logs a warning when the quadrature is
constructed. Prefer a product or triangular quadrature for 2D problems
dominated by streaming.

``LebedevQuadrature3DXYZ``
^^^^^^^^^^^^^^^^^^^^^^^^^^

For 3D Cartesian ``XYZ`` geometry.

Parameters:

- ``quadrature_order``: required.
- ``scattering_order``: required unless ``operator_method='galerkin_one'``.
- ``operator_method``: optional.
- ``verbose``: optional.

Currently available Lebedev orders are:

``3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 35, 41, 47, 53, 59, 65, 71, 77, 83, 89, 95, 101, 107, 113, 119, 125, 131``

The order 13, 25, and 27 rules contain negative weights (a property of those
Lebedev rules), which can produce negative angular fluxes and flux moments.
OpenSn logs a warning for these orders; prefer a neighboring order.

Example:

.. code-block:: python

   from pyopensn.aquad import LebedevQuadrature3DXYZ

   quad = LebedevQuadrature3DXYZ(
       quadrature_order=11,
       scattering_order=1,
   )

SLDFE square quadratures
------------------------

These are non-product quadratures built from spherical quadrilateral
subdivisions.

The main reason to choose an SLDFE quadrature is directional adaptivity.
Compared with the other built-in families, it is the one that most directly
supports targeted local refinement in angle space.

In practice, this family is most useful when:

- the user wants to concentrate angular resolution around specific directions,
- there is a strongly directional beam or streaming feature,
- a uniform increase in all directions would be too expensive.

This is a more specialized choice than product or Lebedev quadratures, but it
is the most flexible built-in family when local angular refinement is the main
goal.

``SLDFEsqQuadrature2DXY``
^^^^^^^^^^^^^^^^^^^^^^^^^

For 2D Cartesian ``XY`` geometry.

``SLDFEsqQuadrature3DXYZ``
^^^^^^^^^^^^^^^^^^^^^^^^^^

For 3D Cartesian ``XYZ`` geometry.

Parameters:

- ``level``: required, must be non-negative.
- ``scattering_order``: required unless ``operator_method='galerkin_one'``.
- ``operator_method``: optional.
- ``verbose``: optional.

Additional methods exposed in Python:

- ``LocallyRefine(ref_dir, cone_size, dir_as_plane_normal=False)``
- ``PrintQuadratureToFile(file_base)``

Example:

.. code-block:: python

   from pyopensn.aquad import SLDFEsqQuadrature3DXYZ
   from pyopensn.math import Vector3
   import math

   quad = SLDFEsqQuadrature3DXYZ(
       level=2,
       scattering_order=1,
   )

   quad.LocallyRefine(Vector3(0.25, -0.85, 1.0), 30.0 * math.pi / 180.0)


Selecting Enough Angular Resolution
===================================

This is the part that matters most in actual problem setup.

The quadrature must be fine enough for the number of angular moments that the
solver is expected to represent. In OpenSn, that means the quadrature must be
able to support the requested ``scattering_order`` and the associated
moment-to-discrete and discrete-to-moment operators.

This is separate from spatial or energy resolution. A problem can be well
resolved in space and energy and still be under-resolved angularly if the
quadrature is too coarse for the chosen moment order.

Moment counts for the standard operator construction are:

- 1D: ``L + 1`` moments
- 2D: ``(L + 1)(L + 2)/2`` moments
- 3D: ``(L + 1)^2`` moments

where ``L`` is ``scattering_order``.

Practical guidance:

- If your cross sections are isotropic, ``scattering_order=0`` is sufficient.
- If your cross sections include higher-order scattering moments, the quadrature
  should usually be refined when ``scattering_order`` is increased.
- A higher ``scattering_order`` with a very coarse quadrature is generally a
  poor choice, because the quadrature may not represent those moments well even
  if the input is formally accepted.
- In 2D and 3D, increasing only ``n_polar`` or only ``n_azimuthal`` is often
  not enough. Both angular resolutions should generally be increased together.

For product quadratures, a good starting rule is:

- raise ``n_polar`` and ``n_azimuthal`` as you raise ``scattering_order``
- verify convergence of problem outputs with respect to quadrature refinement

For non-product quadratures such as Lebedev, triangular, and SLDFE sets, the
same principle applies: increasing the supported moment order should be paired
with a richer directional set.

With the standard operator construction, the discrete-to-moment operator
:math:`D` and the moment-to-discrete operator :math:`M` are inverses on the
moment space, :math:`D^T M = I`, only if the quadrature integrates the products
of the retained spherical harmonics exactly, that is, harmonics through degree
:math:`2L`. When it does not, the higher scattering moments are aliased: part of
an angular moment is mapped onto other moments or lost. For example, a 3D
product set with 4 azimuthal angles has :math:`\cos 2\varphi = 0` at every
direction, so with ``scattering_order=2`` the corresponding moment vanishes.
Product sets are exact up to a resolution-dependent order and then fail
abruptly. The triangular and SLDFE sets are not exact for
``scattering_order >= 2`` at any refinement, but their error decreases as they
are refined. OpenSn checks :math:`D^T M` when a quadrature is built and logs a
warning with the maximum deviation when it exceeds :math:`10^{-6}`; increase the
quadrature resolution or reduce ``scattering_order`` when that warning appears.

Aliasing is harmless as long as the cross sections do not scatter in the aliased
moments. When they do, it misplaces part of the scattering source. For forward-peaked
scattering the discrete operator can then scatter more than it removes, and the
iteration diverges. A problem therefore raises an error when a material has a
group :math:`g` and a degree :math:`\ell` with

.. math::

   \frac{\sum_{g'} a_\ell^{g'} \, |\sigma_{s,\ell}^{g \to g'}|}{\sigma_t^g} > 0.1,

where the sum is over the groups of the problem, and :math:`a_\ell^{g'}` is the
largest deviation of :math:`D^T M` from :math:`I` among the source moments of
degree :math:`\ell` and the resulting moments of the same or a lower degree, for
the quadrature of the groupset that contains :math:`g'`. In adjoint mode the
sum contains :math:`\sigma_{s,\ell}^{g' \to g}` instead, as the adjoint source
does. Because no flux moment exceeds the scalar flux, the left
side bounds the misplaced scattering source per collision. Refine the
quadrature, reduce ``scattering_order``, or use a Galerkin ``operator_method``
when this error appears. To solve with the quadrature anyway, for example in a
quadrature study, set ``options={"allow_quadrature_aliasing": True}``. The
warning of the quadrature remains, and CMFD keeps its own requirement on the
scalar-flux balance.

Operator construction methods
-----------------------------

Each quadrature constructor accepts ``operator_method``:

- ``'standard'``
- ``'galerkin_one'``
- ``'galerkin_three'``

A Galerkin quadrature is a quadrature whose angular moment operators are
constructed so that the discrete angular space and the selected moment space are
tied together more tightly than in the standard weighted projection. In the
standard method, the quadrature is used to project between angular flux values
and spherical-harmonic moments directly from the tabulated directions and
weights. In the Galerkin methods, the moment set is chosen and the operators are
constructed so that the mapping is better matched to the specific discrete
angular set.

Why use a Galerkin method:

- to make the discrete-to-moment and moment-to-discrete operators more
  consistent with the chosen angular set
- to build a square moment-direction system in ``galerkin_one``
- to use an orthogonalized moment basis adapted to the quadrature in
  ``galerkin_three``

Why not use it by default:

- it is less direct than the standard projection
- the effective moment set depends more strongly on the quadrature itself
- if the quadrature is too coarse, some requested harmonics may be unavailable
  or be removed during construction

For most production input files, ``operator_method='standard'`` is the simplest
and most predictable choice. The Galerkin options are most useful when the user
specifically wants a quadrature-adapted angular/moment representation.

``standard``
^^^^^^^^^^^^

This is the default and the simplest choice. The user supplies
``scattering_order``, and the quadrature builds the corresponding
moment-to-discrete and discrete-to-moment operators directly from the selected
spherical harmonics.

For most users, this is the right starting point.

``galerkin_one``
^^^^^^^^^^^^^^^^

In this mode, ``scattering_order`` is optional. The implementation selects a
harmonic set so that the number of moments equals the number of directions and
then constructs ``D2M`` as the inverse of ``M2D``.

Important consequence:

- the effective maximum moment order is determined by the number of directions
  in the quadrature, not by an explicitly supplied ``scattering_order``

This is useful when the intent is to build a square angular-moment system from
the chosen quadrature.

``GLCProductQuadrature2DRZ`` rejects ``galerkin_one``, and
``GLProductQuadrature1DSpherical`` does not accept ``operator_method``.

``galerkin_three``
^^^^^^^^^^^^^^^^^^

This mode orthogonalizes the harmonic set on the chosen quadrature. If some
harmonics are linearly dependent or unresolved on that directional set, they may
be removed during construction.

Important consequence:

- the requested ``scattering_order`` may not translate into a fully retained
  set of harmonics if the quadrature is too coarse

For both Galerkin methods, the safest practice is still to choose a quadrature
with enough directions to comfortably support the moments you intend to use.

In other words, Galerkin methods do not remove the need for angular refinement.
They change how the operators are constructed, but they do not make a coarse
direction set behave like a fine one.

Angle Aggregation Compatibility
===============================

The quadrature choice is not independent of ``angle_aggregation_type``.
Aggregation compatibility depends on both:

- the quadrature family, and
- the mesh structure.

The available aggregation types are:

- ``'polar'``
- ``'single'``
- ``'azimuthal'``
- ``'quadrant'``
- ``'octant'``

The default groupset aggregation is ``'single'``, which is compatible with
every quadrature, mesh, and geometry.

This matters because not every quadrature family supports every aggregation
mode, and not every mesh type supports every aggregation mode.

When a solver fails during setup with an angle-aggregation error, this is one of
the first places to check. The issue is often not the quadrature alone, but the
quadrature together with the requested aggregation mode.

``polar``
---------

``polar`` aggregation is only supported for product quadratures. On the mesh
side, it is supported on Cartesian orthogonal meshes, on any 2D mesh
(including 2D unstructured meshes), and on extruded meshes. It is not
supported on a fully unstructured 3D (non-extruded) mesh.

It is therefore appropriate for:

- ``GLProductQuadrature1DSlab``
- ``GLCProductQuadrature2DXY``
- ``GLCProductQuadrature3DXYZ``

It is not appropriate for:

- Lebedev quadratures
- triangular quadratures
- SLDFE quadratures
- fully unstructured 3D (non-extruded) meshes

For those quadratures, and for fully unstructured 3D meshes, use the default
``'single'`` aggregation. On Cartesian orthogonal meshes, triangular and SLDFE
quadratures can also use ``'quadrant'`` or ``'octant'`` aggregation.

``quadrant`` and ``octant``
---------------------------

``quadrant`` aggregation places every direction with the same signs of
:math:`\Omega_x` and :math:`\Omega_y` in one angle set, so a quadrature with
directions in all four quadrants gives four angle sets. ``octant`` is the
corresponding 3D mode. It groups by the signs of :math:`\Omega_x`,
:math:`\Omega_y`, and :math:`\Omega_z`, giving eight angle sets.

On an orthogonal mesh every face normal lies along a coordinate axis, so the
sign of :math:`\boldsymbol{\Omega} \cdot \mathbf{n}` on each face is the same
for every direction in a quadrant or octant. Those directions therefore share
one sweep ordering, including the dependencies between partitions. This holds
for any partitioning, including graph partitioners such as ParMETIS that
produce non-planar partition boundaries. Cycles between partitions are handled
exactly as for ``single`` aggregation, for both AAH and CBC sweeps, provided
``allow_cycles`` is enabled (the default).

The solution is the same as with ``single`` aggregation, up to iteration
tolerance and floating-point rounding. Only the sweep organization changes:
fewer, larger angle sets mean fewer sweep orderings to build and store, which
usually lowers memory use and shortens sweeps on both CPUs and GPUs.

Requirements:

- ``quadrant`` requires a 2D Cartesian mesh and ``octant`` a 3D Cartesian
  mesh, in both cases of orthogonal type, as created by
  ``OrthogonalMeshGenerator``. Unstructured meshes, meshes imported from mesh
  files (for example Gmsh, VTK, or OBJ), and meshes from
  ``ExtruderMeshGenerator`` are rejected, even when their faces happen to be
  axis-aligned.
- Curvilinear problems (``DiscreteOrdinatesCurvilinearProblem``) do not
  support these modes.
- Every direction must lie strictly inside one quadrant or octant:

  - ``quadrant``: :math:`\Omega_x \neq 0` and :math:`\Omega_y \neq 0` for
    every direction. :math:`\Omega_z` is not restricted, because a 2D mesh has
    no faces normal to :math:`z`.
  - ``octant``: :math:`\Omega_x \neq 0`, :math:`\Omega_y \neq 0`, and
    :math:`\Omega_z \neq 0` for every direction.

  A direction with, for example, :math:`\Omega_x = 0` runs parallel to every
  mesh face whose normal points along :math:`x`. Those faces are neither
  upwind nor downwind for it, so it cannot share a sweep ordering with the
  directions on either side of it. If the quadrature contains such a
  direction, the problem reports it, and the zero component, during setup.
  A component counts as zero when its magnitude is at most
  :math:`10^{-12}`.

Quadrature compatibility:

- ``GLCProductQuadrature2DXY`` and ``GLCProductQuadrature3DXYZ``: always
  compatible. ``n_polar`` must be even and ``n_azimuthal`` a multiple of 4, so
  no direction has a zero :math:`\Omega_x`, :math:`\Omega_y`, or
  :math:`\Omega_z`.
- ``GLCTriangularQuadrature2DXY``, ``GLCTriangularQuadrature3DXYZ``,
  ``SLDFEsqQuadrature2DXY``, and ``SLDFEsqQuadrature3DXYZ``: compatible.
- Lebedev quadratures: not compatible. Every Lebedev rule includes the six
  directions along the coordinate axes, such as :math:`(1, 0, 0)`, so they
  require ``'single'`` aggregation.

Example:

.. code-block:: python

   from pyopensn.aquad import GLCProductQuadrature3DXYZ
   from pyopensn.mesh import OrthogonalMeshGenerator

   nodes = [i / 10 for i in range(11)]
   grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes]).Execute()
   grid.SetUniformBlockID(0)

   quad = GLCProductQuadrature3DXYZ(n_polar=8, n_azimuthal=16, scattering_order=1)

   phys = DiscreteOrdinatesProblem(
       mesh=grid,
       num_groups=1,
       groupsets=[
           {
               "groups_from_to": (0, 0),
               "angular_quadrature": quad,
               "angle_aggregation_type": "octant",
           }
       ],
       xs_map=[{"block_ids": [0], "xs": xs}],
   )

``single``
----------

``single`` aggregation treats each direction independently. It is the most
generally compatible option and is the safe choice for non-product quadratures.
Regardless of quadrature type, single angle aggregation is required on fully
unstructured 3D (non-extruded) meshes.

Use it with:

- Lebedev quadratures
- triangular quadratures
- SLDFE quadratures

Example:

.. code-block:: python

   from pyopensn.aquad import LebedevQuadrature3DXYZ

   quad = LebedevQuadrature3DXYZ(quadrature_order=11, scattering_order=1)

   phys = DiscreteOrdinatesProblem(
       mesh=grid,
       num_groups=1,
       groupsets=[
           {
               "groups_from_to": (0, 0),
               "angular_quadrature": quad,
               "angle_aggregation_type": "single",
           }
       ],
       xs_map=[{"block_ids": [0], "xs": xs}],
   )

``azimuthal``
-------------

``azimuthal`` aggregation is only valid for product quadratures on 2D RZ and
1D spherical geometry; it is not available for Cartesian problems.

For curvilinear problems, the solver accepts:

- ``'azimuthal'``
- ``'single'``

Unstructured RZ meshes require ``'single'``; the curvilinear problem rejects
other aggregation modes on them.

Examples
========

1D slab
-------

.. code-block:: python

   from pyopensn.aquad import GLProductQuadrature1DSlab

   quad = GLProductQuadrature1DSlab(
       n_polar=80,
       scattering_order=5,
   )

2D Cartesian
------------

.. code-block:: python

   from pyopensn.aquad import GLCProductQuadrature2DXY

   quad = GLCProductQuadrature2DXY(
       n_polar=8,
       n_azimuthal=16,
       scattering_order=2,
   )

3D Cartesian with Lebedev
-------------------------

.. code-block:: python

   from pyopensn.aquad import LebedevQuadrature3DXYZ

   quad = LebedevQuadrature3DXYZ(
       quadrature_order=11,
       scattering_order=1,
   )

   groupset = {
       "groups_from_to": (0, 0),
       "angular_quadrature": quad,
       "angle_aggregation_type": "single",
   }

2D RZ
-----

.. code-block:: python

   from pyopensn.aquad import GLCProductQuadrature2DRZ

   quad = GLCProductQuadrature2DRZ(
       n_polar=16,
       n_azimuthal=32,
       scattering_order=0,
   )

   phys = DiscreteOrdinatesCurvilinearProblem(
       mesh=grid,
       num_groups=1,
       groupsets=[
           {
               "groups_from_to": (0, 0),
               "angular_quadrature": quad,
               "angle_aggregation_type": "azimuthal",
           }
       ],
       xs_map=[{"block_ids": [0], "xs": xs}],
   )


Inspecting a Quadrature
=======================

All angular quadrature objects expose:

- ``abscissae``
- ``weights``
- ``omegas``
- ``GetDiscreteToMomentOperator()``
- ``GetMomentToDiscreteOperator()``
- ``GetMomentToHarmonicsIndexMap()``

This is useful for debugging and for verifying that a chosen quadrature is fine
enough for the intended moment order.

It is also a good way to make sure the quadrature you created is actually the
one you intended. In particular, it can be helpful to inspect the number of
angles, the first few weights, and the operator sizes after changing
``scattering_order`` or ``operator_method``.

Example:

.. code-block:: python

   print(len(quad.weights))
   print(quad.abscissae[0].phi, quad.abscissae[0].theta)
   print(quad.omegas[0])
   print(quad.GetDiscreteToMomentOperator().shape)
   print(quad.GetMomentToDiscreteOperator().shape)


Recommendations
===============

- For standard 1D slab problems, start with ``GLProductQuadrature1DSlab``.
- For standard Cartesian 2D and 3D problems, start with
  ``GLCProductQuadrature2DXY`` or ``GLCProductQuadrature3DXYZ``.
- For Cartesian problems using Lebedev quadratures, keep the default
  ``angle_aggregation_type='single'``. Triangular and SLDFE quadratures also
  use ``'single'``, except on orthogonal meshes, where they can use
  ``'quadrant'`` (2D) or ``'octant'`` (3D).
- On 2D and 3D Cartesian orthogonal meshes, consider ``'quadrant'`` or
  ``'octant'`` aggregation for faster sweeps and lower memory use, with the
  same solution as ``'single'``.
- For 2D RZ problems, use ``GLCProductQuadrature2DRZ`` with
  ``DiscreteOrdinatesCurvilinearProblem``.
- For 1D spherical problems, use ``GLProductQuadrature1DSpherical`` with
  ``DiscreteOrdinatesCurvilinearProblem``.
- When increasing ``scattering_order``, also revisit the angular quadrature
  resolution. Do not assume that a quadrature that was adequate for
  ``P0`` or ``P1`` scattering remains adequate for higher moments.
- When in doubt, perform a quadrature refinement study and monitor the change in
  the quantities of interest.
