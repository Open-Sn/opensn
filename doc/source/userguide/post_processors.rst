===============
Post Processors
===============

For most OpenSn workflows, post processing starts with field functions. A field
function is a mesh-based representation of transport data that can be exported
or interpolated from Python.

The important practical point is that field functions are created from the
current solver state when requested. They are snapshots, not continuously
updated solver-owned views. Some field functions can refresh that same
snapshot object explicitly through
:py:meth:`pyopensn.fieldfunc.FieldFunctionGridBased.Update`.

Overview
========

The OpenSn field function interfaces are:

* :py:meth:`pyopensn.solver.LBSProblem.GetScalarFluxFieldFunction`
* :py:meth:`pyopensn.solver.LBSProblem.CreateFieldFunction`
* :py:meth:`pyopensn.solver.DiscreteOrdinatesProblem.GetAngularFieldFunctionList`
* :py:meth:`pyopensn.fieldfunc.FieldFunctionGridBased.ExportMultipleToPVTU`
* :py:class:`pyopensn.fieldfunc.FieldFunctionInterpolationPoint`
* :py:class:`pyopensn.fieldfunc.FieldFunctionInterpolationLine`
* :py:class:`pyopensn.fieldfunc.FieldFunctionInterpolationVolume`

In practice, most workflows are:

1. solve the problem,
2. create the field functions needed from the current state,
3. export them or evaluate them with interpolation objects.

.. note::

   If the solver state changes, a field function created earlier does not
   update itself automatically after a later solve or timestep. Either create a
   new field function from the current state, or call ``Update()`` on the
   existing field function when ``CanUpdate()`` returns ``True``.

.. note::

   For LBS workflows, the important field-function creators are
   :py:meth:`GetScalarFluxFieldFunction`,
   :py:meth:`CreateFieldFunction`, and, for discrete ordinates problems,
   :py:meth:`GetAngularFieldFunctionList`. These methods return fresh field
   functions from the current state; they do not rely on a persistent
   field-function cache.

Updating Existing Field Functions
=================================

Field functions returned by LBS problem accessors are updateable snapshots.
They hold their own field-vector data, but also know how to refresh that data
from the owning problem while the owning problem is still alive.

Use :py:meth:`pyopensn.fieldfunc.FieldFunctionGridBased.CanUpdate` before
refreshing a field function that may have outlived its problem:

.. code-block:: python

   scalar_ff = phys.GetScalarFluxFieldFunction()[0]

   solver.Advance()
   if scalar_ff.CanUpdate():
       scalar_ff.Update()

Calling ``Update()`` refreshes the same field-function object. Interpolators
and export calls that already reference that object will see the refreshed data
the next time they execute.

This is mainly useful in timestep loops or repeated-solve workflows where
reusing the same interpolation or export setup is clearer than reconstructing
field functions each time.

Scalar Flux Field Functions
===========================

``GetScalarFluxFieldFunction``
------------------------------

Use :py:meth:`pyopensn.solver.LBSProblem.GetScalarFluxFieldFunction` to create
scalar-flux or flux-moment field functions from the current scalar-flux state.

The common case is scalar flux only:

.. code-block:: python

   scalar_ffs = phys.GetScalarFluxFieldFunction()

This returns one field function per energy group, each representing the zeroth
moment of the flux.

If higher moments are needed too:

.. code-block:: python

   ff_by_group_and_moment = phys.GetScalarFluxFieldFunction(
       only_scalar_flux=False,
   )

In that form:

* ``result[g][m]`` is the field function for group ``g`` and moment ``m``

.. note::

   Most visualization and response workflows begin with scalar flux. Higher
   moments are mainly for diagnostics and specialized analysis.

Derived Field Functions
=======================

``CreateFieldFunction``
-----------------------

Use :py:meth:`pyopensn.solver.LBSProblem.CreateFieldFunction` to create a named
scalar field function derived from a 1D cross section or from the special case
``"power"``.

Examples:

.. code-block:: python

   fission_rate_ff = phys.CreateFieldFunction("fission_rate", "sigma_f")
   power_ff = phys.CreateFieldFunction("power_generation", "power")

For a built-in or custom 1D XS name, this creates the field:

.. code-block:: text

   sum_g xs[g] * phi_g

at each spatial point.

If a power-normalized view is needed:

.. code-block:: python

   power_ff = phys.CreateFieldFunction(
       "power_generation_norm",
       "power",
       power_normalization_target=1.0,
   )

Important points:

* ``name`` is the field-function name assigned to the returned object
* ``xs_name`` can be a built-in 1D XS name, a custom XS name, or ``"power"``
* ``power_normalization_target`` is optional and affects only the returned
  field function
* CSDA charged-particle steady-state source solves add ``csda_energy_deposition``,
  ``cepxs_energy_deposition``, ``csda_charge_deposition``,
  ``csda_charge_deposition_term``, and ``csda_charge_deposition_term_cellavg``;
  with ``csda_enabled=True``, ``energy_deposition`` is an alias for the
  conservative ``csda_energy_deposition``. ``cepxs_energy_deposition`` retains
  the imported response-based quantity

.. note::

   ``power_normalization_target`` applies a power-based scaling to the returned
   field function only. It does not rescale the solver's internal flux vectors,
   and it does not change field functions created earlier. If you want a
   normalized power field, use
   ``CreateFieldFunction("name", "power", power_normalization_target=...)``.
   The same argument can also be used for other derived fields such as
   ``sigma_f * phi`` when a power-normalized post-processed view is desired.

.. note::

   CSDA deposition fields are described in :doc:`csda`. They should generally
   be created after the solve has converged, since they are derived from the
   current scalar-flux state and CSDA terminal-current information.

Angular Flux Field Functions
============================

``GetAngularFieldFunctionList``
-------------------------------

Use
:py:meth:`pyopensn.solver.DiscreteOrdinatesProblem.GetAngularFieldFunctionList`
to create field functions for selected angular-flux components.

Example:

.. code-block:: python

   ang_ffs = phys.GetAngularFieldFunctionList(groups=[0], angles=[0])

Important requirements:

* this is available on :py:class:`pyopensn.solver.DiscreteOrdinatesProblem`
* for steady-state problems, either ``save_angular_flux=True`` or
  ``deterministic_sweeps=True`` stores the angular flux. With both options
  off, the returned field functions contain zeros
* the returned field functions are snapshots created from the currently stored
  angular flux
* if the stored angular flux changes later, call ``Update()`` on the existing
  angular field functions or create new ones from the current state

.. important::

   For transient problems, ``save_angular_flux=True`` is not optional. It is
   required by the transient solver itself, and it is also required if you
   want to create angular-flux field functions or query ``GetPsi()`` during the
   transient run.

This is mainly useful for:

* angular diagnostics,
* leakage studies,
* checking directional structure in difficult problems.

.. note::

   Angular flux is much larger than scalar flux. Only enable angular-flux
   storage and create angular field functions when the workflow actually needs
   them.

Scalar-flux field functions use names based on group and moment, for example:

* ``phi_g000_m00``
* ``phi_g001_m00``
* ``phi_g000_m01``

If the problem uses a field-function prefix, that prefix is applied to these
names as well.

Exporting Field Functions
=========================

The main Python export routine is:

* :py:meth:`pyopensn.fieldfunc.FieldFunctionGridBased.ExportMultipleToPVTU`

Export scalar flux:

.. code-block:: python

   from pyopensn.fieldfunc import FieldFunctionGridBased

   scalar_ffs = phys.GetScalarFluxFieldFunction()
   FieldFunctionGridBased.ExportMultipleToPVTU(
       scalar_ffs,
       "scalar_flux",
   )

Export a derived field:

.. code-block:: python

   from pyopensn.fieldfunc import FieldFunctionGridBased

   power_ff = phys.CreateFieldFunction("power_generation", "power")
   FieldFunctionGridBased.ExportMultipleToPVTU(
       [power_ff],
       "power",
   )

Export several fields together:

.. code-block:: python

   from pyopensn.fieldfunc import FieldFunctionGridBased

   scalar_ffs = phys.GetScalarFluxFieldFunction()
   power_ff = phys.CreateFieldFunction("power_generation", "power")

   FieldFunctionGridBased.ExportMultipleToPVTU(
       scalar_ffs + [power_ff],
       "transport_outputs",
   )

.. note::

   Export after the solve, not before. For transient problems, export after the
   completed timestep whose state you want to visualize.

Field-Function Interpolation
============================

Point Interpolation
-------------------

Use :py:class:`pyopensn.fieldfunc.FieldFunctionInterpolationPoint` to evaluate a
field function at a point.

Example:

.. code-block:: python

   from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
   from pyopensn.math import Vector3

   ffi = FieldFunctionInterpolationPoint()
   ffi.SetPointOfInterest(Vector3(0.0, 0.0, 0.0))
   ffi.AddFieldFunction(phys.GetScalarFluxFieldFunction()[0])
   ffi.Execute()
   value = ffi.GetPointValue()

This is useful for detector-like spot checks or comparison against an analytic
value.

Line Interpolation
------------------

Use :py:class:`pyopensn.fieldfunc.FieldFunctionInterpolationLine` to sample a
field function along a line.

Example:

.. code-block:: python

   from pyopensn.fieldfunc import FieldFunctionInterpolationLine
   from pyopensn.math import Vector3

   ffi = FieldFunctionInterpolationLine()
   ffi.AddFieldFunction(phys.GetScalarFluxFieldFunction()[0])
   ffi.SetInitialPoint(Vector3(0.0, 0.0, 0.0))
   ffi.SetFinalPoint(Vector3(10.0, 0.0, 0.0))
   ffi.SetNumberOfPoints(101)
   ffi.Execute()
   ffi.ExportToCSV("centerline")

This is useful for profiles, attenuation curves, and one-dimensional
comparisons across runs.

Volume Interpolation
--------------------

Use :py:class:`pyopensn.fieldfunc.FieldFunctionInterpolationVolume` for region
averages, sums, maxima, and function-weighted variants over a logical volume.

Example:

.. code-block:: python

   from pyopensn.fieldfunc import FieldFunctionInterpolationVolume

   ffi = FieldFunctionInterpolationVolume()
   ffi.AddFieldFunction(phys.GetScalarFluxFieldFunction()[0])
   ffi.SetLogicalVolume(my_lv)
   ffi.SetOperationType("avg")
   ffi.Execute()
   avg_value = ffi.GetValue()

Available operation types are:

* ``"sum"``
* ``"avg"``
* ``"max"``
* ``"min"``
* ``"sum_func"``
* ``"avg_func"``
* ``"max_func"``
* ``"min_func"``

The ``*_func`` variants use a scalar material function supplied with
``SetOperationFunction``. For ``min_func`` and ``max_func``, the function is
applied at the sampled nodes and volume quadrature points before taking the
global minimum or maximum.

Volume Postprocessor
====================

The :py:class:`pyopensn.post.VolumePostprocessor` computes scalar-flux integrals,
maxima, minima, or volume-weighted averages over spatial regions and energy
groups. It produces a single result value per region and group, making it useful
for reaction rates and monitoring quantities across geometry subsets or
energy ranges.

Basic Usage
-----------

Create and execute a volume postprocessor:

.. code-block:: python

   from pyopensn.post import VolumePostprocessor

   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
   )
   pps.Execute()
   result = pps.GetValue()

Available operation types are:

* ``"integral"`` — volume-weighted integral of scalar flux
* ``"avg"`` — volume-weighted average of scalar flux
* ``"max"`` — maximum scalar flux in region
* ``"min"`` — minimum scalar flux in region

Spatial Restriction
-------------------

By default, a postprocessor operates over the entire domain. Restrict computation
to mesh blocks:

.. code-block:: python

   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
       block_ids=[1, 2],
   )

Or restrict to one or more logical volumes:

.. code-block:: python

   from pyopensn.logvol import RPPLogicalVolume

   lv = RPPLogicalVolume(xmin=0.0, xmax=1.0, ymin=0.0, ymax=0.5)
   pps = VolumePostprocessor(
       problem=phys,
       value_type="avg",
       logical_volumes=[lv],
   )

Combine block and logical-volume restrictions — the postprocessor uses only cells
inside both:

.. code-block:: python

   lv1 = RPPLogicalVolume(xmin=0.0, xmax=1.0, ymin=0.0, ymax=0.5)
   lv2 = RPPLogicalVolume(xmin=1.0, xmax=2.0, ymin=0.0, ymax=0.5)
   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
       logical_volumes=[lv1, lv2],
       block_ids=[1],
   )

Each logical volume produces one row of results. A cell belongs to a logical
volume when its centroid is inside it. Construction fails if the block
restriction, or any logical volume, selects no cells.

Energy Restriction
-------------------

By default, a postprocessor returns results for all energy groups. Restrict to a
single group:

.. code-block:: python

   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
       group=6,
   )

Or restrict to a single groupset:

.. code-block:: python

   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
       groupset=1,
   )

The ``group`` and ``groupset`` parameters are mutually exclusive.

Multipliers and Cross-Section Weighting
----------------------------------------

By default, the postprocessor multiplies each group's scalar flux by 1.0. Apply a
uniform multiplier:

.. code-block:: python

   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
       multiplier=2.5,
   )

Apply group-specific multipliers:

.. code-block:: python

   group_mults = [1.0, 1.5, 2.0, 2.0, 2.0, 2.0, 3.0, 3.0]  # one per group
   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
       group_multipliers=group_mults,
   )

Weight by a cross section (for example, fission rate):

.. code-block:: python

   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
       xs_multiplier="sigma_f",
   )

The name must be a built-in or custom 1D cross section. Materials that do not
define an optional built-in cross section (for example, ``sigma_f`` of a
non-fissile material) contribute zero. ``Execute()`` raises an error if no
material in the problem defines it, so a misspelled or absent reaction is not
reported as a zero rate.

A custom cross section must be defined on every material selected by
``block_ids``. If ``block_ids`` is empty, this includes every material in the
problem. A definition must have one value per material group. When a material
has more groups than the problem transports, both the postprocessor and
the cross-section field function use just the first ``num_groups`` entries.
Only one of
``multiplier``, ``group_multipliers``, and ``xs_multiplier`` may be specified.

Results
-------

After calling ``Execute()``, retrieve results with ``GetValue()``. The return
value is a 2D array indexed as ``result[region][group]``. It is a copy of the
values of the last ``Execute()``, so a later ``Execute()`` does not change an
array returned earlier:

.. code-block:: python

   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
   )
   pps.Execute()
   result = pps.GetValue()

   # Single region, all groups
   # result[0] is a vector of values, one per group
   for group_index, value in enumerate(result[0]):
       print(f"Group {group_index}: {value}")

With multiple logical volumes:

.. code-block:: python

   lv1 = RPPLogicalVolume(...)
   lv2 = RPPLogicalVolume(...)
   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
       logical_volumes=[lv1, lv2],
   )
   pps.Execute()
   result = pps.GetValue()

   # result[0] is values for lv1
   # result[1] is values for lv2

With energy restriction:

.. code-block:: python

   pps = VolumePostprocessor(
       problem=phys,
       value_type="integral",
       group=3,
   )
   pps.Execute()
   result = pps.GetValue()

   # result[0] is a vector with one element (the single group)
   print(result[0][0])

.. _userguide_xs_sensitivity:

Cross-Section Sensitivity Postprocessor
========================================

The :py:class:`pyopensn.post.CrossSectionSensitivityPostprocessor` computes
adjoint-weighted sensitivities of a response to a total, scattering, or
production (``nu_sigma_f``) cross-section coefficient, from forward and
adjoint angular fluxes or flux moments. It is intended for discrete
ordinates problems that have already been solved in a forward and in an
adjoint configuration.

Basic Usage
-----------

``"sigma_t"`` sensitivities use angular fluxes (``psi``); ``"scatter"`` and
``"production"`` sensitivities use flux moments (``phi``). A single problem
object only holds one state at a time, so a typical pattern solves forward,
writes that state to disk, solves adjoint, then builds the postprocessor
against the current (adjoint) state and the saved forward files:

.. code-block:: python

   from pyopensn.post import CrossSectionSensitivityPostprocessor

   # ... solve forward, then phys.WriteAngularFluxes("forward_psi")
   # and phys.WriteFluxMoments("forward_phi")
   # ... solve adjoint (phys now holds the adjoint state)

   sens = CrossSectionSensitivityPostprocessor(
       problem=phys,
       sensitivity_type="sigma_t",
       forward_angular_fluxes="forward_psi",
   )
   sens.Execute()
   result = sens.GetValue()

The examples below continue from this one: ``phys`` holds the completed
adjoint solution, and the forward solution is in the ``forward_psi`` and
``forward_phi`` files.

Sensitivity Types
------------------

* ``"sigma_t"`` (default) — total cross-section sensitivity. One column per
  selected group.
* ``"scatter"`` — scattering-transfer coefficient sensitivity for a single
  ``from_group -> to_group`` pair. One column per selected scattering
  moment (Legendre order).
* ``"production"`` — fission production (``nu_sigma_f``) sensitivity for a
  single source group ``group``, with the fission spectra and the
  delayed-neutron fraction held fixed. Always a single column.

.. code-block:: python

   # Scattering sensitivity for group 2 -> group 1, moment 0
   scatter_sens = CrossSectionSensitivityPostprocessor(
       problem=phys,
       sensitivity_type="scatter",
       from_group=2,
       to_group=1,
       moment=0,
       forward_flux_moments="forward_phi",
   )

   # Production sensitivity for group 0
   prod_sens = CrossSectionSensitivityPostprocessor(
       problem=phys,
       sensitivity_type="production",
       group=0,
       forward_flux_moments="forward_phi",
   )

``from_group`` and ``to_group`` are required for ``"scatter"``. ``group`` is
required for ``"production"``. For ``"sigma_t"``, omitting ``group``
computes sensitivities for every group; for ``"scatter"``, omitting
``moment`` (equivalently ``ell``) computes sensitivities for every
scattering moment up to the problem's scattering order. ``moment`` and
``ell`` are aliases for the same input and cannot both be supplied.

Spatial Restriction
--------------------

As with :py:class:`pyopensn.post.VolumePostprocessor`, ``block_ids`` and
``logical_volumes`` restrict the cells included in the sensitivity
integral, and can be combined:

.. code-block:: python

   from pyopensn.logvol import RPPLogicalVolume

   lv = RPPLogicalVolume(xmin=0.0, xmax=1.0, ymin=0.0, ymax=0.5)
   sens = CrossSectionSensitivityPostprocessor(
       problem=phys,
       sensitivity_type="sigma_t",
       logical_volumes=[lv],
       block_ids=[1],
       forward_angular_fluxes="forward_psi",
   )

Each logical volume produces one row of results; with no logical volumes,
there is a single row over the (optionally block-restricted) domain.

Forward and Adjoint State
--------------------------

By default, both the forward and the adjoint terms are read from the
problem's *current* state. Because a problem holds one solution at a time, at
least one of them must come from a file: write one solution to disk and point
the postprocessor at it:

* ``forward_angular_fluxes`` / ``adjoint_angular_fluxes`` — file prefixes
  written by ``WriteAngularFluxes``; used for ``"sigma_t"``.
* ``forward_flux_moments`` / ``adjoint_flux_moments`` — file prefixes
  written by ``WriteFluxMoments``; used for ``"scatter"`` and
  ``"production"``, and by ``ApplyKEigenvalueScaling`` below.
* ``flux_moments_single_file`` — set ``True`` to read the flux moments
  from the single file ``<prefix>.h5`` instead of the file set
  ``<prefix><k>.h5``. A single file can be read on any number of ranks.
  ``WriteFluxMoments`` always writes numbered files, ``<prefix>0.h5`` even
  on one rank, so make the single file by writing the whole mesh on one rank
  and renaming ``<prefix>0.h5`` to ``<prefix>.h5``. A file renamed from a
  multi-rank write records the larger set and is rejected; to read such a
  set, leave this option off and keep the numbered files.

Flux-moment and angular-flux file sets that record their number of files
(``num_partitions``) may have been written by any number of ranks with any
partitioning of the same mesh. Sets written before that number was recorded
must be read with the rank count that wrote them. File k of a set is read on
rank k mod P, possibly on another node than the one that wrote it, so the
files must be on a file system that every rank can access, or each file
staged where the rank that reads it can open it. All files of a set must come
from one write: a set whose files record different write identifiers or
different solution provenance is rejected.

Leaving a prefix empty (the default) uses the problem's current state for
that term. The postprocessor checks that each term has the right kind of
solution. It raises ``ValueError`` when the current state is the wrong kind,
and ``RuntimeError`` when a file is:

* A forward term must come from a forward solution. That is a forward problem's
  current state or a file written by a forward problem.
* An adjoint term must come from a physically oriented adjoint solution. That is
  an adjoint problem's current state after its solver has finished, or a file
  written by an adjoint problem after its solver finished.

Leaving both prefixes of a pair empty is therefore an error, as is reading a
forward file as the adjoint term or the reverse.

These checks concern the kind of solution, not whether it has been computed.
An adjoint current state must come from a finished solve, but a forward
current state is not checked: a forward problem that has not been solved
holds a zero flux, so an ``Execute`` that passes the other checks returns zero
sensitivities instead of an error. ``ApplyKEigenvalueScaling`` then raises
because the fission normalization is zero. Solve the forward problem before
calling ``Execute``.

A current-state term is read in place, not copied, so it needs no memory
beyond what the problem already holds. A current-state ``"sigma_t"`` term
reads the problem's stored angular flux, so the problem must store it: set
``options={"save_angular_flux": True}`` before solving. Otherwise ``Execute``
raises ``ValueError``. A term read from a file is
held in memory until ``Execute`` or ``ApplyKEigenvalueScaling`` returns: the
angular flux of every groupset for ``"sigma_t"``, or the flux moments
otherwise. While the file is read, the ranks exchange its values in rounds. In
each round a rank packs up to 64 MiB of values to send, or the values of one
cell if that cell alone is larger. While it packs them it holds them up to
three times (as read from the file, as records, and packed), so its peak is
about three times the packed amount, plus the values that the other ranks send
it.

Relative Sensitivities
----------------------

By default, results are absolute sensitivities ``dR/dx``. With
``relative=True``, the postprocessor returns ``x * dR/dx``, which has the
units of the response ``R``. When the selected cells have different cross
sections, the result is the sum of ``x * dR/dx`` over the materials, with the
coefficient ``x`` of each material. The result covers only the selected cells.
For example, a 1% increase in the selected coefficient of every material in the
selected cells changes ``R`` by approximately ``0.01`` times the result. A
change of the same coefficient in cells outside the selection is not included.
To obtain the dimensionless
fractional sensitivity ``(x / R) * dR/dx``, divide the result by the
unperturbed response when it is nonzero. See :ref:`theory_xs_sensitivity` for
the derivation.

.. code-block:: python

   sens = CrossSectionSensitivityPostprocessor(
       problem=phys,
       sensitivity_type="sigma_t",
       relative=True,
       forward_angular_fluxes="forward_psi",
   )

Discrete Formulas
-----------------

The sensitivities are exact derivatives of the discrete response for the
supported Cartesian geometries (see :ref:`theory_xs_sensitivity` for the
derivation). Products of
forward and adjoint fields are integrated with the consistent finite-element
mass matrix :math:`M_{ij}=\int b_i b_j\,dV`, which is how the collision,
scattering, and fission terms enter the discrete transport equations. For a
single cell and group:

* ``"sigma_t"``: :math:`-W\sum_n w_n\sum_{ij}\psi^\dagger_{n,i} M_{ij}\psi_{n,j}`,
  where :math:`W=\sum_n w_n` is the quadrature weight sum (:math:`W=1` for
  OpenSn quadratures; the factor is kept so the formula holds for any
  normalization);
* ``"scatter"`` for moment degree :math:`\ell`:
  :math:`(2\ell+1)\sum_{m\in\ell}\sum_{ij}\phi^\dagger_{m,i} M_{ij}\phi_{m,j}`
  (adjoint mode, and therefore these sensitivities, require the standard
  angular operators);
* ``"production"`` for source group :math:`g'`:
  :math:`\sum_{ij}\big(\sum_{g}F_{g g'}\phi^\dagger_{0,g,i}\big) M_{ij}\phi_{0,g',j}`
  divided by :math:`\nu\sigma_{f,g'}` (not divided for ``relative=True``).
  Here :math:`F` is the fission production matrix the solvers apply: the
  production matrix (prompt when delayed data are present) plus, when the
  problem includes delayed neutrons (``use_precursors``), the delayed
  production :math:`\sum_j \chi_{d,j,g}\gamma_j\,\nu_d\sigma_{f,g'}`.
  Holding the spectra and the delayed fraction fixed, column :math:`g'` of
  :math:`F` scales with :math:`\nu\sigma_{f,g'}`. In a material where
  :math:`\nu\sigma_{f,g'}=0`, column :math:`g'` is zero and does not define
  the spectrum. The relative sensitivity is zero there, and the absolute
  sensitivity raises ``ValueError`` unless the material is excluded.

The adjoint fluxes must be the reoriented adjoint solution produced by the
steady-state or k-eigenvalue solvers (see :doc:`../theory/adjoint`).

k-Eigenvalue Scaling
-----------------------

For k-eigenvalue problems, call
:py:meth:`pyopensn.post.CrossSectionSensitivityPostprocessor.ApplyKEigenvalueScaling`
after ``Execute()`` to convert the computed sensitivities into first-order
k-eigenvalue sensitivities, normalized by the fission-weighted inner product
:math:`\langle\phi^\dagger, F\phi\rangle` with the fission production matrix
:math:`F` above, built from the same forward/adjoint flux-moment sources
configured at construction. As above, this requires an actual forward and
adjoint pair of states:

.. code-block:: python

   # ... solve forward, then phys.WriteFluxMoments("forward_phi")
   # ... solve adjoint (phys now holds the adjoint state)

   sens = CrossSectionSensitivityPostprocessor(
       problem=phys,
       sensitivity_type="production",
       group=0,
       forward_flux_moments="forward_phi",
   )
   sens.Execute()
   sens.ApplyKEigenvalueScaling(k_eff=1.00123)
   result = sens.GetValue()

``adjoint_flux_moments`` is left unset here because ``phys`` already holds
the adjoint state at this point, so the default (current state) is correct
for that term; only the forward term needs to be pointed at the saved file.

For ``"sigma_t"``, the scaled result divides an inner product of the forward
and adjoint angular fluxes by an inner product of the forward and adjoint
flux moments. An eigenvector is defined only up to a constant factor, and two
solves of the same problem (for example, power iteration and the nonlinear
solver) can normalize it differently. For a term read from files, set both
the angular-flux and the flux-moment prefix to files written after the same
solve. A term taken from the current state reads both from the problem's
last solve. The postprocessor cannot check this. The other sensitivity types
use the flux moments in both the numerator and the normalization, so the
factor cancels.

``ApplyKEigenvalueScaling`` computes the normalization when it is called,
from the flux moments and cross sections at that time; the numerator comes
from ``Execute``. For ``"scatter"`` and ``"production"``, the flux moments
must be those that ``Execute`` read. For ``"sigma_t"``, they must come from
the same solves as the angular fluxes that ``Execute`` read. If the problem
is solved again, a flux file is rewritten, or the cross sections change
between the two calls, call ``Execute`` again before
``ApplyKEigenvalueScaling``.

Results
-------

After calling ``Execute()``, retrieve results with ``GetValue()``. The
return value is a 2D array indexed as ``result[region][column]``, where
``column`` runs over groups (``"sigma_t"``), scattering moments
(``"scatter"``), or is a single entry (``"production"``). It is a copy of the
values of the last successful ``Execute()``, k-eigenvalue scaled if
``ApplyKEigenvalueScaling()`` has succeeded since, so a later ``Execute()`` or
``ApplyKEigenvalueScaling()`` does not change an array returned earlier. If an
error from ``Execute()`` is caught, the values and the scaling state are still
those of the previous call:

.. code-block:: python

   sens.Execute()
   result = sens.GetValue()

   # Single region, sigma_t sensitivities for every group
   for group_index, value in enumerate(result[0]):
       print(f"Group {group_index}: {value}")

Surface Postprocessor
=====================

The :py:class:`pyopensn.post.SurfacePostprocessor` computes surface flux/current
integrals, maxima, minima, or area-weighted averages over boundary surfaces and
energy groups. It is specifically designed for discrete ordinates problems
and provides access to boundary partial currents and net currents.

Basic Usage
-----------

Create and execute a surface postprocessor:

.. code-block:: python

   from pyopensn.post import SurfacePostprocessor

   pps = SurfacePostprocessor(
      problem=phys,
      value_type="integral",
      current_type="net",
      boundaries=["xmin"],
   )
   pps.Execute()
   result = pps.GetValue()

Construction and ``Execute()`` are collective. Call them on every MPI rank.

Operation Types
---------------

The ``value_type`` parameter determines the reduction operation:

* ``"integral"`` — area-weighted integral of the selected current type
* ``"avg"`` — area-weighted average of the selected current type
* ``"max"`` — maximum value of the selected (face-integrated) current type on the surface
* ``"min"`` — minimum value of the selected (face-integrated) current type on the surface

The ``current_type`` parameter selects which component of the surface flux is
evaluated:

* ``"incoming"`` — partial current entering the domain. Values are negative, because
  inward directions have a negative dot product with the outward face normal.
* ``"outgoing"`` — partial current leaving the domain. Values are non-negative.
* ``"net"`` — net outward current: the outgoing partial current plus the signed
  (negative) incoming partial current. A negative net value means net inflow.

In RZ and 1D spherical geometry, integrals, extrema, and areas are physical.
They include the full angular extent of the geometry (the measure is
:math:`2\pi r` in RZ and :math:`4\pi r^2` in 1D spherical geometry), as
:py:meth:`ComputeLeakage` does.

The currents come from the last solve of the problem. After a time step with
:math:`\theta < 1`, they are at :math:`t^{n+\theta}`, the time at which the step
swept, as in the balance table of the transient solver. After a step with
:math:`\theta = 1`, the currents are at the end of the step.

The postprocessor combines the outgoing currents tallied by the sweeps of the
last solve with the incoming angular flux those sweeps used. A solve that stores
the angular flux records that incoming angular flux. Without a stored angular
flux, there is no record, and the postprocessor reads the incoming angular flux
from the boundaries as they are when ``Execute()`` runs. With
``use_source_moments``, the sweeps take no incoming angular flux from boundary
sources, so the postprocessor then takes zero for every boundary that is not
reflecting. The incoming and outgoing currents disagree, without an error, if
the boundary conditions or ``use_source_moments`` were changed after the solve,
for example with ``SetBoundaryOptions``. Store the angular flux, or solve again
before computing incoming or net currents.

Replacing the stored angular flux, with ``ZeroPsi``, ``ReadAngularFluxes``, or
restart data, discards the record but not the outgoing tallies, which keep the
values of the last sweep, or zero if no sweep has run. The currents then do not
describe the new angular flux. Solve again before computing them.

A time step that fails after its sweeps began to overwrite the stored angular
flux leaves an angular flux that mixes two time levels. ``Execute()`` then
raises an error for every current type, on every rank, until a solve completes,
``ZeroPsi`` is called, or restart data replace the angular flux.

Spatial Restriction
-------------------

A surface postprocessor must be restricted to one or more boundaries:

.. code-block:: python

   pps = SurfacePostprocessor(
      problem=phys,
      value_type="integral",
      current_type="net",
      boundaries=["xmin", "xmax"],
   )

Boundary names are the names the problem accepts in its boundary conditions.
On an orthogonal RZ mesh they are ``rmin``, ``rmax``, ``zmin``, and ``zmax``.

Optionally, restrict computation to one or more logical volumes to evaluate
only a portion of the specified boundaries:

.. code-block:: python

   from pyopensn.logvol import RPPLogicalVolume

   lv = RPPLogicalVolume(ymin=0.0, ymax=0.5, infx=True, infz=True)
   pps = SurfacePostprocessor(
      problem=phys,
      value_type="integral",
      current_type="net",
      boundaries=["xmin"],
      logical_volumes=[lv],
   )

Each logical volume produces one row of results. If no logical volumes are
specified, the entire surface of the named boundaries is used as a single region.

A logical volume selects whole boundary faces by their centroids. A face whose
centroid is inside the volume contributes all of its current, and a face whose
centroid is outside contributes none. The integral is not clipped to the part of
a face inside the volume. If a volume cuts through coarse faces, the selected
surface can differ from the intended one, so align face edges with the edge of
the volume or refine the mesh there. A logical volume that selects no faces on
any rank is an error.

Energy Restriction
-------------------

Similar to the volume postprocessor, you can restrict the computation to a
single group or a single groupset:

.. code-block:: python

   pps = SurfacePostprocessor(
      problem=phys,
      value_type="integral",
      current_type="net",
      boundaries=["xmin"],
      group=6,
   )

Or:

.. code-block:: python

   pps = SurfacePostprocessor(
      problem=phys,
      value_type="integral",
      current_type="net",
      boundaries=["xmin"],
      groupset=1,
   )

Results
-------

After calling ``Execute()``, retrieve results with ``GetValue()``. The return
value is a list of lists indexed as ``result[region][column]``. It is a copy of
the values of the last successful ``Execute()`` and is the same on every rank.
Before the first ``Execute()`` every value is zero. An ``Execute()`` that raises
an error leaves the values of the previous call, so ``GetValue()`` then does not
describe the current solution.

Result columns use compact, zero-based indices for each group restriction
rather than global group numbers:

* **No energy restriction** (default): all groups in the problem are evaluated;
  column ``c`` corresponds directly to global group ``c``.
* **Single-group restriction** (``group=g``): the result contains a single column,
  so column 0 corresponds to group ``g`` (for example, restricting to ``group=6``
  maps to column 0, accessed as ``result[region][0]``).
* **Groupset restriction** (``groupset=gs``): columns correspond to the groups
  within the specified groupset in order. If the groupset begins at group
  ``first_group``, column ``c`` maps to global group ``first_group + c``
  (for example, a groupset beginning at group 63 maps its first group to column 0,
  group 64 to column 1, and so on).

.. code-block:: python

   pps = SurfacePostprocessor(
      problem=phys,
      value_type="integral",
      current_type="net",
      boundaries=["xmin"],
   )
   pps.Execute()
   result = pps.GetValue()

   # No restriction: result[0] has one column per group in the problem
   for group_index, value in enumerate(result[0]):
      print(f"Group {group_index}: {value}")

With a single-group restriction:

.. code-block:: python

   pps = SurfacePostprocessor(
      problem=phys,
      value_type="integral",
      current_type="net",
      boundaries=["xmin"],
      group=6,
   )
   pps.Execute()
   result = pps.GetValue()

   # Single-group restriction: column 0 corresponds to group 6
   value_g6 = result[0][0]

With a groupset restriction:

.. code-block:: python

   pps = SurfacePostprocessor(
      problem=phys,
      value_type="integral",
      current_type="net",
      boundaries=["xmin"],
      groupset=1,
   )
   pps.Execute()
   result = pps.GetValue()

   # If groupset 1 begins at group 63, column c maps to group 63 + c:
   first_group = 63  # first group of groupset 1
   for col, value in enumerate(result[0]):
      print(f"Group {first_group + col}: {value}")

Complete Example
----------------

The following input solves a one-group fixed-source problem on the unit square
with vacuum boundaries. It then computes the net current through all four
boundaries and the outgoing current through the lower half of ``xmin``:

.. literalinclude:: ../../../test/python/modules/linear_boltzmann_solvers/pps/surface_pps_example.py
   :language: python
   :start-after: # [surface-pps-example-start]
   :end-before: # [surface-pps-example-end]
   :dedent: 4

On vacuum boundaries nothing enters the domain, so ``net_leakage`` equals the
sum of :py:meth:`ComputeLeakage` over the four boundaries and the
``outflow_rate`` of :py:meth:`ComputeBalanceTable`. The regression suite checks
both, along with the particle balance. The
:doc:`surface postprocessor tutorial </tutorials/workflows/postprocessing/surface_postprocessors>`
extends this example to incoming and outgoing currents per group, and to
several logical volumes on one boundary.

Other Useful Post-Processing Paths
==================================

For discrete ordinates problems, other useful output paths include:

* :py:meth:`GetPsi` for direct access to stored angular-flux arrays
* :py:meth:`ComputeLeakage` for boundary leakage
* :py:meth:`WriteAngularFluxes` and :py:meth:`ReadAngularFluxes` for angular
  flux storage and restart-style workflows

These are not field-function exports, but they are often part of the same
post-processing workflow.

Transient Workflows
===================

For transient problems, the usual pattern is:

1. advance the timestep,
2. update or create the desired field functions,
3. export or interpolate them,
4. repeat as needed.

If the transient workflow needs angular-flux output as well, the problem must
have been created with ``options={"save_angular_flux": True}`` from the start.

For example:

.. code-block:: python

   # Match the stop_time configured on the initialized transient solver.
   stop_time = 1.0e-1
   dt = phys.GetTimeStep()
   scalar_ff = phys.GetScalarFluxFieldFunction()[0]

   while phys.GetTime() < stop_time:
       solver.SetTimeStep(min(dt, stop_time - phys.GetTime()))
       solver.Advance()
       scalar_ff.Update()
       ...

   solver.SetTimeStep(dt)

This example keeps the normal timestep until the final step, which is shortened
to the remaining time when necessary. A manual ``Advance()`` loop must enforce
``stop_time`` itself; ``Execute()`` handles this automatically. The example
restores the normal timestep after the loop and refreshes the same field-function
object after each completed timestep. Creating a new field function after each ``Advance()`` is also valid,
but is usually unnecessary when the existing object supports ``Update()``.

Practical Guidance
==================

For most workflows:

* use :py:meth:`GetScalarFluxFieldFunction` for scalar flux,
* use :py:meth:`CreateFieldFunction` for power or XS-weighted derived outputs,
* use :py:meth:`GetAngularFieldFunctionList` only when angular information is
  actually needed,
* use :py:meth:`ExportMultipleToPVTU` for visualization output,
* use point interpolation for spot checks,
* use line interpolation for profiles,
* use volume interpolation for averages and integrated responses.
* call ``Update()`` before reusing a field function after the solver state
  changes, or create a fresh field function from the current state.

If a script is becoming complicated, it is often worth separating the solve and
the post-processing logic into different helper functions. That keeps the
transport setup readable and makes the output workflow easier to reuse.
