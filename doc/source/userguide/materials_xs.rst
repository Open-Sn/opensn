================================
Materials and Cross-Section Data
================================

In OpenSn, a "material" is represented by assigning a multi-group cross-section
object to one or more mesh block ids. The two main elements are:

* a :py:class:`pyopensn.xs.MultiGroupXS` object containing the macroscopic
  cross-section data, and
* an ``xs_map`` entry that associates that object with a list of ``block_ids``.

This section describes how to create and load cross-section data, how block id
mapping works in transport inputs, how OpenMC and native OpenSn cross-section
files are used, and how cross sections can be combined and inspected from
Python.

.. note::

   OpenSn does not distribute cross-section data. Users must supply their own
   multigroup cross-section libraries, either hand-written (see
   :ref:`loading-opensn-cross-section-files` below) or generated with a
   third-party tool such as `OpenMC <https://openmc.org>`_ or
   `Generate_MGXS <https://github.com/ragusa/Generate_MGXS>`_, a small
   OpenMC-based utility for quickly generating multigroup cross sections for
   use with OpenSn. See :doc:`../tutorials/modeling/cross_sections/introduction` for more detail.

Overview
========

The Python ``MultiGroupXS`` API has the following methods:

* :py:class:`pyopensn.xs.MultiGroupXS`
* :py:meth:`pyopensn.xs.MultiGroupXS.CreateSimpleOneGroup`
* :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromOpenSn`
* :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromOpenMC`
* :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromCEPXS`
* :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromRadiant`
* :py:meth:`pyopensn.xs.MultiGroupXS.Combine`
* :py:meth:`pyopensn.xs.MultiGroupXS.Scale`

The most common workflow is:

1. Create or load one or more :py:class:`pyopensn.xs.MultiGroupXS` objects.
2. Assign them to mesh block ids with ``xs_map``.
3. Pass that mapping directly to a transport problem, or update the problem
   later using :py:meth:`pyopensn.solver.LBSProblem.SetXSMap`.

.. note::

   OpenSn's Python interface works with *macroscopic* multi-group cross
   sections. If you combine two cross sections, the resulting object is another
   macroscopic cross section with density-weighted data.

Materials, Block IDs, and ``xs_map``
====================================

Mesh cells in OpenSn carry integer block ids. The transport problem uses those
block ids to decide which cross section applies in each cell.

Each entry in ``xs_map`` is a dictionary with:

* ``block_ids``: a list of mesh block ids
* ``xs``: a :py:class:`pyopensn.xs.MultiGroupXS` object

Example:

.. code-block:: python

   from pyopensn.mesh import OrthogonalMeshGenerator
   from pyopensn.xs import MultiGroupXS
   from pyopensn.aquad import GLCProductQuadrature2DXY
   from pyopensn.solver import DiscreteOrdinatesProblem

   meshgen = OrthogonalMeshGenerator(node_sets=[[0.0, 1.0, 2.0], [0.0, 1.0]])
   grid = meshgen.Execute()

   # Sets the block id for each cell to 0
   grid.SetUniformBlockID(0)

   xs_fuel = MultiGroupXS()
   xs_fuel.CreateSimpleOneGroup(sigma_t=1.0, c=0.7, velocity=1.0)

   problem = DiscreteOrdinatesProblem(
       mesh=grid,
       num_groups=1,
       groupsets=[
           {
               "groups_from_to": (0, 0),
               "angular_quadrature": GLCProductQuadrature2DXY(
                   n_polar=2,
                   n_azimuthal=4,
                   scattering_order=0,
               ),
           },
       ],
       xs_map=[
           {"block_ids": [0], "xs": xs_fuel},
       ],
   )

Every material must have at least ``num_groups`` groups. The problem uses
groups ``0`` through ``num_groups - 1`` of each material. Materials that carry
an energy group structure (OpenMC and CEPXS libraries, and OpenSn files with a
``GROUP_STRUCTURE`` section) must agree on the boundaries between these groups,
to a relative tolerance of ``1e-5``. Otherwise the problem is rejected. The
upper bound of group ``0`` and the lower bound of group ``num_groups - 1`` are
not compared, because libraries with the same group structure often use
different energy cutoffs, such as 20 MeV or 19.6403 MeV. Materials without a
group structure are not compared.

A material can have more groups than ``num_groups``. Its remaining groups are
omitted: they are not transported, and their flux is zero. This is exact only
if no omitted group scatters or produces particles into a simulated group, so
the problem is rejected otherwise. A typical use is a neutron-only problem
with a coupled neutron-photon library whose photon groups come last.
Scattering from simulated groups into omitted groups is a loss, which the
balance reports as ``inactive_transfer_rate``.

If multiple block ids should use the same material, put them in the same
``block_ids`` list:

.. code-block:: python

   xs_map = [
       {"block_ids": [0, 3, 7], "xs": xs_fuel},
   ]

If you need to replace the material assignment after problem construction, use
:py:meth:`pyopensn.solver.LBSProblem.SetXSMap` with the same ``xs_map``
structure.

.. important::

   If you call ``Scale``, ``CreateSimpleOneGroup`` or a ``LoadFrom...`` method on an
   assigned object after problem setup, including after solver ``Initialize``,
   call ``problem.SetXSMap(xs_map)`` on all ranks before the next accelerated
   solve. Pass the complete map even if only one material changed. This
   rebuilds the WGDSA and TGDSA operators and the diffusion coefficients for
   voids on both CPU and GPU. Power iteration initializes CMFD at each
   ``Execute``.

   GPU sweeps refresh total cross sections and inverse velocities. The GPU
   source kernel also refreshes scattering and prompt fission data. These
   updates alone leave the diffusion operators unchanged.

.. note::

   ``block_ids`` are mesh labels, not material names. A common and simple
   pattern is to assign one block id per material region when building the
   mesh, then map each region to its corresponding
   :py:class:`pyopensn.xs.MultiGroupXS` object.

Creating a Simple One-Group Cross Section
=========================================

For small tests, manufactured problems, and simple transients,
:py:meth:`pyopensn.xs.MultiGroupXS.CreateSimpleOneGroup` is the quickest way to
build a cross section.

.. code-block:: python

   from pyopensn.xs import MultiGroupXS

   xs = MultiGroupXS()
   xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.8, velocity=2.0)

This creates a one-group material with:

* ``sigma_t = 1.0``
* isotropic within-group scattering ratio ``c = 0.8``
* absorption implied by ``sigma_a = sigma_t * (1 - c)``
* inverse velocity populated from ``1 / velocity`` when ``velocity > 0``

This method is intentionally minimal. It is useful when you want a small,
explicit test problem without maintaining a cross-section file.

Inspecting a ``MultiGroupXS`` Object
====================================

The following properties and methods are available from Python for inspecting
cross section data:

* ``num_groups``
* ``scattering_order``
* ``num_precursors``
* ``is_fissionable``
* ``GetScaleFactor()``
* ``sigma_t``
* ``sigma_a``
* ``sigma_f``
* ``chi``
* ``nu_sigma_f``
* ``nu_prompt_sigma_f``
* ``nu_delayed_sigma_f``
* ``inv_velocity``
* ``energy_deposition``
* ``has_custom_xs(name)``
* ``get_custom_xs(name)``
* ``custom_xs_names()``

Example:

.. code-block:: python

   print(xs.num_groups)
   print(xs.sigma_t)
   print(xs.inv_velocity)

.. note::

   The Python getters expose the data that the solver will actually use. This
   makes them useful both for debugging file imports and for checking the
   results of operations such as :py:meth:`pyopensn.xs.MultiGroupXS.Combine` and
   :py:meth:`pyopensn.xs.MultiGroupXS.Scale`.

.. _loading-opensn-cross-section-files:

Loading OpenSn Cross-Section Files
==================================

Use :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromOpenSn` to load OpenSn's native
text cross-section format:

.. code-block:: python

   xs = MultiGroupXS()
   xs.LoadFromOpenSn("fuel.cxs")

This is often the most convenient format when:

* you want a small, readable input file under version control,
* you are defining benchmark or regression materials by hand, or
* you want direct control over prompt and delayed fission data.

.. note::

   The native OpenSn format is the best choice when you want an input file that
   can be edited and reviewed directly. OpenMC MGXS files are better when the
   data already exists in an HDF5 library and should be imported as-is.

Minimal OpenSn Format
---------------------

At minimum, an OpenSn cross-section file defines the number of groups and one or
more group-dependent cross sections. A small one-group example looks like:

.. code-block:: none

   NUM_GROUPS 1
   NUM_MOMENTS 1

   SIGMA_T_BEGIN
   0 1.0
   SIGMA_T_END

   SIGMA_A_BEGIN
   0 0.2
   SIGMA_A_END

   TRANSFER_MOMENTS_BEGIN
   M_GFROM_GTO_VAL 0 0 0 0.8
   TRANSFER_MOMENTS_END

For most transport materials, the most important top-level sections are:

* ``NUM_GROUPS``
* ``NUM_MOMENTS``
* ``GROUP_STRUCTURE_BEGIN`` ... ``GROUP_STRUCTURE_END`` (optional)
* ``SIGMA_T_BEGIN`` ... ``SIGMA_T_END``
* ``SIGMA_A_BEGIN`` ... ``SIGMA_A_END`` (optional)
* ``PARTICLE_TYPES_BEGIN`` ... ``PARTICLE_TYPES_END`` (optional; see
  "Particle Types and Coupled Neutron-Photon Data" below)
* ``TRANSFER_MOMENTS_BEGIN`` ... ``TRANSFER_MOMENTS_END`` (optional)
* ``INV_VELOCITY_BEGIN`` ... ``INV_VELOCITY_END`` or
  ``VELOCITY_BEGIN`` ... ``VELOCITY_END`` (optional)
* ``ENERGY_DEPOSITION_BEGIN`` ... ``ENERGY_DEPOSITION_END`` (optional; see
  :ref:`energy-deposition-native`)

Important details:

* ``NUM_MOMENTS`` is the number of scattering moments, not the maximum
  Legendre order. For example, ``NUM_MOMENTS 1`` means isotropic scattering
  only.
* If ``SIGMA_A`` is omitted, OpenSn will infer absorption from the total cross
  section and the zeroth transfer matrix when possible. With a
  ``PARTICLE_TYPES`` section, only the transfers to groups of the same species
  are subtracted (see "Particle Types and Coupled Neutron-Photon Data" below).
  A given ``SIGMA_A`` is never replaced.
* The transfer matrix entries use
  ``M_GFROM_GTO_VAL moment g_from g_to value``.
* The sections with one value per group or per precursor family (``SIGMA_T``,
  ``SIGMA_A``, ``SIGMA_F``, ``NU_SIGMA_F``, ``NU``, ``NU_PROMPT``,
  ``NU_DELAYED``, ``BETA``, ``CHI``, ``CHI_PROMPT``, ``INV_VELOCITY``,
  ``VELOCITY``, ``PRECURSOR_DECAY_CONSTANTS``, ``PRECURSOR_FRACTIONAL_YIELDS``
  and ``ENERGY_DEPOSITION``) take one ``index value`` entry per line. The
  zero-based index must be written with digits only: an index with a sign, a
  decimal point or an exponent, such as ``+1``, ``1.0`` or ``1e0``, is an
  error, so files written by other tools must use integer indices.
* Only whitespace or a ``#`` comment may follow the value of such an entry.
  Lines such as ``0 0.01abc``, ``0 0.01 0.02`` or ``1 2,5e-3`` are errors.

.. note::

   A practical rule is to keep the native file explicit when possible. Even if
   OpenSn can infer some quantities, files that provide the intended data
   directly are easier to review and less ambiguous.

Fission Data in OpenSn Files
----------------------------

For fissionable materials, OpenSn supports two main styles of input.

For prompt-only or steady-state fission data, the usual path is:

* ``SIGMA_F``
* either ``NU`` with ``CHI``, or ``NU_SIGMA_F`` together with enough data to
  infer the remaining quantities

For delayed-neutron problems, the file may additionally provide:

* ``NUM_PRECURSORS``
* ``NU_PROMPT``
* ``NU_DELAYED``
* ``CHI_PROMPT``
* ``CHI_DELAYED``
* ``PRECURSOR_DECAY_CONSTANTS``
* ``PRECURSOR_FRACTIONAL_YIELDS``

``NU_DELAYED`` is the total delayed neutron yield per fission. The fractional
yields partition it among the precursor families and are normalized on input to
sum to one, so absolute delayed fractions :math:`\beta_j` may also be given;
they are converted to :math:`\beta_j/\beta`.

OpenSn also supports an alternative ``PRODUCTION_MATRIX`` representation for
fission production. This is useful for advanced data preparation, but most user
inputs are clearer when written in terms of ``SIGMA_F``, ``NU`` or
``NU_PROMPT``/``NU_DELAYED``, and the corresponding spectra.

Each ``PRODUCTION_MATRIX`` entry is written as
``GPRIME_G_VAL g_to g_from value``: the first index is the group in which
fission neutrons are produced and the second is the group of the neutron that
causes fission, so ``value`` is :math:`\nu\sigma_f^{g_\text{from} \to g_\text{to}}`.
Despite the keyword name, the destination group comes first. For a separable
spectrum, the entry for ``(g_to, g_from)`` is :math:`\chi^{g_\text{to}}
\nu\sigma_f^{g_\text{from}}`:

.. code-block:: text

   PRODUCTION_MATRIX_BEGIN
   GPRIME_G_VAL 0 0 0.275
   GPRIME_G_VAL 0 1 0.330
   GPRIME_G_VAL 1 0 0.125
   GPRIME_G_VAL 1 1 0.150
   PRODUCTION_MATRIX_END

.. _energy-deposition-native:

Energy Deposition in OpenSn Files
---------------------------------

A native file may carry an energy deposition coefficient
:math:`\mathrm{ED}_g` for each group :math:`g`: the energy deposited per unit
group scalar flux. Without CSDA, the ``energy_deposition`` field function
(below) is :math:`\sum_g \mathrm{ED}_g\,\phi_g`, where :math:`\phi_g` is the
group-integrated scalar flux of the solution. The flux takes its units from
the problem's source; in a k-eigenvalue solve its scale is set by the solver's
normalization. :math:`\mathrm{ED}_g` is therefore an energy per unit length.
For example, coefficients in :math:`\mathrm{MeV/cm}` and a scalar flux in
:math:`\mathrm{cm^{-2}\,s^{-1}}` give an energy deposition rate density in
:math:`\mathrm{MeV\,cm^{-3}\,s^{-1}}`. OpenSn does not convert units, so any
consistent system works if every material uses the same one. The optional
section lists one ``group value`` entry per group, as ``SIGMA_T`` does:

.. code-block:: none

   NUM_GROUPS 2
   NUM_MOMENTS 1

   SIGMA_T_BEGIN
   0 1.0
   1 0.1
   SIGMA_T_END

   SIGMA_A_BEGIN
   0 0.5
   1 0.08
   SIGMA_A_END

   TRANSFER_MOMENTS_BEGIN
   M_GFROM_GTO_VAL 0 0 0 0.5
   M_GFROM_GTO_VAL 0 0 1 0.3
   M_GFROM_GTO_VAL 0 1 1 0.02
   TRANSFER_MOMENTS_END

   ENERGY_DEPOSITION_BEGIN
   0 0.01
   1 0.002
   ENERGY_DEPOSITION_END

The rules are:

* ``NUM_GROUPS`` must come before the section, which may appear at most once.
* Every value must be finite. The sign is not restricted.
* Groups that are not listed read as zero. More entries than groups is an
  error.
* :py:attr:`pyopensn.xs.MultiGroupXS.energy_deposition` holds the values read,
  one per group. A file without the section is read as before, and the
  property is empty.

The values are stored in the same data that
:py:meth:`pyopensn.xs.MultiGroupXS.LoadFromCEPXS` fills, so the rest follows
from existing behavior:

* ``problem.CreateFieldFunction("edep", "energy_deposition")`` gives
  :math:`\sum_g \mathrm{ED}_g\,\phi_g` in each cell when CSDA is not
  enabled. With ``csda_enabled=True``, ``energy_deposition`` is an alias of
  ``csda_energy_deposition`` (see :doc:`csda`). The imported values are read by
  the field function ``cepxs_energy_deposition``, which weights them by the
  scalar flux and adds the CSDA stopping-power and terminal cutoff
  contributions. The volume
  postprocessor's cross-section multiplier reads the imported vector by name
  and gives the per-group integrals over a logical volume, whose sum is the
  integral (see :doc:`post_processors`).
* ``Combine`` adds the values with the density weights, as for the other
  one-dimensional cross sections: for densities 0.3 and 0.7 the combined entry
  of each group is :math:`0.3\,\mathrm{ED}_a + 0.7\,\mathrm{ED}_b`. A
  material that lacks the section counts as zero; the result has the section if
  any input does.
* ``Scale(f)`` multiplies the values by ``f``, from the original baseline like
  the other data.

The section changes no transport or eigenvalue result. The data are read by
the ``energy_deposition`` field function (without CSDA), by the
``cepxs_energy_deposition`` field function, and by the volume postprocessor's
cross-section multiplier.

Delayed-Neutron Data and Solver Behavior
----------------------------------------

The problem option ``use_precursors`` (alias ``delayed_neutrons``; give only
one of the two names) selects the fission model of every solve on the problem:

* ``True`` (the default): prompt and delayed neutrons. Steady-state and
  k-eigenvalue fission sources include the delayed production, and transients
  produce delayed neutrons through the precursor equations.
* ``False``: prompt neutrons only, even if the cross sections have
  delayed-neutron data. Steady-state, k-eigenvalue and transient solves omit
  delayed neutrons, so a k-eigenvalue solve gives the prompt eigenvalue
  :math:`k_p`.

Because the option is set when the problem is created, a steady-state or
k-eigenvalue solution and a transient that follows it on the same problem use
the same model. The steady state is then an equilibrium of the transient.
Comparing k from a problem with ``use_precursors=True`` and :math:`k_p` from one
with ``False`` gives, for example, :math:`\beta_\mathrm{eff} = 1 - k_p/k`.

.. important::

   If ``use_precursors`` is ``True`` and any fissionable material in the
   active cross-section map contains precursor data, all fissionable materials
   in that map must contain compatible precursor data. Non-fissionable materials
   may have zero precursors. This avoids solving a mixed prompt-only and
   prompt-plus-delayed fission model by accident.

Native OpenSn delayed data is interpreted as follows:

* ``NU_PROMPT`` and ``CHI_PROMPT`` define the prompt fission production matrix.
* ``NU_DELAYED`` defines the delayed fission production by source group.
* ``PRECURSOR_FRACTIONAL_YIELDS`` partitions delayed production among precursor
  families. The yields are normalized when read.
* ``CHI_DELAYED`` defines each precursor family's delayed emission spectrum by
  destination group.
* ``PRECURSOR_DECAY_CONSTANTS`` are used for precursor concentrations and
  transient evolution; they do not change the steady-state k-eigenvalue.

With delayed neutrons, steady-state source assembly and k-eigenvalue
normalization add the delayed term

.. math::

   \sum_j \chi_{d,j,g}\,\gamma_j\,\nu_{d,g'}\Sigma_{f,g'}\phi_{g'}

to the prompt production matrix contribution. Here ``j`` is the precursor family
index, ``g`` is the destination group, and ``g'`` is the source group.

When the native ``PRODUCTION_MATRIX`` form is used, delayed-neutron precursor
data is currently not allowed in the same material. This avoids ambiguity over
whether the matrix already contains delayed production.

Particle Types and Coupled Neutron-Photon Data
----------------------------------------------

A native file may name the particle species of its groups with an optional
``PARTICLE_TYPES`` section. It holds one ``group name`` entry per group, and
the names are ``neutron``, ``photon``, ``electron``, and ``positron``
(lowercase). Every group must be listed exactly once. The section may appear
once, after ``NUM_GROUPS``:

.. code-block:: none

   PARTICLE_TYPES_BEGIN
   0 neutron
   1 photon
   PARTICLE_TYPES_END

The group index is written with digits only, and only whitespace or a ``#``
comment may follow the name. An unknown name, a missing or repeated group, an
index outside the groups, and a second section are errors. ``LoadFromOpenSn``
stores the species in the per-group particle types of the material, as
``LoadFromCEPXS`` does for its libraries, and ``Combine`` merges them as for
CEPXS data. A file without the section reads as before: the data have no
particle types (``particle_types`` is an empty list), the absorption is the
given ``SIGMA_A`` or, without one, is inferred from all transfers, and the check
on fission data below does not apply.

A coupled neutron-photon material writes the neutron-to-photon yields as
ordinary ``TRANSFER_MOMENTS`` entries. In the file below,
``M_GFROM_GTO_VAL 0 0 1 0.3`` is the production cross section of
photons in group 1 from group-0 neutrons, in the units of any other transfer
(the source multiplies it by the group-0 flux). The yield per collision is
this entry divided by the total cross section of group 0, here 1.0, so the two
coincide:

.. code-block:: none

   NUM_GROUPS 2
   NUM_MOMENTS 1

   PARTICLE_TYPES_BEGIN
   0 neutron
   1 photon
   PARTICLE_TYPES_END

   SIGMA_T_BEGIN
   0 1.0
   1 0.1
   SIGMA_T_END

   SIGMA_A_BEGIN
   0 0.5
   1 0.08
   SIGMA_A_END

   TRANSFER_MOMENTS_BEGIN
   M_GFROM_GTO_VAL 0 0 0 0.5
   M_GFROM_GTO_VAL 0 0 1 0.3
   M_GFROM_GTO_VAL 0 1 1 0.02
   TRANSFER_MOMENTS_END

Absorption follows from the species. If ``SIGMA_A`` is omitted, the absorption
of group :math:`g` is its total cross section minus the zeroth-moment
transfers out of :math:`g` into groups of the same species only. A transfer to
a group of another species is not subtracted as scattering: the receiving
species gains a source, and the loss of group :math:`g` stays in its
absorption. Groups whose species is unknown form one species of their own
and match only each other. A given ``SIGMA_A`` is used as it is. OpenSn logs one
warning for the file when a value differs from this inference by more than 1e-4
of the group's total cross section, about what rounding to five significant
digits can cause. In the file above, omitting ``SIGMA_A`` gives 0.5 for the
neutron group (1.0 - 0.5; the 0.3 photon yield is not subtracted as scattering,
so it stays in the absorption) and 0.08 for the photon group (0.1 - 0.02).

A file with the section is checked for one thing: fission data must vanish
outside the neutron groups. This covers ``SIGMA_F``, ``NU_SIGMA_F``, ``NU``,
``NU_PROMPT``, ``NU_DELAYED``, ``CHI``, ``CHI_PROMPT``, ``CHI_DELAYED``, and
the ``PRODUCTION_MATRIX`` entries whose destination or source group is not a
neutron group. Photofission and photons born in fission are not supported. The
error names the section and the group or entry. ``BETA`` is not checked.

The ``particle_types`` property of :py:class:`pyopensn.xs.MultiGroupXS` lists
the species of the groups as names (``"neutron"``, ``"photon"``,
``"electron"``, ``"positron"``, or ``"unknown"``). It is empty when the cross
sections have no particle types. A CEPXS library loaded without
``particle_order`` can give a list of ``"unknown"`` only.

An all-unknown list is the same as no list. The following are refused:

* ``Combine`` of typed and untyped inputs when an untyped input has a nonzero
  zeroth-moment transfer between groups that the combined cross section assigns
  to different species, also when its ``SIGMA_A`` was given. An absorption
  inferred without particle types subtracts such a transfer as scattering,
  where the species rule makes it a loss of the sending species. In the file
  above, a neutron-to-photon transfer of 0.3 from a neutron group with total
  1.0 and an in-group transfer of 0.5 would infer 1.0 - (0.5 + 0.3) = 0.2,
  where the species rule gives 0.5. Label the input.
  The absorption cross sections are combined as given, not inferred again.
  Different known species of one group in the inputs are refused as well.
* A problem whose materials give at least one group a known species, when a
  material without particle types has such a transfer between groups of
  different species, also when its ``SIGMA_A`` was given, for the same reason.
  The error names the block and the first crossing, and asks to label the
  material. Such transfers in higher moments only are not refused.
* Materials that assign different species to the same group, in one problem.
  The species of a group is the species any material gives it; materials
  without particle types, or with an unknown entry, take it from the others.
* Fission data of a material or an input without particle types, when it takes
  the species of the others (in ``Combine``) or of the problem, outside the
  neutron groups. The same rule as for a typed file applies: that data must
  vanish outside the neutron groups of the combination or of the problem. The
  problem error names the block.
* A typed material with fewer groups than the problem simulates. A material
  with more groups is read for its first groups only, as for any other
  material. The species of the extra groups do not change those of the problem,
  but they count in the absorption and in the inactive transfer of the balance
  table (see "Omitted groups" in :doc:`solvers`).
* CSDA transport with a material that has particle types, but not exactly as
  many as the problem has groups.
* Materials that give a group different species on different MPI ranks, or a
  species on some ranks only. Every rank raises the error, which names the
  group. Every rank must load the same cross sections.

A problem fixes the species of its groups when it is initialized. If the
particle types of a material change afterwards, for example when its cross
sections are reloaded in place, the steady-state, transient, and k-eigenvalue
solvers, the balance tables, and the CSDA charge-deposition field functions of
the problem raise an error when the species of the groups, resolved again from
the materials, differ from those the problem fixed; the error names the first
group that changed and its old and new species, or, in a solver when the ranks
no longer agree, the species of a group on two ranks. They also raise one when
a material without particle types has fission data outside the neutron groups
or a zeroth-moment transfer between groups of different species, which a new
problem refuses too, and when the materials no longer resolve to a map of
species, for example because two materials now assign different species to a
group. The error then reports the problem found in the materials. Every rank
raises it when any rank fails. Re-initialize the problem, for example by
setting its cross-section map again with
:py:meth:`pyopensn.solver.LBSProblem.SetXSMap`. A reload that keeps the species
of every group and breaks none of these rules passes this check, which covers
nothing else. If the reload changes the number of groups, the delayed-neutron
families, or the energy bounds of a CSDA material, create a new problem instead:
the old one can give wrong results without an error. The same holds after any
reload in a problem with an uncollided flux file, which must then be written
again with the new cross sections.

The section changes nothing else. The treatment of a file without the section
is unchanged. The importer for CEPXS files differs only in the absorption of
labeled libraries (see "Loading CEPXS-BFP Files").

.. note::

   Transfers between species are production terms, not scattering. A given
   ``SIGMA_A`` states the absorption directly. If you add ``PARTICLE_TYPES`` to
   a file whose ``SIGMA_A`` is net of all transfers, also those to other
   species, or leaves out the extra neutrons of (n,xn) transfers, the particle
   balance is wrong. Omit ``SIGMA_A`` or correct it.
   OpenSn logs the warning described above only if a value differs from the
   inferred absorption by more than 1e-4 of the total cross section, so the
   absence of a warning does not show that the absorption is correct.

Loading OpenMC MGXS Files
=========================

Use :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromOpenMC` to load cross sections
from an OpenMC multi-group HDF5 library. Delayed-neutron data is imported when
it is present in the OpenMC file.

.. code-block:: python

   xs_uo2 = MultiGroupXS()
   xs_uo2.LoadFromOpenMC(
       file_name="mgxs.h5",
       dataset_name="set1",
       temperature=294.0,
   )

Parameters:

* ``file_name``: the OpenMC MGXS HDF5 file
* ``dataset_name``: the material or dataset group to load
* ``temperature``: the requested temperature in kelvin
* ``extra_xs_names``: an optional list of additional named one-dimensional
  datasets to import as custom XS
* ``particle_types``: an optional list with the particle species of the
  groups, one name per group, from ``"neutron"``, ``"photon"``,
  ``"electron"``, and ``"positron"`` (lowercase). The default empty list gives
  no particle types

Example:

.. code-block:: python

   xs_hdpe = MultiGroupXS()
   xs_hdpe.LoadFromOpenMC(
       file_name="HDPE.h5",
       dataset_name="set1",
       temperature=294.0,
       extra_xs_names=["absorption"],
   )

.. note::

   When importing from OpenMC, OpenSn recomputes absorption from the imported
   total cross section and transfer matrix rather than trusting the OpenMC
   absorption dataset directly. This makes the imported data less sensitive to
   small inconsistencies or statistical noise.

   With ``particle_types``, the recomputed absorption subtracts only the
   transfers to groups of the same species, as for a native file, so the
   neutron-to-photon yields of a coupled library stay out of the neutron
   absorption. Fission data must then vanish outside the neutron groups. A
   wrong number of names, an unknown name, or fission data outside the neutron
   groups raises ``ValueError``. OpenMC libraries carry no species of their
   own, so label the groups when the library holds more than one species:

   .. code-block:: python

      xs_np = MultiGroupXS()
      xs_np.LoadFromOpenMC(
          file_name="coupled.h5",
          dataset_name="set1",
          temperature=294.0,
          particle_types=["neutron", "neutron", "photon", "photon"],
      )

   When delayed-neutron data is present, OpenSn also imports precursor-group
   information, prompt and delayed fission production, precursor decay
   constants, and delayed emission spectra (see
   :ref:`openmc-delayed-neutron-data`). Once imported, ``use_precursors``
   selects the fission model as described above.

What OpenMC Import Expects
--------------------------

The Python interface expects an OpenMC MGXS HDF5 file with:

* ``filetype = "mgxs"``
* a dataset group matching ``dataset_name``
* a temperature subgroup such as ``294K``

The imported object may include:

* total cross section
* transfer matrices
* inverse velocity
* fission cross section
* fission production data
* fission spectrum
* delayed-neutron data (see :ref:`openmc-delayed-neutron-data`)
* any requested named custom one-dimensional XS in ``extra_xs_names``

If the requested dataset or temperature is not present, the load fails with an
error.

.. _openmc-delayed-neutron-data:

OpenMC Delayed-Neutron Data
---------------------------

Delayed-neutron data is read when the file's ``delayed_groups`` attribute is
positive. Each delayed group becomes a precursor family. A fissionable dataset
must then give its delayed data in one of OpenMC's two vector forms (isotropic
representation; the matrix forms, with a ``nu-fission`` matrix, are not
supported):

* **beta form**, used whenever ``beta`` exists (as in OpenMC): ``nu-fission``,
  ``chi``, ``beta`` and ``decay-rate``. ``beta`` is the delayed fraction of each
  delayed group, with shape ``[delayed group]`` or ``[delayed group][group]``
  (by fissioning group). The delayed nu-fission of delayed group :math:`j` is
  :math:`\beta_{j,g}\,\nu\Sigma_{f,g}`, the prompt nu-fission is the rest, and
  prompt and delayed neutrons are born with ``chi``.
* **prompt/delayed form**: ``prompt-nu-fission``, ``delayed-nu-fission``
  (``[delayed group][group]``), ``chi-prompt``, ``chi-delayed``
  (``[delayed group][group]``) and ``decay-rate``. As in OpenMC, the total
  nu-fission is the sum of the prompt and delayed parts; ``nu-fission`` and
  ``chi`` are not needed. Without ``prompt-nu-fission`` the prompt part is
  ``nu-fission`` minus the delayed part, and without ``chi-prompt`` the prompt
  spectrum is ``chi`` (with a warning).

With one delayed group, one-dimensional ``[group]`` arrays are accepted for the
``[delayed group][group]`` datasets. The spectra are normalized to unit sum.
Data of the wrong shape, negative values, zero spectra, non-positive decay
rates, and delayed fractions that exceed the total are rejected.

An OpenSn precursor family has one fractional yield :math:`\gamma_j`, so its
share of the delayed neutrons is the same for every fissioning group. OpenSn
sets :math:`\gamma_j` to the family's share of the delayed nu-fission summed
over the groups,

.. math::

   \gamma_j = \frac{\sum_g \nu_{d,j,g}\Sigma_{f,g}}
                   {\sum_{j'} \sum_g \nu_{d,j',g}\Sigma_{f,g}} ,

and the delayed nu-fission to the sum over the families. This reproduces the
data exactly when each family's share does not depend on the fissioning group.
Otherwise the precursor concentrations, and the delayed production when the
families' spectra differ, are approximate; the import then warns with the
largest difference between a family's share in a group and its yield. When all
delayed neutrons share one spectrum, as in the beta form, the steady-state
delayed production is exact either way.

Loading CEPXS-BFP Files
=======================

Use :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromCEPXS` to load a material from a
Fortran-record binary CEPXS-BFP library:

.. code-block:: python

   xs = MultiGroupXS()
   xs.LoadFromCEPXS("plastic.bxslib", material_id=0)

Parameters:

* ``file_name``: the CEPXS binary library
* ``material_id``: the material id to load from the library
* ``csda_format``: whether to use OpenSn's CSDA CEPXS row convention
* ``particle_order``: optional particle names for the energy-reset blocks, in
  the order reported by CEPXS. Valid names are ``"electron"``, ``"photon"``,
  and ``"positron"``, with at most one block of each type. With
  ``particle_order``, or for a single-block CSDA library with nonzero stopping
  power (labeled electron), the groups carry particle species, and the
  absorption is inferred from the total cross section minus the zeroth-moment
  transfers to groups of the same species only, as for a native file with a
  ``PARTICLE_TYPES`` section. The transfers between species (for example
  photon to electron) are productions and are not subtracted from the
  absorption of the sending group. Without labels the absorption is
  inferred from all transfers, as before

For ordinary CEPXS transport data, leave ``csda_format`` at its default value of
``False``. For charged-particle CSDA transport, load the library with:

.. code-block:: python

   xs.LoadFromCEPXS("plastic_csda.bxslib", material_id=0, csda_format=True)

With ``csda_format=True``, OpenSn also imports stopping power. Both formats import
energy deposition and the named custom cross section ``charge_deposition``, which
the ``csda_charge_deposition`` field function uses. OpenSn infers a single block
with nonzero stopping power as electrons. A single zero-stopping-power material
remains unspecified and can inherit its species from another material.
Multi-block CSDA libraries require ``particle_order``.

See :doc:`csda` for the full CSDA workflow and solver restrictions.

Loading Radiant Files
=====================

Use :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromRadiant` to load a material from
an FMAC-M text library written by
`Radiant.jl <https://github.com/CBienvenue/Radiant.jl>`_:

.. code-block:: python

   xs = MultiGroupXS()
   xs.LoadFromRadiant("water.fmac", material_id=0)

Parameters:

* ``file_name``: the FMAC-M library
* ``material_id``: the zero-based material index in the library

The particle names in the file set the species of each group. Each species keeps
its own group structure, so photons and electrons may have different maximum and
cutoff energies. The values are macroscopic at the material density used by
Radiant. The import adds energy deposition and the named custom cross section
``charge_deposition`` when the library contains them. Absorption is derived from
the total cross section minus the P0 transfers out of the group into groups of
the same species; a transfer to a group of another species is a production of
that species and is not subtracted.
Libraries produced in Radiant's OpenSn CSDA mode store reals with 17
significant digits. Standard Radiant libraries store six significant digits, which can
shift the absorption derived from large total cross sections by about 1 cm\ :sup:`-1`.

For charged-particle CSDA transport, produce the library in Radiant's OpenSn
CSDA mode with ``Cross_Sections.set_opensn_csda(true)``. In that mode Radiant
uses its Boltzmann Fokker-Planck split, writes the group-averaged restricted
stopping powers in an extra FMAC-M record, and omits the restricted momentum
transfer. Soft collisions therefore slow particles down without deflecting them,
and elastic scattering stays in the transfer matrices. Radiant also leaves the
continuous slowing-down contributions out of the energy and charge deposition
data because OpenSn computes them from the stopping power. OpenSn rejects
libraries with momentum transfer, and libraries with stopping powers but no
group-averaged stopping powers. The OpenSn CSDA mode is available in a modified
version of Radiant. Contact the OpenSn developers for more information.

Custom Cross Sections
=====================

OpenSn supports named custom one-dimensional cross sections. These are useful
when a dataset should be carried alongside the standard transport data for later
inspection, combination, scaling, or use in derived field functions.

They enter a cross-section object in one of two ways:

* **OpenMC import** loads only the datasets you name in ``extra_xs_names``.
* **CEPXS import** always adds a fixed set of responses taken from the library:
  ``charge_deposition``, ``cepxs_charge_deposition``, and
  ``cepxs_secondary_production``. You do not select these by name. The
  ``csda_charge_deposition`` field function uses ``charge_deposition`` (see
  `Loading CEPXS-BFP Files`_).
* **Radiant import** adds ``charge_deposition`` when the library contains
  charge deposition data (see `Loading Radiant Files`_).

To load OpenMC datasets by name, use ``extra_xs_names``:

.. code-block:: python

   xs = MultiGroupXS()
   xs.LoadFromOpenMC(
       "HDPE.h5",
       "set1",
       294.0,
       extra_xs_names=["absorption", "heating"],
   )

Inspect them with:

.. code-block:: python

   print(xs.custom_xs_names())
   print(xs.has_custom_xs("heating"))
   print(xs.get_custom_xs("heating"))

Important behavior:

* custom XS are stored as named one-dimensional vectors
* they are preserved by :py:meth:`pyopensn.xs.MultiGroupXS.Combine`
* they are scaled by :py:meth:`pyopensn.xs.MultiGroupXS.Scale`

.. note::

   The Python API currently supports loading and reading custom XS, but it does
   not expose a direct Python method for creating or modifying custom XS entries
   by hand. In practice, custom XS are an import-and-use feature rather than a
   full custom-data authoring interface.

Combining Cross Sections
========================

Use :py:meth:`pyopensn.xs.MultiGroupXS.Combine` to build a new cross section by
combining existing ones with density weights.

.. code-block:: python

   xs_1 = MultiGroupXS()
   xs_1.CreateSimpleOneGroup(sigma_t=1.0, c=0.5)

   xs_2 = MultiGroupXS()
   xs_2.CreateSimpleOneGroup(sigma_t=2.0, c=1.0 / 3.0)

   xs_mix = MultiGroupXS.Combine([
       (xs_1, 0.5),
       (xs_2, 3.0),
   ])

``Combine`` returns a new :py:class:`pyopensn.xs.MultiGroupXS` object and does
not modify its inputs.

Combination semantics are:

* standard one-dimensional XS such as total and absorption are added
  with the supplied densities as linear weights
* transfer matrices are combined with the same density weighting
* custom one-dimensional XS are combined with the same density weighting
* precursor fractional yields and supplied total fission spectra are weighted
  by the fraction of the total fissile density

OpenSn sums the density weights of the fissionable inputs. If the sum is
less than :math:`10^{-12}`, the mixture is treated as nonfissionable and omits
fission and precursor data. The other cross sections still include the
contributions of these inputs.

At or above the cutoff, OpenSn adds the fission cross sections and
production matrices with the supplied density weights.
If any fissionable component with nonzero weight lacks a total spectrum,
the combined ``chi`` is empty. For example, a production matrix can have a
different emission spectrum for each incident group. The transport solve
uses the combined production matrix directly.

Important restrictions:

* all inputs must have the same number of groups
* all supplied energy bounds must agree for each group
* for a fissionable mixture, if any fissionable input provides precursor
  data, every fissionable input must provide them, including those with
  zero weight
* if inverse velocity is present, all inputs must have the same group-wise
  inverse velocity

.. note::

   ``Combine`` is intended for macroscopic mixing. The density values are
   weights in the macroscopic combination formula, not a request to renormalize
   the final material back to unit density.

Combining is often useful in transient tests where a composite material needs to
be built from two pre-existing macroscopic states.

Scaling Cross Sections
======================

Use :py:meth:`pyopensn.xs.MultiGroupXS.Scale` to scale the current cross
section in place:

.. code-block:: python

   xs.Scale(2.5)

Important behavior:

* scaling does not compound
* each call rescales from the original baseline data
* named custom XS are scaled together with the standard one-dimensional XS

The current factor can be queried with ``GetScaleFactor()``.

.. note::

   Non-compounding scaling is deliberate. It makes repeated parameter studies
   easier because ``Scale(0.5)`` followed later by ``Scale(2.0)`` means "scale
   relative to the original material" each time, not "multiply the current
   state again."

Choosing Between OpenSn and OpenMC Inputs
=========================================

As a practical guideline:

* use :py:meth:`pyopensn.xs.MultiGroupXS.CreateSimpleOneGroup` for very small
  analytic or regression-style problems
* use :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromOpenSn` when you want a small,
  readable, hand-maintained transport file
* use :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromOpenMC` when the source data
  already exists in an OpenMC MGXS library
* use :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromCEPXS` when the source data is
  a CEPXS-BFP binary library, including CSDA charged-particle data
* use :py:meth:`pyopensn.xs.MultiGroupXS.LoadFromRadiant` when the source data
  is a Radiant.jl FMAC-M library, including CSDA charged-particle data
* use :py:meth:`pyopensn.xs.MultiGroupXS.Combine` when you need a new
  macroscopic material formed from existing macroscopic materials

Practical Example
=================

The following example shows a common pattern with two materials and two mesh
regions:

.. code-block:: python

   from pyopensn.xs import MultiGroupXS
   from pyopensn.aquad import GLCProductQuadrature2DXY
   from pyopensn.solver import DiscreteOrdinatesProblem

   # Assume the mesh already has block ids 0 and 1 on its cells.
   grid = ...

   xs_air = MultiGroupXS()
   xs_air.LoadFromOpenSn("Air.cxs")

   xs_poly = MultiGroupXS()
   xs_poly.LoadFromOpenMC("HDPE.h5", "set1", 294.0, extra_xs_names=["absorption"])

   problem = DiscreteOrdinatesProblem(
       mesh=grid,
       num_groups=xs_air.num_groups,
       groupsets=[
           {
               "groups_from_to": (0, xs_air.num_groups - 1),
               "angular_quadrature": GLCProductQuadrature2DXY(
                   n_polar=2,
                   n_azimuthal=4,
                   scattering_order=1,
               ),
           },
       ],
       xs_map=[
           {"block_ids": [0], "xs": xs_air},
           {"block_ids": [1], "xs": xs_poly},
       ],
   )

This pattern covers most transport inputs:

* each material region gets a block id
* each block id is mapped to a :py:class:`pyopensn.xs.MultiGroupXS`
* the cross sections can come from either OpenSn files, OpenMC libraries, or a
  combined/simple source

Cautions and Best Practices
===========================

* Reuse the same :py:class:`pyopensn.xs.MultiGroupXS` object for multiple block
  ids when the material is truly identical.
* Use distinct objects when materials will be changed independently later with
  :py:meth:`pyopensn.solver.LBSProblem.SetXSMap`.
* Keep the number of groups, scattering order, and fission model consistent
  with the solver setup.
* When combining cross sections, ensure that group-wise inverse velocities match
  exactly if they are present.
* When importing from OpenMC, request only the extra named datasets that you
  actually need as custom XS.
* When importing CEPXS data for CSDA, use ``csda_format=True`` and keep each
  contiguous group range of one charged species inside one groupset.
* When importing Radiant data for CSDA, generate the library in Radiant's OpenSn
  CSDA mode and keep each contiguous group range of one charged species inside
  one groupset.

.. note::

   ``MultiGroupXS`` objects are mutable Python handles to shared C++ objects.
   If the same object is reused in multiple places, later mutation of that
   object affects every place that shares it.
