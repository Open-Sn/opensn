.. _pyapi:

Python API
==========

.. currentmodule:: pyopensn


Math
----

Spherical harmonics
^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   math.Ylm

Point
^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   math.Vector3

Function wrappers
^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: function.rst

   math.VectorSpatialFunction
   math.AngularFluxFunction
   math.AngularFluxTimeFunction


Angular quadrature
------------------

Quadrature points
^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   aquad.QuadraturePointPhiTheta

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   aquad.HarmonicIndices

Base class
^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   aquad.AngularQuadrature

Product quadratures
^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   aquad.ProductQuadrature
   aquad.CurvilinearProductQuadrature

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   aquad.GLProductQuadrature1DSlab
   aquad.GLCProductQuadrature2DXY
   aquad.GLCProductQuadrature3DXYZ

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   aquad.GLCProductQuadrature2DRZ
   aquad.GLProductQuadrature1DSpherical

Triangular quadrature
^^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   aquad.TriangularQuadrature

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   aquad.GLCTriangularQuadrature2DXY
   aquad.GLCTriangularQuadrature3DXYZ

Lebedev quadrature
^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   aquad.LebedevQuadrature2DXY
   aquad.LebedevQuadrature3DXYZ

Simplified LDFES quadrature
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   aquad.SLDFEsqQuadrature3DXYZ
   aquad.SLDFEsqQuadrature2DXY


Field functions
---------------

Base class
^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   fieldfunc.FieldFunction

Grid-based
^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   fieldfunc.FieldFunctionGridBased

Interpolation
^^^^^^^^^^^^^

Field functions returned by solver methods such as
``GetScalarFluxFieldFunction(...)``, ``CreateFieldFunction(...)``, and
``GetAngularFieldFunctionList(...)`` are snapshots of the solver state at the
time of the call. To obtain field functions from a newer solver state, call the
corresponding solver method again.

Field-function interpolators are configured by assigning a field function and
any geometry- or operation-specific settings, then calling ``Execute()``.
``Execute()`` rebuilds any required internal interpolation state each time it is
called; no separate initialization step is required.

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   fieldfunc.FieldFunctionInterpolation
   fieldfunc.FieldFunctionInterpolationPoint
   fieldfunc.FieldFunctionInterpolationLine
   fieldfunc.FieldFunctionInterpolationVolume


Mesh
----

Mesh
^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   mesh.Mesh

Surface mesh
^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   mesh.SurfaceMesh

Mesh generator
^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   mesh.MeshGenerator

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   mesh.ExtruderMeshGenerator
   mesh.OrthogonalMeshGenerator
   mesh.FromFileMeshGenerator
   mesh.SplitFileMeshGenerator
   mesh.DistributedMeshGenerator

Graph partitioner
^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   mesh.GraphPartitioner

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   mesh.KBAGraphPartitioner
   mesh.LinearGraphPartitioner
   mesh.PETScGraphPartitioner


Logical volume
--------------

Base class
^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   logvol.LogicalVolume

Logical volume types
^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   logvol.BooleanLogicalVolume
   logvol.RCCLogicalVolume
   logvol.RPPLogicalVolume
   logvol.SphereLogicalVolume
   logvol.SurfaceMeshLogicalVolume


Response evaluator
------------------

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   response.ResponseEvaluator


Source
------

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   source.PointSource
   source.VolumetricSource

.. note::

   A source caches cell data for the problem that most recently initialized it. Reusing it with a
   different mesh replaces that data and can break the earlier problem. Prefer a separate source
   object for each problem. Share one only when both problems use the same mesh and partitioning.


Post-processors
----------------

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   post.VolumePostprocessor
   post.CrossSectionSensitivityPostprocessor
   post.SurfacePostprocessor


Cross section
-------------

CEPXS-BFP charged-particle CSDA data is loaded through
``xs.MultiGroupXS.LoadFromCEPXS(..., csda_format=True)``, and Radiant.jl
FMAC-M data through ``xs.MultiGroupXS.LoadFromRadiant``. CSDA is enabled for
``solver.DiscreteOrdinatesProblem`` with ``options={"csda_enabled": True}``.
See :doc:`/userguide/csda` for the supported workflow, restrictions, and
balance/output names.

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   xs.MultiGroupXS


Problem
-------

.. note::

   **Forward/adjoint mode transitions are destructive by design.**
   In Python there are two valid ways to set mode:

   1. Set ``options={'adjoint': ...}`` in the problem constructor.
   2. Call ``problem.SetAdjoint(...)`` after construction.

   A mode change clears point and volumetric sources and source moments,
   replaces isotropic and arbitrary boundary sources with vacuum, and zeros
   the fluxes and precursor concentrations. Vacuum and reflecting boundaries
   are preserved. Before solving, supply the driving terms for the new mode.
   With ``use_source_moments=True``, read new source moments.
   See :doc:`/userguide/adjoint_response`.

   OpenSn reinitializes the materials for the new mode and preserves the
   block-id to cross-section map. When switching back to forward mode, the
   problem reads the forward data of the mapped cross-section objects even
   though those objects stay in adjoint mode.

   Adjoint mode is applied to the mapped ``MultiGroupXS`` objects themselves,
   which builds their transposed transfer and production data. The transport
   mode belongs to each problem, so problems that share a cross-section object
   can run in different modes. A change to the object, such as ``Scale``, is
   seen by every problem that uses it.

Base class
^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   solver.Problem
   solver.LBSProblem

Uncollided problem
^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   solver.UncollidedProblem
   solver.UncollidedSolver

Discrete ordinates problem
^^^^^^^^^^^^^^^^^^^^^^^^^^

.. note::

   **Steady-state <-> transient mode transitions are non-destructive for problem setup.**
   Calling ``SetTimeDependentMode()`` or ``SetSteadyStateMode()`` preserves:

   - mesh and discretization,
   - block-id to cross-section mapping,
   - boundary conditions and source definitions,
   - scalar flux moments (``phi_new``/``phi_old`` state).

   For ``SetTimeDependentMode()``, OpenSn needs angular fluxes
   (``psi``) for the transient RHS time term. That means
   ``save_angular_flux=True`` must already be enabled on the problem.

   For ``SetSteadyStateMode()``, transient-only internals are reset, but the
   configured angular-flux storage setting is otherwise unchanged.

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   solver.DiscreteOrdinatesProblem

Discrete ordinates curvilinear problem
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   solver.DiscreteOrdinatesCurvilinearProblem


Solvers
-------

Solver base class
^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   solver.Solver

Steady state source solver
^^^^^^^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   solver.SteadyStateSourceSolver

Transient solver
^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   solver.TransientSolver

Non-linear k-eigen
^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   solver.NonLinearKEigenSolver

Power iteration solver
^^^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   solver.PowerIterationKEigenSolver

SLEPc k-eigen solver
^^^^^^^^^^^^^^^^^^^^

.. note::

   This solver is available only in builds configured with ``OPENSN_WITH_SLEPC=ON``.

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   solver.SLEPcKEigenSolver


Acceleration methods
--------------------

Discrete ordinates k-eigen acceleration base class
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   solver.DiscreteOrdinatesKEigenAcceleration

Discrete ordinates k-eigen acceleration
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   solver.SCDSAAcceleration
   solver.SMMAcceleration
   solver.CMFDAcceleration


Multiphysics coupling
---------------------

.. note::

   This module is available only in builds configured with
   ``OPENSN_WITH_PRECICE=ON``. See :ref:`precice_coupling`.

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: python.rst

   coupling.PreciceAdapter


Logging
-------

These functions write to the OpenSn log, which starts every line with the rank
and the elapsed program time. They are in ``pyopensn.context`` in the console
and the module.

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   context.Log
   context.LogWarning
   context.LogError


Settings
--------

.. note::

   In the console, the command-line options listed by ``opensn --help`` also
   set these.

Logs
^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   context.SetVerbosityLevel
   context.UseColor
   context.EnablePETScErrorHandler

Caliper configuration
^^^^^^^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   context.SetCaliperConfig
   context.EnableCaliper

Argument vector
^^^^^^^^^^^^^^^

.. autosummary::
   :toctree: generated
   :nosignatures:
   :template: noinit.rst

   context.InitializeWithArgv
