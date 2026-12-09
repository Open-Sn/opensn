==================
SCDSA Acceleration
==================

:py:class:`pyopensn.solver.SCDSAAcceleration` accelerates
:py:class:`pyopensn.solver.PowerIterationKEigenSolver` with a diffusion correction on the
transport mesh's own nodes. It is the fallback for problems whose transport cells are optically
thick. Use :doc:`CMFD <cmfd_acceleration>` first. CMFD is cheaper per power iteration, but its
coarse cells cannot be finer than the transport cells, so its convergence rate approaches one as
the transport cells become thick (see :ref:`cmfd-optically-thick`), and it skips corrections where
thick cells give negative restricted fluxes. SCDSA has no coarse mesh and keeps its effect in
thick cells.

After each transport update, SCDSA solves a diffusion k-eigenvalue problem for the correction of
the scalar flux, discretized with the modified interior penalty (MIP) method on the transport
cells. It adds the correction to the scalar flux and to the lagged angular fluxes that the next
sweep reads, at opposing reflecting boundaries and where a sweep cycle is broken. The correction
vanishes when the transport iteration has converged, so a converged SCDSA solution is the
converged transport solution. The :doc:`theory manual <../theory/iterative>` derives the
correction.

Basic Usage
===========

.. code-block:: python

   from pyopensn.solver import PowerIterationKEigenSolver, SCDSAAcceleration

   scdsa = SCDSAAcceleration(problem=phys)
   solver = PowerIterationKEigenSolver(problem=phys, acceleration=scdsa, k_tol=1.0e-8)
   solver.Initialize()
   solver.Execute()

SCDSA works with any number of groupsets, both sweep types, and every within-group method. The
cheapest transport update is one sweep of each groupset: ``inner_linear_method="classic_richardson"``
and ``l_max_its=1``. SCDSA needs the scattering residual of a single sweep. When the transport
update is not one classic Richardson sweep of every groupset, for example with GMRES, WGDSA or
TGDSA, several within-group iterations, or several passes over the groupsets, SCDSA follows the
update with one more sweep of each groupset. ``sweeps_per_update`` on the power iteration solver
sets the within-group iterations of every groupset while the solver runs. With SCDSA its default,
``0``, keeps each groupset's own settings.

Options
=======

``coarse_groups``
  The number of coarse energy groups of the correction. Each coarse group is a contiguous range of
  transport groups, collapsed with the infinite-medium spectrum of each material. The default,
  ``0``, keeps up to 16. Fewer coarse groups make each correction cheaper and usually less
  effective.

``dominant_mode_solver``
  The solver of the dominant diffusion eigenpair, from which the first correction starts:
  ``"arnoldi"``, a restarted Arnoldi iteration built into OpenSn, or ``"slepc"``, SLEPc's
  Krylov-Schur method, which requires OpenSn built with SLEPc. Both give the same eigenpair.

``petsc_options``
  PETSc options for the linear solver of the correction, with prefix ``<name>newton_``, and for the
  solver of the dominant eigenpair, with prefix ``<name>dominant_``. ``<name>`` is the
  accelerator's ``name``, ``SCDSAAcceleration`` by default. The options apply only while SCDSA
  solves, so accelerators of other problems are not affected.

``verbose``
  Logs the Newton iterations of each correction and the number of factorizations.

The correction is solved to tolerances that follow the change of the transport update, so it has
no tolerances of its own. SCDSA rejects the inherited parameters ``l_abs_tol``, ``max_iters``,
``pi_max_its``, and ``pi_k_tol``. It accepts only ``sdm="pwld"``: a continuous correction of the
discontinuous transport flux loses its effect in thick cells.

Cost
====

The correction has one unknown per transport node and coarse group. Before the first correction,
SCDSA assembles its operators and computes the dominant diffusion eigenpair, once per solve. Each
correction then takes a few Newton iterations, each a sparse linear solve. SCDSA factorizes with
SuperLU_DIST or MUMPS when the estimated memory of the factorization is at most 1 GiB per MPI
rank, otherwise it uses FGMRES with an additive Schwarz preconditioner. Later corrections reuse the
factorization of earlier ones while k changes little, so most corrections cost only triangular
solves. The setup and the factorizations grow with the number of nodes and coarse groups but not
with the number of directions, so SCDSA pays off best with many directions. With few directions
and thin cells, CMFD is usually faster.

Skipped Corrections
===================

SCDSA skips a correction, and that power iteration keeps the transport update and its k, for
these reasons:

``linear_solve_not_accepted``
  A freshly factorized linear solve of Newton's method has a backward error above the linear
  tolerance. Use ``petsc_options`` for a stronger solver, or fewer coarse groups.

``newton_not_converged``
  Newton's method did not converge within its iteration limit, or converged to a k that is not
  positive.

``invalid_corrected_flux``
  The corrected flux does not have a positive, finite fission production.

SCDSA warns of each skip in the first five power iterations, or of every skip with
``verbose=True``, and once after five consecutive skips, when the power iteration proceeds without
acceleration. ``SCDSAAcceleration.GetNumSkippedCorrections()`` reports the count
after a solve. A corrected update and a skipped one are steps of different iterations, so the
power iteration tests convergence only once its last three updates were all corrected or all
skipped.

Limitations
===========

* SCDSA requires diffusion data for every material, PETSc with SuperLU_DIST or MUMPS, and a
  problem without CSDA.
* SCDSA is a linear diffusion correction. Where regions are coupled only weakly, for example fuel
  regions separated by thick absorbing or scattering layers, the two largest eigenvalues of the
  problem can be closer together than the diffusion approximation resolves. The correction then
  misjudges the slowest error mode: Newton's method can fail, and corrections it does apply can
  move the iterate away from the solution. The power iteration then stops without converging and
  reports why. Use CMFD for such problems, whose closure reproduces the transport currents.
* With optically thick regions, the fission-source convergence test has a floor (see
  :ref:`the fission-source floor <keigen-fission-source-floor>`).
