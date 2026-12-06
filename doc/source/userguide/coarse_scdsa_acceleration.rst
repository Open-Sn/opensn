=================
Coarse-Mesh SCDSA
=================

Coarse-mesh source-corrected diffusion synthetic acceleration speeds up
:py:class:`pyopensn.solver.PowerIterationKEigenSolver` through
:py:class:`pyopensn.solver.CoarseSCDSAAcceleration`. It uses the coarse meshes of
:doc:`CMFD acceleration <cmfd_acceleration>`, but corrects the transport flux additively instead
of by a ratio.

Each power iteration runs a transport update. The accelerator then forms the residual of the
transport equation left by the last sweep: the change of the scattering source over that sweep,
the change of the inward current of any angular fluxes the sweep lags, and the difference between
the fission source of the update and that of the new flux. It restricts the residual to the
coarse cells, solves a diffusion problem for the error and for ``k`` there, and adds the solution
to the transport scalar flux. A converged solution is the converged transport solution, for any
coarse mesh.

Compared with CMFD:

* The correction never divides by a coarse flux. Negative restricted fluxes, which a
  discontinuous discretization gives in reflectors and in thin cells, need no special treatment,
  and no coarse value is held at the transport flux.
* The coarse operator is a fixed diffusion operator with volume-averaged cross sections. It is
  assembled once per solve, does not depend on the iterate, and has no transport closure. In
  adjoint mode it is the transpose of the forward operator.
* The coarse problem is solved directly, for the correction and ``k`` together, by Newton's
  method on a bordered linear system. The factorization is reused while ``k`` changes little,
  so most updates need none.
* It needs about as many sweeps as CMFD or fewer on reactor lattices with pin-cell coarse meshes.
  CMFD is faster where pure absorbers sit next to strong scatterers, because its coarse coupling
  reproduces the transport currents.

Basic Usage
===========

The fragment below adds the accelerator to an existing
:py:class:`pyopensn.solver.DiscreteOrdinatesProblem` ``phys`` that meets the `Requirements`_. The
coarse mesh is the pin-cell lattice of a 17 x 17 assembly with a 1.26 cm pitch centered on the
origin.

.. code-block:: python

   from pyopensn.solver import CoarseSCDSAAcceleration, PowerIterationKEigenSolver

   accel = CoarseSCDSAAcceleration(
       problem=phys,
       coarse_mesh={"type": "reactor_lattice", "origin": [-10.71, -10.71],
                    "pitch": [1.26, 1.26], "shape": [17, 17]},
   )
   solver = PowerIterationKEigenSolver(problem=phys, acceleration=accel,
                                       sweeps_per_update=2,
                                       k_tol=1.0e-8, fission_source_tol=1.0e-6)
   solver.Initialize()
   solver.Execute()

``coarse_mesh`` and ``coarse_groups`` take every value that
:py:class:`pyopensn.solver.CMFDAcceleration` takes. A pin-cell lattice is the natural choice for
reactor problems.

Energy Collapse
===============

``coarse_groups`` splits the transport groups into consecutive coarse groups, by default only when
there are more than 16 groups. The coarse cross sections of a coarse cell are collapsed with a fixed
spectrum: the infinite-medium flux of the cell's homogenized material, driven by the fission source
of the whole problem. A coarse group uses this spectrum where it is finite and positive in every
transport group of the coarse group, which holds when the material absorbs and the fission source
reaches every group of the coarse group, directly or through scattering in the cell. Where it is
not, or where the cell's spectrum cannot be computed, the coarse group uses a flat spectrum, and a
warning reports the number of such coarse groups. The spectrum does not depend on the iterate, so
the coarse operator stays fixed. The correction of a coarse group returns to its transport groups
with the same spectrum, before the spatial prolongation.

Collapse reduces the coarse problem, whose direct factorization grows with the square of the
number of coarse groups per cell. It can cost convergence rate. Two transport groups per coarse
group usually cost little, and collapsing many groups to one or two coarse groups can take 20 to
70 percent more sweeps. CMFD loses more under the same collapse.

Optically Thick Coarse Cells
============================

A coarse cell many mean free paths thick cannot represent the error modes between one mean free
path and its own size, which a sweep barely damps. Next to vacuum the correction is then unstable.
The accelerator therefore splits every coarse cell thicker than ``max_coarse_cell_mfp`` (default 3)
transport mean free paths along an axis into equal intervals of that axis. The thickness uses the
transport cross section of the cell's homogenized material weighted by its infinite-medium
spectrum. Pin cells of light-water lattices are 2 to 3 mean free paths thick and are kept. An
assembly or a reflector region given as one coarse cell is split. The split is made once, and each
transport cell goes whole to the interval that holds its centroid, so a split cell can still be
somewhat thicker than ``max_coarse_cell_mfp``.

A coarse cell cannot be smaller than a transport cell. Transport cells many mean free paths thick,
such as black absorbers meshed with few cells, therefore still converge slowly or not at all.
Refine the transport mesh there, or use `Anderson Mixing`_. On transport cells 20 to 30 mean free
paths thick, nearly every correction can be skipped because the coarse solution changes sign. On
cells 5 to 6 mean free paths thick, Anderson mixing converges.

The limit of 3 mean free paths is not a guarantee. In small problems with vacuum on every side and
a 2D quadrature of 4 or 8 directions, coarse cells 2.5 to 3 mean free paths thick can overcorrect
one error mode by more than a factor of two, and the iteration then diverges. ``k`` can converge
while that mode grows, and the power iteration then reaches its iteration limit without reporting
convergence. Anderson mixing, ``max_coarse_cell_mfp`` of 2, or more directions converge these
problems.

Voids
=====

A coarse cell that is void in a group has no diffusion length. Its diffusion coefficient is capped
at 1000 V / S, with V its volume and S the area of its faces other than reflecting boundaries. The
error crosses a void unchanged, as a large diffusion coefficient models, and the cap keeps the
coarse matrix well conditioned. The cap applies to any coarse cell less than about 1/3000 of a
mean free path thick.

Safeguards
==========

The fundamental mode is positive. A correction that would take a coarse value below -0.001 times
the largest coarse flux is shortened to the longest step that does not, which keeps the iteration
from settling on a higher mode. A coarse value is the restricted transport flux of a coarse cell
in one transport group plus its correction. The test is made before the prolongation, which
blends the corrections of neighboring coarse cells, so the corrected flux at a transport node can
still be negative. A correction that would have to be shortened below 1% of its length, or whose
corrected flux has no positive fission production, is skipped.

Newton's method on the coarse problem converges to the eigenpair nearest its start, the ``k`` of
the previous power iteration. That ``k`` approaches the fundamental from below, so when the two
largest eigenvalues are close, Newton can find the second mode, which changes sign. When Newton
fails, or its correction would have to be shortened below 1% of its length, shifted inverse
iteration looks for the fundamental with ``k`` shifted 0.1%, 1%, and then 10% above the Newton
eigenvalue, and Newton refines what it finds. The correction is skipped only if none of these
gives a correction that keeps the coarse flux positive.

On a coarse mesh where the iteration is unstable, the iteration can settle at a state that is not a
transport eigenpair, with a correction that does not vanish. Convergence therefore also requires the
largest coarse correction of the last update, relative to the largest coarse flux, to be at most 100
times the power-iteration tolerance. The correction is measured in coarse groups, before it is
spread over their transport groups, and the flux is the restricted transport flux in transport
groups. The spectrum of a coarse group sums to one, so with energy collapse the ratio is at least
the one computed from the transport-group corrections. The tolerance is ``fission_source_tol``, or
``k_tol`` without it, but at least 1e-12, so the bound is never below 1e-10. A solve that stops at
such a state warns and does not report convergence.

Requirements
============

The residual must be known exactly, so the accelerator needs:

* the ``classic_richardson`` inner solver for every groupset, without WGDSA or TGDSA,
* one pass over the groupsets per power iteration (``max_ags_iterations`` unset or 1),
* diffusion data for every material,
* PETSc with SuperLU_DIST or MUMPS for the coarse direct solves.

CSDA problems and 1D spherical and 1D cylindrical geometry are not supported.

RZ problems are supported. OpenSn weights the cell integrals of an RZ problem by the radius, so
the accelerator weights the volumes and face areas of the coarse cells the same way.

Sweeps Per Update
=================

``sweeps_per_update`` of the power iteration solver sets the number of sweeps of every groupset
between corrections. With more than one, the solver's transport pass does all but the last sweep,
and the accelerator runs the last one itself, one sweep per groupset in order, so that the
scattering source of that sweep is known. The total number of sweeps per update is
``sweeps_per_update`` in both cases. The default is one. More sweeps per update make each
correction more effective, but they do not reduce the total number of sweeps by themselves, and
with or without Anderson mixing one sweep per update usually takes the fewest. Some problems
converge in fewer sweeps with more per update. More sweeps per update also mean fewer
corrections, which can matter where a correction costs a sizable fraction of a sweep. The total
number of sweeps, not the number of updates, is the measure of cost to compare.

Anderson Mixing
===============

``anderson_depth`` of :py:class:`pyopensn.solver.PowerIterationKEigenSolver` combines the last
``anderson_depth`` power iterations (Walker-Ni type II) after ``anderson_start`` plain iterations
(default 3). With coarse SCDSA, mixing is on by default with a depth of 5, and
``anderson_depth=0`` turns it off. The mixed
state is the scalar flux, the lagged angular fluxes of every groupset and k. The lagged fluxes
are the incoming fluxes of reflecting boundaries and of broken sweep cycles. Without them in the
state, mixing gains only for the first few iterations. Mixing needs ``fission_source_tol > 0``. An update whose correction was skipped does not enter the mixing
history, which starts anew after it. Mixing changes the path of the iteration, not its converged
solution.

Mixing removes error modes that the correction leaves decaying slowly or overshoots. The coarse
correction is a diffusion correction with a fixed operator, and it damps some transport error
modes poorly. In tall problems with vacuum ends, such as a full-height core with axial layers
several mean free paths thick, the axial mode can then decay so slowly that coarse SCDSA alone
needs hundreds of updates, and mixing reduces this to a few tens. Mixing also converges problems
whose correction overshoots an error mode and diverges. Depths of 5 to 8 work well.

Loosely coupled cores, whose two largest eigenvalues differ by less than about 0.1% (a dominance
ratio above 0.999), need mixing, which is why it is the default. The ratio of the flux in the coupled regions is then very
sensitive to the coupling, and the diffusion correction overshoots it, so that coarse SCDSA alone
does not converge.

The plain iterations before mixing starts let the large changes of k and of the flux shape from
the initial guess die out. These changes are far from the linear behavior that mixing assumes,
and mixing them can overshoot, which costs iterations. Plain iterations after that point spend
sweeps on the slowly decaying modes that mixing removes. The default of 3 suits a flat initial
guess. To choose ``anderson_start`` for a problem, run with ``verbose_outer_iterations`` and look
at the changes of k and of the fission source. If they grow or oscillate for several iterations
after mixing starts, start later. If the plain iterations already show a steady, slow decrease,
start earlier. Starts between 1 and 10 typically change the number of iterations by up to about
20 percent.

The mixer stores ``2 * anderson_depth + 2`` copies of the state. On large 3D problems the lagged
angular fluxes dominate this storage. Anderson mixing is available only with coarse SCDSA.

Prolongation
============

The correction is defined on the coarse cells. It reaches the transport nodes through a partition of
unity of compactly supported kernels centered on the coarse-cell centroids, with radius
``prolongation_radius`` (default 1.5) times the extent of each coarse cell along each axis. Where a
kernel reaches, the value at a node depends only on its position, so the correction is continuous
across coarse-cell faces on any coarse mesh. A node that no kernel reaches takes the correction of
its own coarse cell, which can jump between coarse cells. The first update of a solve that reaches
the prolongation warns with the number of such nodes, whether or not it keeps the correction, and a
larger ``prolongation_radius`` removes them. A correction that is constant in each coarse cell, or
that jumps at coarse faces, is unstable on coarse cells thicker than one to a few mean free paths.
Kernel radii below about 1.5 have the same problem.

Boundaries enter through extra kernels at the boundary faces. On a vacuum face the kernel carries
the face value of the coarse Marshak solution, so the correction falls toward the boundary as the
error does. Without it, a coarse cell thicker than a few mean free paths next to a vacuum face is
unstable. On a reflecting face the kernel sits at the mirror image of the coarse centroid and
carries the cell's value, so the centroid kernel and its image are symmetric about the face.
Other kernels without an image across the face, such as those of coarse cells farther from it, can
also reach the face, and the correction then has a nonzero normal gradient there.

Lagged Angular Fluxes
=====================

Opposing reflecting boundaries and broken sweep cycles make the sweep read the incoming angular
fluxes of the previous sweep. The change of their inward current over the last sweep is a surface
source of the error, which the accelerator adds to the residual of the reading cells. After the
correction, the lagged fluxes receive the isotropic part of the correction. A reflecting box, an
infinite medium, converges to the exact infinite-medium eigenvalue.

Cost
====

Per update the accelerator restricts three fine-mesh vectors, solves the bordered coarse system,
typically two to six times, with a factorization it keeps while ``1 / k`` changes by less than one
percent and the steps contract, and adds the prolonged correction. Over a solve this is typically a
few factorizations in tens of updates. Between updates it keeps two zeroth-moment vectors of the
transport mesh and the inward current of the lagged angular fluxes per transport cell and group. It
stores no face currents. During an update it also allocates a vector the size of the flux moments,
up to three more zeroth-moment vectors, and, for groupsets with lagged angular fluxes, a copy of
those fluxes. The flux-moment vector is as large as one zeroth-moment vector per flux moment. Every
rank holds the centroid, bounding box and boundary points of every coarse cell, as CMFD's global
aggregation holds its coarse-cell data. Each correction exchanges only the coarse values near a
rank's cells.

Diagnostics
===========

``verbose=True`` prints the Newton steps of each coarse solve and the eigenvalue of each
correction. A coarse solve that does not converge skips the correction for that power iteration
with a warning, and the power iteration keeps the transport update and its eigenvalue.
A correction skipped by the safeguards above also keeps the transport update.
``CoarseSCDSAAcceleration.GetNumSkippedCorrections()`` counts the corrections skipped for any of
these reasons. ``GetNumShortenedCorrections()`` and ``GetNumFactorizations()`` report the other
counts after a solve.
