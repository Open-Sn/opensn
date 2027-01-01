Iterative Solution Algorithms
=============================

The Adams-Larsen review paper is a good reference for fast iterative
schemes for discrete-ordinates particle transport calculations
:cite:t:`adams_larsen_iter_methods`.

Multigroup Solution Process: Background
---------------------------------------

The transport equation needs to be solved for each group :math:`g`
(:math:`1 \le g \le G`). In operator notation, this is written as

.. math:: L_g \Psi_g = M \Sigma_{g\to g}\Phi_{g}  + \sum_{g'<g} M \Sigma_{g'\to g}\Phi_{g'} + \sum_{g'>g} M \Sigma_{g'\to g}\Phi_{g'} + Q_{\text{ext},g } \,.

| For fast groups, there is no upscattering and the transfer operator
  :math:`\Sigma_{g'\to g}` is lower triangular and one simply solves

  .. math:: L_g \Psi_g =  M \Sigma_{g\to g}\Phi_{g} +  Q_g \,,

  where the source term :math:`Q_g`

  .. math:: Q_g = \sum_{g'<g} M \Sigma_{g'\to g}\Phi_{g'} + Q_{\text{ext},g}

  is already known from downscattering from higher groups and from the
  external source definition.

| For thermal groups, upscattering can become significant and thermal
  iterations (iteration index th) are required

  .. math:: L_g \Psi^{\text{(th+1)}}_g =  M \Sigma_{g\to g}\Phi^{\text{(th+1)}}_{g} +  Q^{\text{(th)}}_g

  where the source term :math:`Q^{\text{(th)}}_g` contains fully known
  contributions from the external source and downscattered particles,
  while the upscattering contributions have been lagged at the previous
  thermal iteration:

  .. math:: Q_g = \sum_{g'<g} M \Sigma_{g'\to g}\Phi_{g'} +  \sum_{g'>g} M \Sigma_{g'\to g}\Phi^{\text{(th)}}_{g'} + Q_{\text{ext},g} \,.

Source Iteration and Krylov Solvers
-----------------------------------

For each group, scattering within-group must also be resolved. Omitting
the group indexing for brevity, the within-group problem can be stated
as follows

.. math::

   \begin{cases}
       \text{Perform a transport sweep: } &\Psi =  L^{-1} \left( M\Sigma \Phi  + Q \right)  \\
       \text{Update the flux moments:   }&\Phi = D \Psi
   \end{cases}

where :math:`Q` contains the external, downscattering, and upscattering
contributions).

Source Iteration:
~~~~~~~~~~~~~~~~~

In the Source Iteration (SI) method
:cite:t:`adams_larsen_iter_methods`, the flux moments are
lagged at iteration :math:`i` to yield the following iterative strategy

.. math::

   \begin{cases}
       \Psi^{(i+1)} =  L^{-1} \left( M\Sigma \Phi^{(i)}  + Q \right)   \\
       \Phi^{(i+1)} = D \Psi^{(i+1)}
   \end{cases}

SI therefore requires the action of :math:`L^{-1}`, known as a transport
sweep. SI is known to converge slowly (i.e., requires many iterations)
in configurations that have a large amount of scattering (i.e., when the
scattering ratio is close to 1) and that are not leakage-dominated
(i.e., when the domain is several mean-free-path thick).

Convergence checks are performed using differences in successive
iterates :math:`\Phi^{(i+1)}` and :math:`\Phi^{(i)}`, using L-2 norm or
pointwise relative error. To avoid false convergence, a factor of
1-spectral radius is typically added

.. math:: \frac{\| \Phi^{(i+1)} - \Phi^{(i)} \|}{\|\Phi^{(i+1)}\|} \le (1-\varrho) \texttt{tol} \,,

with ``tol`` the user-supplied tolerance and where the spectral radius
is estimated as

.. math:: \varrho = \frac{\| \Phi^{(i+1)} - \Phi^{(i)} \|}{\| \Phi^{(i)} - \Phi^{(i-1)} \|} \,.

OpenSn's classic Richardson solver and pointwise AGS convergence check use
ratios of successive maximum pointwise relative changes for this estimate.
The change of each flux moment is relative to the larger of its own magnitude
and the scalar flux at the same node and group. A higher moment that is
negligible next to the scalar flux, such as an anisotropic moment of an
isotropic solution, holds only round-off; relative to its own magnitude, its
change would not settle until the iterate is stationary to machine precision.
These changes are not squared, so no square root is taken. The estimate is
the single ratio on the second iteration and is otherwise the larger of the
last two ratios, clamped to :math:`[0, 1]`, so that one unusually small ratio
of an irregularly converging (for example, DSA-accelerated) iteration does not
end it early. One change does not measure a rate. On the first iteration the
estimate is zero, except that a classic Richardson solve that follows an
earlier solve of the same groupset, in a later AGS pass, power iteration or
time step, continues that iteration and starts from its rate. Its first change
is then also tested against :math:`(1-\varrho)\,` ``tol``. For the same
reason the change tested is the larger of the latest change and the change
expected from the previous one, :math:`\varrho` times the previous change.
No fixed floor is applied to the tolerance; only changes below the round-off
level of a relative change (:math:`100\,\epsilon_{\text{machine}}`) pass
regardless of :math:`\varrho`.

The default AGS check tests a residual instead of a change. With the flux of
the other groupsets held at their latest values, the system of groupset
:math:`g` is :math:`(I - T_g)\,\Phi_g = b_g`, where :math:`T_g` applies the
within-groupset sources and a sweep, and :math:`b_g` is the sweep of every
other source, including the scattering and fission from the other groupsets.
:math:`\Phi_g` holds the unknowns of the groupset solve: the flux moments of the
groupset and, when the sweep lags angular fluxes at reflecting boundaries or in
sweep cycles, those angular fluxes. The norms below are taken over all of them.
Each groupset solve starts from the current :math:`\Phi_g` and measures the
residual of that iterate before it iterates,

.. math:: r_g = b_g - (I - T_g)\,\Phi_g \,,

which is the change that one sweep would make. The PETSc inner methods measure
:math:`\|r_g\|_2 / \|b_g\|_2`, or with a left preconditioner :math:`P` the
ratio :math:`\|P r_g\|_2 / \|P b_g\|_2`, which is the quantity that their own
tolerance bounds. When the norm in the denominator is at most :math:`10^{-25}`,
the residual is not divided by it. A single PETSc Richardson iteration
(``l_max_its = 1``) only sweeps, :math:`\Phi_g' = T_g\,\Phi_g + b_g`, and
measures :math:`\|\Phi_g' - \Phi_g\|_2 / \|\Phi_g'\|_2`: the same residual,
divided by the norm of the swept flux rather than of :math:`b_g`. When the swept
flux is zero, the residual is 0 if the iterate is also zero and 1 otherwise.

Classic Richardson measures the maximum pointwise relative change of the flux
moments in its first iteration, each relative to the larger of its own
magnitude and the scalar flux at the same node, divided by
:math:`1-\varrho_g`, where
:math:`\varrho_g` is the rate estimate of its iterations, from the same solve
or, when that solve is too short to estimate it, from an earlier solve of the
groupset. With WGDSA or TGDSA, that change includes the correction of the
accelerator, so it is the residual :math:`r_g` preconditioned by the
accelerated iteration rather than the change of one sweep. Its own test
compares the same change with :math:`(1-\varrho_g)\,` ``tol``, so the residual
is in the measure of that test. A change below the round-off level is not
scaled. A groupset that has never measured a rate reports the unscaled change,
and a latest rate estimate of 1 gives an infinite residual. The estimate is the
larger of the last two ratios, clamped to 1, so a rate of 1 does not prove that
the iteration does not contract, but with it the change bounds no error, and
the infinite residual is the conservative result. The rate kept is the latest
one measured from a change above round-off, since changes at round-off give no
rate. The reported residual is the larger of this scaled change and the
unscaled pointwise change of the lagged angular fluxes in the first iteration,
which its own test also requires to be below ``tol``. A solve that makes no
iteration (``l_max_its = 0``) measures nothing and reports an infinite
residual.

When the groupsets use different inner methods, each residual is in the
measure of its own groupset, and the AGS test requires each to meet ``tol``.
The groupsets are solved in turn, so the residual of groupset :math:`g` uses
the new flux of the groupsets solved before it in the same pass. The AGS
iteration stops after a pass in which the largest residual is below ``tol``,
or below the round-off level :math:`100\,\epsilon_{\text{machine}}`. When no
groupset receives a source from one solved after it, one pass is exact, and the
iteration also stops after a pass in which every groupset solve converged,
whatever the residuals. The accuracy is then that of the groupset solves.

The within-groupset test and the AGS test then measure the same quantity, so the
AGS test cannot stall above ``tol`` on the error that the within-groupset solves
leave. A change test can: the change between passes contains that error, and
the pointwise change measures it relative to the local flux rather than to the
whole groupset. The residual test bounds residuals, not the error, and only the
residuals of the iterates that the groupset solves start from. A later groupset
update in the same pass changes the residual of an earlier groupset, so the
coupled residual of the returned iterate can differ from the tested residuals
by that coupling. The error is :math:`A^{-1}` applied to the residual of the
coupled system :math:`A`, and when the across-groupset iteration contracts at
rate :math:`\varrho`, the relative error can exceed the relative residual by a
factor of order :math:`1/(1-\varrho)`, and by more when several groupsets feed
the same group.

The AGS iteration estimates :math:`\varrho` from ratios of successive
residuals in the same way as from successive changes, and logs it as
``rho_est``. With the residual test the estimate is a diagnostic: the test does
not use it. With exact groupset solves, a pass is one block Gauss-Seidel
iteration on the coupled system. Its residual then contracts asymptotically by
the spectral radius :math:`\varrho` of that iteration per pass, as the change
does, so the ratio of successive residuals estimates :math:`\varrho`. Inexact
groupset solves leave residuals of about ``l_abs_tol``, which perturb the ratio
by an amount of order ``l_abs_tol`` divided by the residual of the pass. When
the residual of a groupset falls below its own tolerance, a PETSc solve stops
after one sweep. A classic Richardson solve does when its first change passes
its test at the rate kept from earlier solves. Its recorded residual uses the
latest rate, so a recorded residual below the tolerance does not by itself
mean one sweep. A pass then advances such a groupset by one source iteration,
and the ratio rises toward the rate of source iteration. For
classic Richardson the residual is scaled by :math:`1/(1-\varrho_g)` with the
latest :math:`\varrho_g`, so the ratio also follows changes of
:math:`\varrho_g` between passes.

The pointwise AGS check uses the change test above. The optional ``l2`` AGS check
estimates :math:`\varrho` from ratios of the L2 norm of the change of all flux
moments and stops when that norm is below :math:`(1-\varrho)\,` ``tol``. The
norm is not divided by :math:`\|\Phi^{(i+1)}\|`, so the test depends on the
scale of the flux, and its round-off level is
:math:`100\,\epsilon_{\text{machine}}\,\|\Phi^{(i+1)}\|`.

Classic Richardson also requires the lagged angular fluxes to settle: the
incoming angular fluxes of opposing reflecting boundaries and of broken sweep
cycles, and in CSDA problems their energy slopes. Their maximum pointwise change
must be below the larger of ``tol`` and the round-off level; it is not scaled by
:math:`1-\varrho`. The change of each lagged value is relative to the larger of
its own magnitude and the scalar flux of its group at the face node of the cell
that reads it, which is the isotropic angular flux there because the quadrature
weights sum to one. A lagged flux of a direction that carries little of the local
flux, such as a backward direction of strongly forward-peaked scattering, is
perturbed by round-off relative to the local flux in every sweep; relative to its
own magnitude, its change can stay above the tolerance however long the
iteration runs.

Power iteration applies the same idea to the eigenvalue: the relative change
of :math:`k` must be below :math:`(1-\varrho)\,` ``k_tol`` in two consecutive
iterations, with :math:`\varrho` estimated from the change of the flux
normalized by its fission production, so that ``k_tol`` bounds the error of
:math:`k` rather than only its change.

Krylov Subspace Method:
~~~~~~~~~~~~~~~~~~~~~~~

The original problem can be recast as

.. math:: \Phi = D L^{-1} \left(M\Sigma \Phi  + Q_{\text{ext}}\right)

or

.. math:: \left(I - D L^{-1} M\Sigma \right) \Phi = L^{-1} Q \,.

This linear system is of the typical “:math:`Ax=b`” form where
:math:`b=L^{-1} Q` and requires one transport sweep on the source term
and the global matrix :math:`A=I - D L^{-1} M\Sigma` is not formed but
only its action is required. Each action of :math:`A` requires one
transport sweep to evaluate the action of :math:`L^{-1}`. Krylov
subspace methods, such as GMRes, can be employed in a matrix-free
fashion to solve such a system
:cite:t:`saad1986gmres`, :cite:t:`saad2003iterative`, :cite:t:`pattonapplication`, :cite:t:`guthrie1999gmres`, :cite:t:`oliveira1998preconditioned`, :cite:t:`warsa2004krylov`, :cite:t:`fichtl2009krylov`.

Within-group Acceleration
-------------------------

In optically thick regions with a significant amount of scattering, the
Source Iteration process can be slow. From spectral error analyses, the
slowest-decaying error modes are diffusive modes. Hence, the idea to
accelerate the SI procedure with a low-order synthetic accelerator
:cite:t:`adams_larsen_iter_methods`, :cite:t:`morel1982synthetic_anisotropic`, :cite:t:`larsen_DSA_1984`.

We proceed by presenting an iteration of SI, solved using a transport
sweep:

.. math::

   \begin{cases}
       \Psi^{(i+1/2)} =  L^{-1} \left( M\Sigma \Phi^{(i)}  + Q \right)  \\
       \Phi^{(i+1/2)} = D \Psi^{(i+1/2)}
   \end{cases}

The equation satisfied by the angular error :math:`\varepsilon` and the
moment error :math:`e`, defined as the difference between the exact
solution and the current iteration
:math:`\varepsilon^{(i+1/2)}=\psi-\Psi^{(i+1/2)}` and
:math:`e^{(i+1/2)}=\Phi- \Phi^{(i+1/2)}`, is

.. math:: L \varepsilon^{(i+1/2)} = M \Sigma (\Phi- \Phi^{(i)} ) = M \Sigma e^{(i)} + M \Sigma (\Phi^{(i+1/2)} - \Phi^{(i)} ) \,.

The idea of synthetic acceleration is to replace the transport equation
for the error by a low-order (often diffusion) approximation:

.. math:: A \delta \Phi = M \Sigma (\Phi^{(i+1/2)} - \Phi^{(i)} ) \,,

where :math:`A` is a low-order operator and :math:`\delta \Phi` is the
corrective term (no longer the true error) to be added to the latest
values of the flux moments:

.. math:: \Phi^{(i+1)} = \Phi^{(i+1/2)} + \delta \Phi \,,

before proceeding to the next Source Iteration. A synthetic accelerator
must present some level of consistency in terms of spatial
discretization with the original transport problem. In OpenSn, the
operator :math:`A` is a diffusion operator. The resulting Diffusion
Synthetic Acceleration (DSA) equations are discretized with DGFEM as
well, using the Modified Interior Penalty (MIP) formalism
:cite:t:`DSA_wang_ragusa`, :cite:t:`ragusaturcksinMIP_PWL2014`.

OpenSn's within-group DSA (WGDSA, groupset option ``apply_wgdsa``) is applied
to one groupset at a time, after each iteration of that groupset. It corrects
only the scalar flux, and it corrects each group separately: the groups of the
groupset are solved in one diffusion system, which is block diagonal in energy.
For group :math:`g` the correction solves

.. math:: -\nabla \cdot D_g \nabla \delta\phi_g + \sigma_{r,g}\, \delta\phi_g
          = \sigma_{s0,g \leftarrow g} \left( \phi_g^{(i+1/2)} - \phi_g^{(i)} \right) \,,

with :math:`D_g = 1/(3\sigma_{tr,g})` (limited in voids, see
:ref:`theory_dsa_void_diffusion`), :math:`\sigma_{tr,g} = \sigma_{t,g} -
\sigma_{s1,g}`, :math:`\sigma_{s1,g}` the P1 scattering out of group :math:`g`,
and :math:`\sigma_{r,g} = \max(0,\, \sigma_{t,g} - \sigma_{s0,g \leftarrow g})`.
The source is the change of the isotropic within-group scattering source. The
change of the scattering between the groups of the groupset is not part of it.
TGDSA (see below) corrects the error mode that this scattering couples across
the groups. :math:`\delta\phi_g` is added to the scalar flux of group
:math:`g`. Higher flux moments are not corrected. Where the sweep lags incoming
angular fluxes (opposing reflecting boundaries and broken sweep cycles),
:math:`\delta\phi_g` is also added to them as the isotropic correction
:math:`\delta\psi_g = \delta\phi_g`, since the quadrature weights sum to one.
Lagged fluxes of reflecting boundaries also receive an anisotropic term, given
below.
The groupset option ``wgdsa_energy_coupling`` couples the correction in energy
(see :ref:`theory_wgdsa_energy_coupling`). Groupsets with charged-particle
groups use the operator of :ref:`theory_csda_wgdsa` instead.

Reflecting boundaries are zero-current boundaries of the correction, with one
exception. Of a pair of opposing reflecting boundaries, the sweep lags the
incoming angular flux of the one with the smaller boundary id. In 1D spherical
geometry it lags that of the reflecting outer surface. The error that enters
through such a boundary is the change of the lagged incoming flux, which the
sweep has not yet reflected. On it the correction satisfies

.. math:: D_g \frac{\partial \delta\phi_g}{\partial n} = J_g \,, \qquad
          J_g = \sum_{\Omega_d \cdot n < 0} w_d \, |\Omega_d \cdot n| \,
          \bigl(\psi^{\text{new}}_{g,d} - \psi^{\text{old}}_{g,d}\bigr) \,,

with :math:`n` the outward normal and :math:`\psi^{\text{new}}` and
:math:`\psi^{\text{old}}` the lagged incoming fluxes after and before the
sweep. :math:`J_g` is the inward partial current of that change.

The error that leaves the domain through this boundary returns as the error of
the lagged incoming flux, so the correction of that flux must match the
correction of the outgoing flux. In the P1 approximation the angular flux of the
correction is :math:`\delta\phi_g - 3 D_g\, \Omega \cdot \nabla\delta\phi_g`.
With the boundary condition above, its part normal to the boundary is
:math:`\delta\phi_g - 3 \mu J_g` in an outgoing direction with
:math:`\mu = \Omega \cdot n`, and the mirror image of that direction receives the
same value. P1 overestimates this anisotropy for errors that vary along the
boundary within about a mean free path, because the streaming of such errors
averages the current over the paths of the particles. On a lagged reflecting
boundary, OpenSn therefore adds half of the anisotropic term:

.. math:: \delta\psi_{g,d} = \delta\phi_g - \tfrac{3}{2}\, |\Omega_d \cdot n|\, J_g \,.

The factor one half is empirical. With the isotropic correction alone, errors
that are smooth along the boundary converge slowly in classic Richardson. With
the full P1 term, errors that vary rapidly along the boundary do. The term changes
only the convergence, since :math:`J_g` vanishes at convergence. The part of the
correction that comes from TGDSA has no boundary current and stays isotropic.

The sweep also lags the upwind angular flux on the faces where it breaks a
cyclic dependency, within a partition or between partitions. The cell :math:`K`
that reads the lagged flux through such a face :math:`f` is swept with the
lagged value :math:`\psi^{\text{old}}` in place of :math:`\psi^{\text{new}}`,
the upwind flux of the current sweep. The error of the swept iterate therefore
has the change of the lagged flux as an incoming surface source of :math:`K`
on :math:`f`. The correction receives the zeroth angular moment of that
source: the equation of each basis function :math:`b_i` of :math:`K` gains the
face term

.. math:: \int_f b_i \, J_g \,, \qquad
          J_g = \sum_{d \in \mathcal{D}_f} w_d \, |\Omega_d \cdot n| \,
          \bigl(\psi^{\text{new}}_{g,d} - \psi^{\text{old}}_{g,d}\bigr) \,,

with :math:`n` the outward normal of :math:`K` on :math:`f`,
:math:`\mathcal{D}_f` the directions whose flux is lagged on :math:`f`, and
:math:`J_g` interpolated by the face basis. This is the term that the condition
above adds on a lagged reflecting boundary. Without it the correction misses
the particles that the lagged faces have not yet passed on, which limits the
convergence of optically thin problems with strong scattering.

With a PETSc inner method (``petsc_richardson``, ``petsc_gmres``,
``petsc_fgmres`` or ``petsc_bicgstab``), the same correction is the
preconditioner. Applied to a vector :math:`v` of the groupset unknowns, it
returns :math:`v + \delta\phi(v)`, where :math:`\delta\phi(v)` solves the
diffusion problem above with :math:`v` in place of the change of the scalar
flux, and with the lagged incoming fluxes of :math:`v` in place of their change
in :math:`J_g`, and corrects the lagged fluxes of :math:`v` as above. ``petsc_fgmres`` applies it on the right, the other methods on
the left.
The diffusion systems are solved directly with LU, or with conjugate gradients
preconditioned by BoomerAMG to a tolerance relative to the norm of their
right-hand side (groupset options ``wgdsa_solver_policy`` and
``wgdsa_l_abs_tol``). An iterative diffusion solve makes the preconditioner
change slightly between applications. Flexible GMRES admits that, while GMRES
and BiCGStab assume a fixed preconditioner.

The MIP form adds, on every interior face :math:`f`, a penalty
:math:`\kappa_f \int_f [\![\delta\Phi]\!]\,[\![v]\!]` with

.. math:: \kappa_f = \max\Big(\frac{s\,c}{2}\Big(\frac{D^-}{h^-_\perp}
          + \frac{D^+}{h^+_\perp}\Big),\ \kappa_{\min}\Big) \,,

where :math:`c` is the ``penalty_factor`` (4 for PWLD), :math:`h_\perp` a
length of the cell normal to the face, :math:`s = 2` on polyhedra and
:math:`s = 1` on slabs (with :math:`h_\perp` half the cell width), and
:math:`\kappa_{\min} = 1/4`, or :math:`\beta_f` (defined below) with the
``"closure_r"`` boundary closure. On a boundary face with the ``"dirichlet"``
closure the penalty is :math:`\max(s\,c\,D/h_\perp,\, 1/4)`. The penalty must
dominate the consistency terms :math:`\int_f \{D\,\partial_n
\delta\Phi\}[\![v]\!]` for the operator to be symmetric positive definite.

By default (groupset option ``wgdsa_h_perp_convention = "face_side"``)
:math:`h_\perp` is the face-dependent orthogonal projection of
:cite:t:`ragusaturcksinMIP_PWL2014` (:math:`3V/A_f` on tetrahedra,
:math:`V/A_f` on hexahedra and quadrilaterals, :math:`2V/A_f` on triangles),
capped by four times the smallest height of the face's PWLD side simplices (the
triangles or tetrahedra between the face and the cell centroid), with
:math:`s = 2` on polygons too. PWLD is linear on each side simplex, where the
trace inequality is exact, so the cap keeps the operator positive definite on
distorted cells, where the uncapped length lets it become indefinite and DSA
diverge. The cap is inactive on squares, cubes and regular tetrahedra.

The original OpenSn lengths (``"cell"``) are :math:`3V/S` on tetrahedra and
:math:`V/S` on hexahedra, :math:`S` the cell surface, and on polygons the
face-dependent lengths without the cap and with :math:`s = 1`. On a cube the
``"cell"`` penalty is six times the default one, which slows DSA on cells a few
mean free paths thick. On polygons it is half the default one; the default
applies the factor 2 there for uniformity with polyhedra and a larger stability
margin.

On boundaries with a prescribed incoming flux the error has no incoming
component, so the correction is a vacuum problem. The option
``wgdsa_boundary_closure = "marshak"`` imposes it through the natural Marshak
condition :math:`\tfrac14\delta\Phi + \tfrac12 D\,\partial_n\delta\Phi = 0`. The
original OpenSn treatment (``"dirichlet"``) imposes :math:`\delta\Phi = 0` with
the interior-penalty boundary term; under mesh refinement this limits the
SI+DSA spectral radius of a bounded domain to about 0.5, which the Marshak
condition removes. On boundary cells many mean free paths thick the transport
error vanishes across most of the cell and the zero-correction condition is the
better one: the Marshak condition leaves a boundary mode with a spectral radius
near 0.47 there.

``"closure_r"``, the default, blends the two face by face. Its boundary term is

.. math:: \beta_f(1+\theta_f)\int_f \delta\Phi\, v
          - \frac{1-\theta_f}{2}\int_f D\,\big(v\,\partial_n\delta\Phi
          + \delta\Phi\,\partial_n v\big) \,,

with :math:`\beta_f = \tfrac12 \sum_d w_d |\Omega_d \cdot n_f| / \sum_d w_d` the
half-range moment of the groupset's angular quadrature for the face normal
:math:`n_f` (1/4 for exact angular integration). :math:`\theta_f = 1` is the
Marshak condition written with the partial current of the quadrature (face
coefficient :math:`2\beta_f`, which matches the leakage of the discrete sweep);
:math:`\theta_f = 0` is the half-range transport form, which behaves like the
zero-correction condition on thick cells. With :math:`h_f` the face-dependent
orthogonal length above (without the cap) and :math:`\tau_f = h_f/(3D_g)` the
optical thickness of the cell normal to the face in group :math:`g` (infinite
when :math:`D_g \le 0`),

.. math:: \theta_f = \max\Big(\min\big(1,\, (s_0/\tau_f)^2\big),\
          \theta_c\Big) \,, \qquad s_0 = 1.5 \,.

The floor :math:`\theta_c` keeps the operator positive definite. Let
:math:`C_{\mathrm{grad}} = h_f \max_v \|\partial_n v\|_f^2 /
\|\nabla v\|_K^2` be the trace constant of the cell's basis on the face (over
:math:`v` orthogonal to the constants), :math:`n_c` the number of
``"closure_r"`` faces of the cell, and
:math:`r = 6\beta_f\tau_f/(C_{\mathrm{grad}}\,n_c)`. If :math:`r < 1`,
:math:`\theta_c = \tfrac12\big(2 + r - \sqrt{r^2 + 8r}\big)`, the root in
:math:`[0, 1]` of :math:`(1-\theta)^2/(1+\theta) = r`; otherwise
:math:`\theta_c = 0`. The exact coercivity condition has 12 in place of 6; the
rule uses it with a safety factor 2.

.. _theory_dsa_void_diffusion:

Diffusion Coefficient in Voids
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In a void the transport cross section is zero, and :math:`1/(3\sigma_{tr,g})` is
infinite. A group of a material is void when
:math:`|\sigma_{tr,g}| < \sigma_{void}`, where :math:`\sigma_{void}` is the
problem option ``dsa_void_sigma_tr`` with the default :math:`10^{-12}`. Every
other group, including the groups of thin gases such as air, uses the
coefficient of the cross sections, :math:`D_g = 1/(3\sigma_{tr,g})`, which is
limited to :math:`1/(3 \cdot 10^{-12})`. The limit applies to a group that is
not void only when :math:`\sigma_{void}` is below its default.

A void bounded by scattering walls carries the error between the walls by
streaming. Suppose the walls emit an isotropic flux :math:`\phi` that varies
slowly in space. The angular flux at a point :math:`x` of the void in direction
:math:`\Omega` is then that of the wall point at the distance
:math:`\ell(x, -\Omega)` upstream, and the current in the void is

.. math:: J(x) = -\Big[\frac{1}{4\pi} \int_{4\pi} \Omega\,\Omega^T\,
          \ell(x, -\Omega)\, d\Omega\Big] \nabla\phi \,.

The isotropic part of the bracket is :math:`D(x) = \lambda(x)/3`, with
:math:`\lambda` the direction average of :math:`\ell`. The diffusion coefficient
of a void is therefore a length of the size of the void rather than an infinite
value. The diffusion operators of the acceleration methods WGDSA, TGDSA, SCDSA,
and CMFD use, in the void groups of a material :math:`m`,

.. math:: D_{m,g} = \max_{r \in m} \frac{V_r}{S_r} \,,

where the maximum is over the connected regions :math:`r` of the cells of the
material (two cells of the material that share a face are in the same region),
:math:`V_r` is the volume of a region and :math:`S_r` the area of its faces that
border a cell of another material or a boundary that is not reflecting.
:math:`V/S` is a quarter of the mean chord length :math:`4V/S` of a convex
region. One value per material is used instead of :math:`\lambda(x)/3` because
the number of iterations depends weakly on :math:`D` above :math:`V/S`. Below
it the dependence is strong: a :math:`D` of a fraction of a region's
:math:`V/S` can make the iteration diverge. A material whose cells form several
separate regions therefore uses the largest :math:`V/S` of its regions in all
of them, which only slows the convergence in its smaller regions. Separate
regions of very different sizes converge best as separate materials. Regions
without such faces are ignored, and a material whose regions all lack them
keeps :math:`D_g = 1/(3\sigma_{tr,g})`, which is limited to
:math:`1/(3 \cdot 10^{-12})`. In Cartesian geometry, :math:`V` and :math:`S`
are the measures of the mesh cells and faces in the mesh dimension. In r-z and
1D spherical geometry, they are integrals with the radial weight :math:`r` or
:math:`r^2` of the discretization. In r-z geometry, :math:`V_r = \int_r r\,dA`
and :math:`S_r = \int_{\partial r} r\,dl`. In 1D spherical geometry,
:math:`V_r = \int_r r^2\,dr` and :math:`S_r` is the sum of :math:`r^2` over the
end points of the interval that are walls. These are the volume and area of the
revolved region divided by :math:`2\pi` or :math:`4\pi`, so :math:`V_r/S_r` is
the ratio of the revolved region. For a spherical shell between radii
:math:`r_1` and :math:`r_2` with walls at both radii, it is
:math:`(r_2^3 - r_1^3)/\big(3(r_1^2 + r_2^2)\big)`. CMFD applies the void test to the
transport cross section of each coarse cell, homogenized over its materials, as
described with its coarse cross sections below. The diffusion coefficient
changes only the convergence of the iteration, not the converged solution. SMM
does not support void groups. Its low-order source correction divides the
second-moment closure by the transport cross section, so it is undefined there,
and SMM rejects such a problem. It also rejects a group with a zero transport
cross section when :math:`\sigma_{void} = 0`.

.. _theory_wgdsa_energy_coupling:

Energy-Coupled Within-group Acceleration
----------------------------------------

The WGDSA source above contains only the within-group scattering of each group,
and the groups are corrected independently. Within a groupset, the scattering
from one group into the groups below it is then left to the next sweep. When a
group scatters most of its neutrons back into itself and the rest into the
group below, the error that WGDSA leaves in one group becomes, at the next
iteration, a source of error in the next group. An error can then pass down a
chain of strongly scattering groups one group per iteration without decaying.
In an infinite medium without upscatter, the WGDSA iteration matrix of the flat
error mode is strictly lower triangular in energy. Its spectral radius is zero,
but its powers vanish only after one iteration per group of the chain, and its
off-diagonal entries are close to
:math:`\sigma_{s0,g \leftarrow g-1}/(\sigma_{t,g}-\sigma_{s0,g \leftarrow g})`,
which can be of order one.

With the groupset option ``wgdsa_energy_coupling``, the correction includes the
scattering between the groups of the groupset. For the groups of the groupset,
from the highest energy down, :math:`\delta\phi_g` solves

.. math:: -\nabla \cdot D_g \nabla \delta\phi_g + \sigma_{r,g}\, \delta\phi_g
          = \sum_{g'} \sigma_{s0,g \leftarrow g'}
            \left( \phi_{g'}^{(i+1/2)} - \phi_{g'}^{(i)} \right)
          + \sum_{g' < g} \sigma_{s0,g \leftarrow g'}\, \delta\phi_{g'} \,,

where both sums run over the groups of the groupset and :math:`D_g` and
:math:`\sigma_{r,g}` are those of WGDSA. The first sum is the change of the
scattering into group :math:`g` from every groupset group, and the second is the
downscatter of the corrections already computed. Apart from in-groupset
upscatter, which enters only through the first sum, the operator is lower
triangular in energy. Solving the groups in order therefore solves the coupled
system with one single-group MIP diffusion solve per group, and in an infinite
medium without upscatter it removes the flat error mode exactly. With upscatter
the single pass in energy leaves an error mode coupled through the upscatter,
which TGDSA (below) addresses. The correction is applied, and on lagged
reflecting boundaries supplemented by the inward partial current of the change
of the lagged flux, exactly as for WGDSA. It vanishes at convergence, so it
does not change the converged solution. This is the operator of
:ref:`theory_csda_wgdsa` without the CSDA slowing-down terms, and groupsets with
charged-particle groups always use that form.

.. _theory_two_grid:

Thermal Upscattering Acceleration
---------------------------------

In low-leakage configurations containing materials with low neutron
absorption (e.g., graphite or heavy water), the thermal iterations can
converge very slowly, and acceleration is required. This acceleration
process will be applied over all thermal groups at once and is based on
the two-grid (TG) methods by Adams and Morel
:cite:t:`adams1993two`, :cite:t:`ragusa_hanus_TG_2020`. Akin to the
spatial multigrid techniques, the TG method consists of two energy
grids: a fine grid (corresponding to the thermal group structure) and a
coarse grid (a single macro-group over the entire thermal range). Adams
and Morel realized that the most slowly converging modes of the thermal
iterative scheme have weak spatial, angular, and energy variation, and
hence, a single spatial diffusion solve on the coarse energy grid
combined with an infinite medium energy spectrum should provide a good
estimate for accelerating a previous transport iterate. The TG method
consists of the following steps:

#. A loop over all thermal groups to obtain a new multigroup flux
   iterate: :math:`\phi^{\text{(th+1/2)}}_g`. The within-group transport
   problem may be fully or partially converged and within-group
   acceleration may be applied. This is the standard process of one
   thermal iteration

#. The TG acceleration is applied

   #. by performing a macro-group diffusion solve (with appropriately
      thermally-averaged properties) for the spatial shape of the
      corrective term :math:`\delta \phi`

   #. by adding the corrective term with spectral weight to obtain an
      accelerated multigroup flux iterate

      .. math:: \phi^{\text{(th+1)}}_g = \phi^{\text{(th+1/2)}}_g + \xi_g \delta \phi \,,

      where the spectral amplitude :math:`\xi_g` is obtained from an
      infinite medium calculation for each distinct material type.

In OpenSn, the thermal groups of a groupset are iterated together with Jacobi
iteration in energy, and the two-grid correction follows the Jacobi form of
:cite:t:`ragusa_hanus_TG_2020`. Split the isotropic transfer matrix into its
diagonal (within-group) part :math:`S_D` and off-diagonal part :math:`S_O`, and
let :math:`\Sigma_t = \operatorname{diag}(\sigma_{t,g})`. The spectrum
:math:`\xi` is the eigenvector of the largest eigenvalue :math:`\rho` of the
infinite-medium iteration matrix,

.. math:: A^{-1} B\, \xi = \rho\, \xi \,, \qquad \sum_g \xi_g = 1 \,,

where :math:`A = \Sigma_t - S_D` and :math:`B = S_O` (Jacobi iteration with
converged within-group scattering). The same spectrum is used with or without
within-group DSA.

A group whose diagonal of :math:`A` is zero or negative, such as a purely
elastic group, has no Jacobi update. If another group transfers into it,
OpenSn warns and uses a flat two-grid spectrum for that material and groupset.
If no other group transfers into it and the groupset has a positive two-grid
mode (:math:`\rho > 0`), OpenSn gives it zero weight in the spectrum, as
described below. Without such a mode, the flat spectrum described below weights
it like every other group.

:math:`A^{-1}B` is non-negative, so :math:`\rho` is its spectral radius and
:math:`\xi \ge 0`. Because a Jacobi iteration matrix can also have the
eigenvalue :math:`-\rho` (for example, two groups coupled by downscatter and
upscatter), :math:`\xi` is computed by power iteration on
:math:`A^{-1}B + sI` with a shift :math:`s \ge \rho`. For :math:`\rho > 0`, every
shifted eigenvalue :math:`\lambda + s` with :math:`\lambda \ne \rho` is smaller in
magnitude than :math:`\rho + s`. The eigenvector need not be unique: if the
groups of the groupset form several mutually uncoupled sets with the same
spectral radius, :math:`\rho` is a multiple eigenvalue, and the iteration,
started from a flat vector on the retained groups, returns a non-negative
vector in its eigenspace.
For :math:`\rho > 0`, a group that no cycle can reach through nonzero
transfer has exactly zero weight. To see this, repeatedly remove groups
that receive no input from the remaining groups. The eigenvalue equation
gives :math:`\xi_g = 0` for each removed group in turn. OpenSn imposes
these zeros exactly. Conversely, for groups that cannot feed any cycle,
the same equation determines each weight from its predecessors. Both
sets can be omitted when computing the shift and iterating for the
positive eigenmode. OpenSn then evaluates the downstream rows in
topological order and normalizes the full vector. This retains weak
nonzero transfers while keeping large one-way couplings out of the
shift bound.
If the scattering between the groups of the groupset has no
cycle and there is no lagged within-group scattering (for example, downscatter
only or upscatter only), :math:`A^{-1}B` is nilpotent, :math:`\rho = 0`, and
there is no error mode to remove; a flat spectrum is used. The correction amplitude
:math:`\theta` solves

.. math:: -\nabla \cdot \langle D \rangle \nabla \theta + \langle \sigma_a \rangle \theta
          = \sum_g \left[ B \left( \phi^{(\text{th}+1/2)} - \phi^{(\text{th})} \right) \right]_g \,,

with :math:`\langle D \rangle = \sum_g D_g \xi_g` and
:math:`\langle \sigma_a \rangle = \sum_g \bigl(\sigma_{t,g} \xi_g - \sum_{g'}
\sigma_{s0,g \leftarrow g'} \xi_{g'}\bigr)`, where :math:`D_g` is that of WGDSA
and all sums run over the groups of the groupset. :math:`\xi`,
:math:`\langle D \rangle` and :math:`\langle \sigma_a \rangle` are computed per
material when the groupset is initialized. :math:`\phi^{(\text{th}+1/2)}`
includes the within-group DSA correction when it is used, and the TGDSA
correction is added after it. With a PETSc inner method, TGDSA is part of the
preconditioner and acts on the vector that WGDSA returns. Like WGDSA, it
corrects only the scalar flux and adds the isotropic correction
:math:`\xi_g \theta` to the lagged angular fluxes. A problem in adjoint mode
uses the transposed transfer matrix in :math:`A`, :math:`B` and the residual.
The diffusion problem for :math:`\theta` has the vacuum-boundary closure and the
MIP penalty of WGDSA, selected by ``tgdsa_boundary_closure`` and
``tgdsa_h_perp_convention``. All reflecting boundaries, including those that lag
their incoming flux, are zero-current boundaries for it. In time-dependent
problems, :math:`1/(v_g \theta \Delta t)` is added to :math:`\sigma_{t,g}` and to
the transport cross section in :math:`D_g`. The correction targets the mode
with spectrum :math:`\xi`. Error modes of the Jacobi iteration with other
energy shapes, such as the :math:`-\rho` mode above, contribute to the
right-hand side and can change through the correction, but they are not
specifically removed.

With a stationary inner iteration (``classic_richardson`` or
``petsc_richardson``), such a mode decays only at the rate set by its own
eigenvalue :math:`\lambda`, about :math:`|\lambda|` per iteration. When
:math:`A^{-1}B` has an eigenvalue near :math:`-\rho` and :math:`\rho` is close
to one, the groupset iteration with TGDSA therefore converges slowly or stalls
even though the mode :math:`\xi` is removed. This happens exactly for a groupset
of two groups coupled by down- and upscatter, and approximately whenever
neighboring groups dominate the coupling between the groups of the groupset.
The C5G7 moderator, for example, has :math:`\rho = 0.872` and the eigenvalue
:math:`-0.871`. Krylov inner methods (``petsc_gmres``, ``petsc_fgmres``) are not
limited by the sign of an eigenvalue and should be used with TGDSA for such
groupsets.

Power Iterations
----------------

For eigenvalue problems, the problem has the following form:

.. math:: L\Psi = M\Sigma\Phi + \frac{1}{k_\text{eff}}MF\Phi

To solve this system of equation, the Power Iteration (PI) method
consists of iterations on the fission production term,

.. math::

   \begin{cases}
       \text{Given a fission source, solve:} & L\Psi^{\text{(o+1)}} = M\Sigma\Phi^{\text{(o+1)}} + \frac{1}{k^{\text{(o)}}_\text{eff}} M S_f^{\text{(o)}} \\
       \text{Update the fission source:}     & S_f^{\text{(o+1)}} = F \Phi^{\text{(o+1)}} \\
       \text{Update the eigenvalue:}         & k^{\text{(o+1)}}_\text{eff} =  k^{\text{(o)}}_\text{eff}\frac{\|S_f^{\text{(o+1)}}\|}{\|S_f^{\text{(o)}}\|}
   \end{cases}

where :math:`o` denotes the outer Power Iteration index (also known as the outer
iteration index). At each PI, a fixed source problem has to be solved.
This fixed-source problem also requires inner iterations (within-group
Source Iterations, possibly thermal iterations, as well as accelerations
for each of these iterative schemes):

.. math:: L\Psi^{\text{(o+1,$i$+1)}} = M\Sigma\Phi^{\text{(o+1,$i$)}} + \frac{1}{k^{\text{(o)}}_\text{eff}} M S_f^{\text{(o)}} \,.

The iteration converges to the fundamental mode only if the starting flux has a component along that
mode. A flat positive flux has one, so by default every solve starts from it. The flux of an earlier
solve may not have one after a change of the problem. For example, let two groups fission and emit
only into themselves, without scattering between them. The flux of the group with the smaller
eigenvalue decays during the iteration, and the other group cannot restore it. If a change of the
cross sections gives that group the larger eigenvalue, an iteration that continues from the decayed
flux sees almost no change of :math:`k` and stops at the smaller eigenvalue.

.. _theory_largest_eigenvalue:

Proof of the Largest Eigenvalue
-------------------------------

An accelerated power iteration, or one that starts from an arbitrary flux, can return an eigenpair :math:`(k, \phi)` that is not the fundamental one. The solution itself shows
whether it is. Write the eigenvalue problem as :math:`\phi = M_k\, \phi`, where
:math:`M_k = L^{-1} (S + F / k)` applies scattering, fission and a sweep to the scalar flux. For
isotropic scattering :math:`M_k` is nonnegative, and the problem has a positive largest eigenvalue
:math:`k_1`. Let :math:`U` be a set of cells and energy groups that contains every one in which
:math:`\phi` is not positive, and let :math:`k_U` be the largest eigenvalue of the problem that
keeps only the scattering and fission from :math:`U` into :math:`U`. If :math:`k_U < k`, then
:math:`k = k_1`:

- Suppose that :math:`\phi` is negative in a part :math:`N` of :math:`U`. With
  :math:`x = -\phi_N > 0` the eigenvalue problem gives :math:`x \le (M_k)_{NN}\, x`, because the
  rest of :math:`\phi` only adds to the flux in :math:`N`. The part :math:`N` therefore sustains at
  least :math:`k` on its own. Hence :math:`k_U \ge k`, a contradiction, so :math:`\phi \ge 0`.
- Suppose that :math:`k_1 > k`. The nonnegative left eigenvector :math:`w` of :math:`k_1` satisfies
  :math:`w^T L^{-1} F \phi = 0`, and with it :math:`w^T \phi = 0`, because :math:`\phi` is the
  fission source after any number of scattering events. Hence :math:`w` is zero where :math:`\phi`
  is positive. It is therefore a left eigenvector of the part in which :math:`\phi` is zero, and
  :math:`k_U \ge k_1 > k`, again a contradiction.

The cross sections show whether :math:`k_U < k`. Give each group an importance :math:`w_g > 0`. A
collision in cell :math:`c` and group :math:`g'` of :math:`U` emits neutrons with the importance

.. math::

   T(w)_{c,g'} = \frac{1}{\Sigma_{t,c,g'}} \sum_{g \in U_c} w_g
   \left( \Sigma_{s0,c,\,g' \to g} + \frac{1}{k_m} \left(\nu\Sigma_f\right)_{c,\,g' \to g} \right)
   \,, \qquad k_m = 0.999\, k \,,

where :math:`U_c` holds the groups of cell :math:`c` that are in :math:`U`. If
:math:`T(w)_{c,g'} \le w_{g'}` in every cell and group of :math:`U`, no collision gains importance.
Leakage out of :math:`U` only loses it, so :math:`U` cannot sustain more than :math:`k_m`, and
:math:`k_U \le k_m < k`. The margin between :math:`k_m` and :math:`k` makes the check fail if
:math:`k_U` equals :math:`k`, which round-off would otherwise decide. It applies to fission only,
because a part of the problem without fission has no eigenvalue, however little it absorbs. OpenSn
looks for such an importance with the iteration

.. math::

   w^{(0)}_g = 1 \,, \qquad w^{(n+1)}_{g'} = 1 + \max_{c}\, T(w^{(n)})_{c,g'} \,,

which converges if :math:`T` is subcritical. The check passes as soon as :math:`T(w) \le w`, and it
fails after 100 iterations. Only groups that can belong to a chain of fissions in :math:`U` enter
:math:`T`: fission neutrons must reach the group, directly or by scattering, and its neutrons must
be able to cause fission again. The adjoint problem has the same eigenvalues, so the check uses the
same formulas for it.

A discrete solution is not exactly zero where it should be, so OpenSn includes in :math:`U` every
cell and group whose scalar flux at some node is at most :math:`10^{-6}` of the average magnitude
over the problem, summed over groups. A larger :math:`U` never accepts a higher mode, but the check
can then fail for a fundamental mode. The proof holds for an exact solution. A converged solution has a small
error, and a part of the fundamental mode that is larger than the cutoff and still grows is part of
that error. The convergence tests of the power iteration can miss it.
See :ref:`theory_keigen_advisory` for the additional warning after convergence.

The proof assumes a nonnegative discrete :math:`M_k`. Anisotropic scattering and discontinuous
elements in optically thick cells do not guarantee this. The check is then not a proof, and a higher
mode can pass it in rare cases. OpenSn warns when a flux that is negative in some cells passes the
check and the fission source of some cells is negative. The warning does not change the status of
the solve. Where the test of the fundamental mode applies, it alone decides whether such a solution
is reported as converged.

A failed check does not prove a larger eigenvalue. The test neglects leakage out of :math:`U`, so
:math:`U` can fail it and still sustain less than :math:`k`. OpenSn therefore warns when the check
fails and does not change the status of the solve.

.. _theory_keigen_advisory:

Projected neutron balance
-------------------------

The projected neutron balance check in :ref:`keigen-solution-checks` asks
whether the reported :math:`k` is consistent with the largest multiplication
factor of a smaller problem. It runs for every converged nonlinear solve and
power iteration. Power iteration runs it only if the check above did not warn.
That check does not run for a power iteration without acceleration from a flat
flux, so this one is its only test for a smaller eigenvalue. Such an iteration
amplifies the mode of the largest eigenvalue by :math:`k_1/k` per iteration if
each iteration solves the scattering exactly. If an iteration only makes a
limited number of passes through the groupsets or of inner iterations, the
scattering source lags, and a mode sustained by groups that scatter into each
other and lose few neutrons grows by a factor close to one instead. The
convergence tests can then pass at a smaller eigenvalue.
Keep the returned spatial distribution within each energy group
and allow the groups to change amplitude independently. This is important
when a tiny component nearly balances scattering. Even a large error in its
multiplication can make a negligible contribution to the global residual.

Let :math:`p_{cj}=\int_c\phi_j\,dV` for cell :math:`c` and group :math:`j`.
Let :math:`J_j` sum the outgoing partial currents integrated
over nonreflecting exterior faces in group :math:`j`. The projected loss and
production rates are

.. math::

   A_{ij} &= \delta_{ij} J_j +
      \sum_c (\delta_{ij}\Sigma_{t,cj} - S_{c,ij})\,p_{cj}, \\
   B_{ij} &= \sum_c F_{c,ij}\,p_{cj}.

:math:`S` is the zeroth scattering moment, :math:`F` the production matrix
including delayed production once when enabled. Both use the orientation of
the solve, with destination rows and incident columns. The cross sections
have units of inverse length. Each entry is a rate in the normalization of
the iterate. Preserve the signs of the cell integrals and currents so that a
negative tail in an absorber contributes the correct loss. After summation,
reverse both columns of a group with negative integrated flux, one in each
table. This orients the projection along a positive total flux for that
group. A group that holds only round-off flux can have rates of either sign,
and they carry no evidence. If a column has a rate of the wrong sign and all
of its rates are at most :math:`10^{-6}` of the total production, with losses
multiplied by :math:`k`, set both of its columns to zero. A remaining negative
entry of the production table makes the whole-domain test inconclusive.
Interior currents cancel upon integration.
Reflection has no net leakage. The eigenproblem has no external source.

For a positive exact solution with nonnegative outgoing currents,
:math:`A\mathbf{1}=B\mathbf{1}/k`. Suppose that :math:`A` is a nonsingular
M-matrix (nonpositive off-diagonals and nonnegative inverse) and
:math:`B\ge0`. Then the spectral radius of :math:`A^{-1}B` is :math:`k`,
since its row sums are :math:`k`. More generally, for a trial value
:math:`q>0`, :math:`A-B/q` is a nonsingular M-matrix precisely when
:math:`q>\rho(A^{-1}B)`. Indeed a positive vector that the difference maps
to a strictly positive vector gives a strict upper bound by multiplication
with :math:`A^{-1}`. Conversely, above the spectral radius the geometric
series for :math:`(I-A^{-1}B/q)^{-1}` has nonnegative terms.

OpenSn tests at :math:`q=k/(1\mp 0.001)`. It warns if the projected problem
is supercritical at the upper value or subcritical at the lower one. This
uses the same fractional margin as the unresolved-flux check. Consider a
homogeneous reflecting problem with positive integrated flux in every
group. Before group coarsening, the projection multiplies each column of
both infinite-medium matrices by the same group-dependent factor. This
invertible change of variables preserves the eigenvalues, even for almost
disconnected scattering cycles. Combining groups can lose this property.
In a finite system the projection retains measured leakage and the spatial
weighting of each material.

The implementation tests the signs of the pivots without computing any
eigenvalue. A positive pivot preserves nonpositive off-diagonals in the
Schur complement. All pivots are positive exactly for a nonsingular M-matrix.
Columns are normalized by their largest magnitude. A zero column contributes
no information and is replaced by its unit column. A nonfinite entry,
positive off-diagonal or marginal pivot makes that test inconclusive. For
:math:`n` projected groups the pivot tolerance is :math:`64 n\epsilon`
with double precision machine epsilon. Before scaling, the full-domain
tests also allow this fraction of each loss entry for round-off. This is a
numerical safeguard, not a condition number estimate.

A nonlinear solve may leave whole groups without a measurable shape.
For each fissile cell, form the set of groups whose signed cell-average
flux is at most :math:`10^{-6}` times the domain average of the sum of
absolute nodal scalar fluxes, integrated with the same volume weights.
For this set, test the upper trial value again with unit flux in each
selected group, retaining only the corresponding rows and columns of
:math:`D-S-F/q`, where :math:`D` is diagonal with the total cross sections.
Require positive production within the set. This is a local infinite-medium
test. A common volume factor cancels. Combining materials can hide a
multiplying region behind greater losses elsewhere, so each material and
group subset is tested separately. Consecutive cells with the same material
and subset share the calculation. The test neglects leakage, so it may
warn about a small or remote fuel region that cannot sustain the mode
in the actual geometry. A mode that requires coupling between different
materials can escape it.

A plain continued power iteration also supplies its preceding flux. A
spatially localized mode can grow while leaving the whole-domain balance
nearly unchanged. Repeat the upper test on fissile cells where the integral
of scalar flux summed over groups was positive and increased by a factor
greater than :math:`1/(1-0.001)`. Require more than :math:`10^{-6}` of
the domain's projected production in those cells. The cutoff suppresses
noise in dim tails. A weak region can also fill in as the iterate approaches
the dominant mode at a steady rate. Use only the whole-domain projection
when steady decay is observed and the growing region accounts for almost
all positive change in fuel. For this comparison sum the positive changes
of the cell integrals defined above over fissile cells. The sum outside
the region must be at most 0.001 times the sum inside. This guards against
assigning the decay of a different part of the solution to this region.

Specifically, let :math:`\rho` be the last measured convergence
rate of the normalized flux. Require :math:`\rho<1` and each of the preceding
two measured rates to differ from it by at most
:math:`0.001(1-\rho)` to infer steady decay. This tests the stability of
the factor used in the remaining-error estimate. A shorter history gives
no such evidence. These two scalars belong to the current execution only.

The restricted balance omits exchange across the cut.
A growing region can be fed by other regions or lose neutrons to them,
so this projection can warn even at an accurate :math:`k`. Conversely, steady
decay of the global change can conceal growth in a small region. An accelerated
step and a Newton step have different update maps and do not supply this
plain power comparison.

Only owned cells enter the sums. Above 128 groups, first reduce the row sums
and separate groups with a surplus at the upper trial value from the rest.
Distribute up to 128 bins proportionally between the two sets, preserving
group order within each. Sum both rows and columns in each bin. This limits
storage to three tables of at most 128 squared doubles and vectors linear
in the number of groups. One reduction to rank zero supplies the projected
rates and, for a nonlinear solve, the local test flags. Nonlinear solves
also reduce two scalars to obtain the flux cutoff. The check requires
no extra transport application or mesh-sized history.

Projection is a diagnostic. It can miss a mode with a different spatial
shape or one hidden by group coarsening. An absent group supplies no
measured shape. For power iteration the existing unresolved-flux check
remains important there.
Signed discretizations, inexact boundary currents and
near-singular matrices also limit the interpretation of these tests.

Acceleration of Power Iterations
--------------------------------

| Power Iterations can be slow to converge when the dominance ratio
  (ratio of the largest eigenvalue to the second largest eigenvalue) is
  close to 1 :cite:t:`reed1971effectiveness`. To remedy this,
  acceleration of Power Iterations is necessary. To do so, the
  second-moment method, a linearization of the variable Eddington-tensor
  method, is employed in OpenSn. For efficiency’s sake, a smaller number
  (often a single) inner iteration is perform. Thus, the PI acceleration
  starts by performing a standard transport sweep

  .. math:: \Psi^{\text{(o+1/2)}} = L^{-1} \left ( M\Sigma\Phi^{\text{(o)}} + \frac{1}{k^{\text{(o)}}_\text{eff}} M S_f^{\text{(o)}} \right) \,.

  Similar to other synthetic acceleration methods, a transport equation
  for the angular error :math:`\Psi-\Psi^{\text{(o+1/2)}}` is derived,
  with the variable without any superscript denoting the exact answer.
  However, a low-order approximation to the transport equation is
  employed to solve for the approximation of the scalar error
  :math:`\delta \Phi = \Phi - \Phi^{\text{(o+1/2)}}`. At this stage,
  this description gives rise to the Adams-Barbu method
  :cite:t:`adams_barbu_eig_2023` if the diffusion is chosen as
  the low-order operator. Note that an eigenvalue problem that contains
  an inhomogeneous source term needs to be solved. Then, the flux update
  would be given by
  :math:`\Phi^{\text{(o+1)}} = \Phi^{\text{(o+1/2)}} + \delta\Phi`.

| Rather than solving the low-order equations for the corrective term
  :math:`\delta\Phi`, one can recast the low-order equations directly in
  terms of the flux update :math:`\Phi^{\text{(o+1)}}`. When the
  low-order operator is chosen to be the second-moment method, a
  linearization of the variable Eddington-tensor method
  :cite:t:`morel_smm_2024`, the scheme implemented in OpenSn
  is obtained:

  .. math:: (A - \Sigma_0) \vartheta = \frac{1}{\lambda}F\vartheta + R(\Psi^{\text{(o+1/2)}}) \,,

  with :math:`A` a diffusion operator, :math:`\Sigma_0` a scattering
  operator, :math:`F` the fission operator, and :math:`R` the residual
  due to the unconverged transport-sweep step. This inhomogeneous
  eigenvalue problem is currently solved using a standard Power
  Iteration (index :math:`m`).

  .. math:: (A-\Sigma_0) \vartheta^{(m+1)} = \frac{1}{\lambda^{(m)}}F\vartheta^{(m)} + R(\Psi^{\text{(o+1/2)}}) \,.

  Upon convergence of the eigenproblem for the second-moment method, one
  sets

  .. math::

     \begin{aligned}
     k^{\text{(o+1)}}      & \leftarrow \lambda \\
     \Phi^{\text{(o+1)}}   & \leftarrow \vartheta
     \end{aligned}

  and one proceeds with a new outer iteration in transport, until
  convergence of the transport problem.

Coarse-Mesh Finite Difference Acceleration
------------------------------------------

OpenSn provides Coarse-Mesh Finite Difference (CMFD) acceleration for
discrete-ordinates power iteration. The implementation is a nonlinear
low-order acceleration scheme. During each outer power iteration OpenSn
performs a transport update, restricts the scalar flux and angular
outflow currents to a coarse mesh, assembles a coarse diffusion-like
k-eigenvalue problem that is consistent with the latest transport
currents, solves that low-order problem, and prolongs the resulting
coarse scalar-flux change back to the transport mesh as a multiplicative
correction.

The basic idea is that the transport sweep is accurate but expensive,
whereas the low-order CMFD problem is much cheaper and captures the
slowly converging error mode in the scalar flux. CMFD does not replace
the transport solve. Instead, it builds a coarse balance equation based
on the current transport iterate and uses that equation to predict how
the scalar flux should be corrected before the next transport iteration.
This makes CMFD nonlinear: the low-order operator, the condensed cross
sections, and the current closure all depend on the latest high-order
transport solution.

For a k-eigenvalue problem, the high-order transport iteration can be
written as

.. math::

   \mathcal{L}\psi
   =
   \mathcal{S}\phi
   +
   \frac{1}{k}\mathcal{F}\phi ,
   \qquad
   \phi = \mathcal{M}\psi ,

where :math:`\psi` is angular flux, :math:`\phi` is scalar flux,
:math:`\mathcal{L}` is the streaming-plus-collision operator,
:math:`\mathcal{S}` is scattering, :math:`\mathcal{F}` is fission
production, and :math:`\mathcal{M}` denotes angular integration. Power
iteration repeatedly lags the fission source, performs transport sweeps,
and updates :math:`k` from the change in fission production. CMFD inserts
an additional low-order step after the transport update. The low-order
step uses only scalar unknowns, so it cannot reproduce the angular
transport solution, but it can enforce a coarse neutron balance and
remove much of the slowly converging scalar-flux error.

The implementation is intentionally tied to the discrete-ordinates
transport data structures. The coarse mesh is built directly from the
transport mesh. A CMFD coarse cell :math:`I` is either a single
transport cell (the ``identity`` coarse-mesh option) or an aggregate of
fine transport cells. The default ``local_aggregation`` method builds
face-connected aggregates independently on each MPI rank. The
``global_aggregation`` method starts with these local aggregates and may
merge undersized aggregates with neighbors across rank boundaries.
Both methods allow an aggregate to span material blocks. The coefficient
calculation retains the material contributions of its fine cells.

For an aggregate or overlay, a coarse face :math:`f` groups fine faces
that share a neighboring coarse cell or boundary id and have the same
outward unit normal after rounding each component to the nearest
multiple of :math:`10^{-10}`. A bent interface between two coarse cells
can therefore have several coarse faces. The area of each coarse face
is the sum of its constituent areas. Its centroid is the area-weighted
mean of the fine-face centroids, and its normal is the normalized sum
of the fine-face area vectors.
The default aggregated coarse grid inherits the transport-mesh topology.
Logical-volume, Cartesian and reactor-lattice overlays instead assign each
fine cell to a user-defined region by its centroid. A region is split into its
face-connected parts, may contain several materials and may span MPI ranks.
Its interfaces are still built from the underlying fine faces, so the coarse
net currents are sums of transport face currents even where the region
boundary does not follow a mesh plane.

This section describes the method at the level used by OpenSn rather
than as pseudocode for the implementation. The important implementation
choices are the mathematical ones: how the fine transport solution is
restricted, how cross sections are collapsed, how coarse face currents
are made consistent with the latest transport sweep, how the coarse
k-eigenvalue problem is solved, and how the coarse solution is prolonged
back to the fine transport unknowns.

.. _theory_cmfd_restriction:

Restriction and energy collapse
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Let :math:`\phi_{i,n,g_f}` denote the transport scalar flux in fine cell
:math:`i`, node :math:`n`, and transport group :math:`g_f`, and let
:math:`V_{i,n}` denote the nodal volume contribution from the transport
spatial discretization. For a CMFD coarse cell :math:`I`, the restricted
coarse scalar flux for a coarse energy group :math:`g_c` is

.. math::

   \Phi_{I,g_c}
   =
   \frac{1}{V_I}
   \sum_{i \in I} \sum_n \sum_{g_f \in g_c}
   V_{i,n} \phi_{i,n,g_f},
   \qquad
   V_I = \sum_{i \in I} V_i .

The coarse energy groups are contiguous blocks of transport groups. If
the block size is one, every transport group is retained in the CMFD
system. With larger block sizes, several adjacent transport groups are
collapsed into one CMFD group. The number of CMFD energy groups is the
ceiling of the number of transport groups divided by this block size.

OpenSn homogenizes the material data in space and condenses it in energy
using the most recent fine-mesh scalar flux. This is the usual
reaction-rate-preserving weighting used in CMFD :cite:t:`openmoc_cmfd`.
Let

.. math::

   \Phi_{i,g_f}=\sum_n V_{i,n}\phi_{i,n,g_f},
   \qquad
   W_{I,g_c}=\sum_{i\in I}\sum_{g_f\in g_c}\Phi_{i,g_f}.

Unlike the volume-averaged coarse-group flux :math:`\Phi_{I,g_c}` above,
:math:`\Phi_{i,g_f}` is a volume integral that retains the fine-cell index and
transport group so that a coarse cell may contain several materials. For
coarse group :math:`g_c`, the removal cross section in coarse cell
:math:`I` is

.. math::

   \Sigma^r_{I,g_c}
   =
   \frac{
   \displaystyle \sum_{i\in I}\sum_{g_f \in g_c}
   \Sigma^t_{i,g_f}\Phi_{i,g_f}
   -
   \displaystyle \sum_{i\in I}\sum_{g_f \in g_c}
   \sum_{g_f^{\prime} \in g_c}
   \Sigma^{s,0}_{i,g_f^{\prime} \rightarrow g_f}\Phi_{i,g_f^{\prime}}
   }{
   W_{I,g_c}
   } .

The fine cells of a coarse cell that share a material block :math:`m`
form one material region, whose flux integral is

.. math::

   \Phi_{I,m,g_f}=\sum_{i\in I,\ m(i)=m}\Phi_{i,g_f}.

The removal, scattering, and production coefficients are linear in the
flux, so they are the same whether they sum over fine cells or over
material regions. OpenSn computes them from the region integrals.

The diffusion coefficient only sets the interface coupling that the
nonlinear current correction completes, so it does not affect the fixed
point. OpenSn weights it with the region magnitudes
:math:`|\Phi_{I,m,g_f}|`. A magnitude equals the region integral wherever
that integral is positive and keeps the coefficient positive. The
magnitude is taken after the signed fine-cell integrals of the region are
summed. OpenSn first homogenizes the transport cross section of each
fine energy group, with :math:`\Sigma^{tr}_{m,g_f}` the transport cross
section of material :math:`m`,

.. math::

   \overline{\Sigma}^{tr}_{I,g_f}
   =
   \frac{\displaystyle\sum_{m\in I}
   \Sigma^{tr}_{m,g_f}|\Phi_{I,m,g_f}|}
   {\displaystyle\sum_{m\in I}|\Phi_{I,m,g_f}|},
   \qquad
   D_{I,g_f}=\frac{1}{3\overline{\Sigma}^{tr}_{I,g_f}},

and then condenses the spatially homogenized diffusion coefficients,

.. math::

   D_{I,g_c}
   =
   \frac{
   \displaystyle \sum_{g_f \in g_c} D_{I,g_f}
   \sum_{m\in I}|\Phi_{I,m,g_f}|
   }{
   \displaystyle \sum_{g_f \in g_c}\sum_{m\in I}|\Phi_{I,m,g_f}|
   } .

The order matters: averaging material diffusion coefficients first
would average :math:`1/\Sigma^{tr}` rather than preserving the transport
reaction rate. If the homogenized transport cross section is below
:math:`\sigma_{void}` (:ref:`theory_dsa_void_diffusion`), the group is void,
and OpenSn instead averages the diffusion coefficients :math:`D_{m,g_f}` of
the acceleration methods,

.. math::

   D_{I,g_f}
   =
   \frac{\displaystyle\sum_{m\in I} D_{m,g_f}|\Phi_{I,m,g_f}|}
   {\displaystyle\sum_{m\in I}|\Phi_{I,m,g_f}|},

which are the coefficients :math:`D_{m,g}` of
:ref:`theory_dsa_void_diffusion` in the void groups of a material, or
:math:`1/(3\sigma_{tr,g})`, limited to :math:`1/(3 \cdot 10^{-12})`, for a
material without walls. Elsewhere a
homogenized transport cross section below :math:`10^{-12}` is limited to
:math:`10^{-12}`.

For source coarse group :math:`g_c^{\prime}` and destination coarse
group :math:`g_c`, the P0 scattering transfer and fission production
terms are

.. math::

   \Sigma^{s,0}_{I,g_c^{\prime} \rightarrow g_c}
   =
   \frac{
   \displaystyle \sum_{i\in I}\sum_{g_f \in g_c}
   \sum_{g_f^{\prime} \in g_c^{\prime}}
   \Sigma^{s,0}_{i,g_f^{\prime} \rightarrow g_f}\Phi_{i,g_f^{\prime}}
   }{
   W_{I,g_c^{\prime}}
   },
   \qquad
   F_{I,g_c^{\prime} \rightarrow g_c}
   =
   \frac{
   \displaystyle \sum_{i\in I}\sum_{g_f \in g_c}
   \sum_{g_f^{\prime} \in g_c^{\prime}}
   F_{i,g_f^{\prime} \rightarrow g_f}\Phi_{i,g_f^{\prime}}
   }{
   W_{I,g_c^{\prime}}
   } .

The production matrix includes delayed production when precursor use is
enabled. In adjoint mode the scattering, prompt-production, and delayed-
production operators are transposed before homogenization. The removal
coefficient uses the same formula with the transposed scattering matrix
and the adjoint flux weights. With energy collapse it therefore subtracts
the adjoint transfers between fine groups of the same coarse group, which
differ from the forward transfers. Without energy collapse it subtracts
only within-group scattering, which transposition leaves unchanged. The
diffusion coefficient uses the adjoint transport cross section, which
subtracts the P1 in-scatter instead of the P1 out-scatter.

The signed weights preserve the fine-mesh rates of the transport iterate
exactly, including where the scalar flux is negative, so no sign
condition is imposed on the condensed coefficients. The weights of
coarse group :math:`g_c` are replaced only when :math:`W_{I,g_c}` is
zero, non-finite, or satisfies
:math:`|W_{I,g_c}|\le 64\epsilon\sum_{m\in I}\sum_{g_f\in g_c}|\Phi_{I,m,g_f}|`,
where :math:`\epsilon` is the double-precision machine epsilon; below
this bound the sum is indistinguishable from roundoff. The test is
relative, so it is invariant under rescaling of an eigenvector. The
implementation then substitutes the physical fine-cell volumes
:math:`\sum_n V_{i,n}` for the flux weights of that coarse group, whose
coarse rates then no longer match the transport rates. The same
physical-volume rule constructs the first operator before a transport
iterate exists. The CMFD operator uses only the zeroth
scattering moment. Higher scattering moments may be present in the
high-order transport solve, but the CMFD correction accelerates only the
scalar balance. The first scattering moment still enters
:math:`\Sigma^{tr}` through the transport correction.

The cell-local terms in the CMFD matrix use the latest homogenized data
owned by the coarse cell. Homogenized diffusion coefficients are
exchanged between neighboring coarse-cell owners before interface
couplings are assembled, so both rows that share an interface use the
same two diffusion coefficients and the same coupling. The nonlinear current correction described
below is then responsible for making the assembled face current match
the latest transport current at the current iterate.

Coarse diffusion balance
~~~~~~~~~~~~~~~~~~~~~~~~

For each coarse cell :math:`I` and coarse group :math:`g_c`, OpenSn
assembles a balance equation of the form

.. math::

   \sum_{f \in \partial I} J_{I,f,g_c}
   + V_I \Sigma^r_{I,g_c}\Phi_{I,g_c}
   -
   V_I \sum_{g_c^{\prime} \ne g_c}
   \Sigma^{s,0}_{I,g_c^{\prime} \rightarrow g_c}\Phi_{I,g_c^{\prime}}
   =
   \frac{V_I}{k}
   \sum_{g_c^{\prime}} F_{I,g_c^{\prime} \rightarrow g_c}
   \Phi_{I,g_c^{\prime}} .

For an interior coarse face shared by owner cell :math:`I` and neighbor
cell :math:`J`, the diffusion part of the face coupling can be derived
by introducing a face value :math:`\Phi_{f,g_c}` and requiring the same
normal current on each side of the face. Here :math:`J_{I,f,g_c}` is
taken as positive outward from cell :math:`I` toward cell :math:`J`:

.. math::

   J_{I,f,g_c}
   =
   \frac{D_{I,g_c} A_f}{d_{I,f}}
   \left(\Phi_{I,g_c}-\Phi_{f,g_c}\right),
   \qquad
   J_{I,f,g_c}
   =
   \frac{D_{J,g_c} A_f}{d_{J,f}}
   \left(\Phi_{f,g_c}-\Phi_{J,g_c}\right).

Eliminating the face value gives a two-point coupling

.. math::

   J^{\text{diff}}_{I,J,g_c}
   =
   D^f_{I,J,g_c}\left(\Phi_{I,g_c}-\Phi_{J,g_c}\right),

where

.. math::

   D^f_{I,J,g_c}
   =
   \frac{D_{I,g_c}D_{J,g_c}A_f}
        {D_{I,g_c}d_{J,f} + D_{J,g_c}d_{I,f}},

with :math:`A_f` the coarse-face area and :math:`d_{I,f}` and
:math:`d_{J,f}` the centroid-to-face distances. This is the
same harmonic interface form obtained by eliminating the face flux in a
two-cell finite-difference stencil, generalized to OpenSn's arbitrary
mesh faces.

OpenSn uses the full distance from the coarse-cell centroid to the
coarse-face centroid,

.. math::

   d_{I,f} = \left\|\mathbf{x}_f-\mathbf{x}_I\right\|,

where :math:`\mathbf{x}_I` is the owner coarse-cell centroid and
:math:`\mathbf{x}_f` is the coarse-face centroid. For an aggregated or
overlay coarse face, OpenSn obtains the coarse-face area and centroid
from the contributing fine faces. On an orthogonal face, where
:math:`\mathbf{x}_f-\mathbf{x}_I` is parallel to the face normal
:math:`\mathbf{n}_{I,f}`, this equals the usual projected normal
distance :math:`|(\mathbf{x}_f-\mathbf{x}_I)\cdot\mathbf{n}_{I,f}|`.
On a skewed or ragged face it is larger. The projected distance tends to
zero where :math:`\mathbf{x}_f-\mathbf{x}_I` is nearly parallel to the
face, as on elongated or irregular aggregates, and would then make the
coupling grow without bound. The full distance keeps it bounded. This is
the orthogonal-correction decomposition of the face-normal gradient used
by finite-volume methods on non-orthogonal meshes, without the explicit
non-orthogonal correction those methods add. CMFD needs no such
correction: the current correction below makes the coarse currents
reproduce the transport currents for any coupling, so the coupling
affects only the stability of the iteration, not its fixed point.

The centroid of a nonconvex coarse cell can lie on one of its coarse
faces, so that :math:`d_{I,f} = 0`. That half of the interface then has
no resistance, and :math:`D^f_{I,J,g_c} = D_{J,g_c}A_f/d_{J,f}`, the
limit of the expression above. OpenSn stops with an error only if both
centroids lie on the face.

The face area :math:`A_f` is the physical face area. For equal diffusion
coefficients the coupling reduces to the intuitive form

.. math::

   D^f_{I,J,g_c}
   =
   \frac{D_{g_c} A_f}{d_{I,f}+d_{J,f}}.

The resulting spatial stencil is still a two-point flux approximation
(TPFA). A TPFA diffusion face flux uses only the two cell-centered
unknowns adjacent to the face. This is compact and inexpensive, and it is
the natural form for traditional CMFD. However, it is not a full
multi-point flux approximation (MPFA). An MPFA scheme would use a larger
local stencil to reconstruct face-normal gradients more accurately on
highly non-orthogonal meshes. OpenSn's CMFD face coupling is
geometry-aware, but it remains a two-cell diffusion-like closure plus a
nonlinear current correction from transport.

This uncorrected diffusion current is cheap and compact, but, by itself,
is not guaranteed to equal the net current produced by the high-order
transport sweep.
Traditional CMFD fixes this by adding a nonlinear current correction
:cite:t:`openmoc_cmfd`. In the net-current form of standard CMFD, the corrected current is

.. math::

   J_{I,J,g_c}
   =
   D^f_{I,J,g_c}\left(\Phi_{I,g_c}-\Phi_{J,g_c}\right)
   +
   \widetilde{D}_{I,J,g_c}\left(\Phi_{I,g_c}+\Phi_{J,g_c}\right).

The coefficient :math:`\widetilde{D}_{I,J,g_c}` is chosen so that this
expression exactly reproduces the latest restricted transport net
current :math:`\widetilde{J}_{I,J,g_c}` when evaluated with the latest
restricted transport scalar fluxes. Solving the preceding equation for
:math:`\widetilde{D}_{I,J,g_c}` gives

.. math::

   \widetilde{D}_{I,J,g_c}
   =
   \frac{
   \widetilde{J}_{I,J,g_c}
   -
   D^f_{I,J,g_c}\left(\Phi_{I,g_c}-\Phi_{J,g_c}\right)}
   {\Phi_{I,g_c}+\Phi_{J,g_c}} .

This is the fixed-point-preserving part of CMFD. If the high-order
transport iterate already satisfies the coarse balance, the low-order
operator evaluates to the same coarse currents and does not introduce an
artificial correction. In matrix form, the outward current contribution
from cell :math:`I` is

.. math::

   J_{I,J,g_c}
   =
   \left(D^f_{I,J,g_c}+\widetilde{D}_{I,J,g_c}\right)\Phi_{I,g_c}
   +
   \left(-D^f_{I,J,g_c}+\widetilde{D}_{I,J,g_c}\right)\Phi_{J,g_c}.

The transport net current :math:`\widetilde{J}_{I,J,g_c}` is obtained from
the discrete ordinates sweep outflow. For each fine face in a coarse
face, OpenSn adds the owner's outward angular outflow and subtracts the
neighbor's opposing outflow. If the neighbor cell is on another MPI rank,
the needed neighbor outflow is exchanged before the CMFD operator is
assembled.

OpenSn uses the partial-current CMFD (pCMFD) closure of :cite:t:`cho2003pcmfd`
instead. Let :math:`P_{I\rightarrow J,g_c}` be the restricted
outgoing partial current from coarse cell :math:`I` through the face shared
with :math:`J`, and let :math:`P_{J\rightarrow I,g_c}` be the opposing outgoing
partial current from :math:`J`. Each partial current is modeled with half of
the diffusion coupling and its own nonlinear correction:

.. math::

   J^{+}_{I,J,g_c}
   =
   \frac{1}{2}D^f_{I,J,g_c}\left(\Phi_{I,g_c}-\Phi_{J,g_c}\right)
   +
   \widehat{D}^{+}_{I,J,g_c}\Phi_{I,g_c},
   \qquad
   J^{-}_{I,J,g_c}
   =
   \frac{1}{2}D^f_{I,J,g_c}\left(\Phi_{J,g_c}-\Phi_{I,g_c}\right)
   +
   \widehat{D}^{-}_{I,J,g_c}\Phi_{J,g_c}.

The corrections are chosen so that :math:`J^{+}` and :math:`J^{-}` reproduce
:math:`P_{I\rightarrow J,g_c}` and :math:`P_{J\rightarrow I,g_c}` when evaluated
with the latest restricted transport scalar fluxes:

.. math::

   \widehat{D}^{+}_{I,J,g_c}
   =
   \frac{P_{I\rightarrow J,g_c}
   - \frac{1}{2}D^f_{I,J,g_c}\left(\Phi_{I,g_c}-\Phi_{J,g_c}\right)}
   {\Phi_{I,g_c}},
   \qquad
   \widehat{D}^{-}_{I,J,g_c}
   =
   \frac{P_{J\rightarrow I,g_c}
   - \frac{1}{2}D^f_{I,J,g_c}\left(\Phi_{J,g_c}-\Phi_{I,g_c}\right)}
   {\Phi_{J,g_c}}.

The outward net current is :math:`J^{\text{pc}}_{I,J,g_c} = J^{+}_{I,J,g_c} -
J^{-}_{I,J,g_c}`, so the diagonal face coefficient for cell :math:`I` is
:math:`D^f_{I,J,g_c}+\widehat{D}^{+}_{I,J,g_c}` and the off-diagonal coefficient
multiplying :math:`\Phi_{J,g_c}` is
:math:`-D^f_{I,J,g_c}-\widehat{D}^{-}_{I,J,g_c}`. Like the net-current closure,
this form reproduces the latest transport net current, so the CMFD fixed point
is unchanged. It differs in how the coarse operator responds to a change of the
coarse flux: the diffusion coupling is retained in both one-sided currents.

The closure divides by the restricted coarse scalar fluxes :math:`\Phi_{I,g_c}` and
:math:`\Phi_{J,g_c}`, the volume averages of the transport scalar flux over the coarse cells and
coarse groups defined in :ref:`theory_cmfd_restriction`, so it needs them to be nonzero. The
checks of the coarse problem described below need more: every restricted flux of an active
group must be positive. A group is active when a fission chain can supply it, as defined below. A
discontinuous transport discretization can give negative cell fluxes and partial
currents in optically thick transport cells, and a restricted flux there can be negative. The
coarse eigensolve corrects an update only when its coarse problem is certified to have a positive
fundamental mode. Otherwise the update keeps the unaccelerated transport iterate.

The net-current closure, as in standard CMFD, can make the coarse correction oscillate or
diverge when the coarse cells are optically thick. The partial-current closure remains stable
with a full (unrelaxed) correction over a much wider range of coarse-cell optical thickness,
and it was never slower in OpenSn's tests, so it is the only closure OpenSn implements. Dropping the diffusion coupling from the partial currents,
which reduces the closure to partial-current coarse-mesh rebalance, is not
equivalent: rebalance can diverge on optically thin coarse cells unless the
correction is strongly relaxed. The closure affects
only the CMFD operator; it does not alter the high-order transport equation.

With one transport sweep per update, the convergence rate of CMFD grows with the optical thickness
of the coarse cells. A Fourier analysis, which linearizes the update about the infinite-medium
solution and computes the spectral radius of the linearized update on a periodic slab
:cite:t:`larsen_DSA_1984`, :cite:t:`zhu2016optimally`, gives the rates of OpenSn's linear
discontinuous discretization. For a fixed-source iteration the rate
approaches the scattering ratio :math:`c`. In the power iteration the sweep uses the lagged
scattering and fission sources, whose ratio to the total cross section is one at criticality, so
the rate approaches one and does not depend on :math:`c`: 0.58, 0.76, 0.85 and 0.93 per update at
1, 2, 3 and 5.4 mean free paths, nearly independently of the number of transport cells in a
coarse cell. ``tools/analysis/cmfd_fourier_analysis.py`` computes both cases. OpenSn's measured
power-iteration rates in infinite media agree to 0.01 from 1 to 16 mean free paths for every
scattering ratio, and the warning for optically thick coarse cells quotes the power-iteration
rates.

This current matching is what distinguishes CMFD from simply solving an
ordinary coarse diffusion problem. The diffusion coefficient supplies a
reasonable low-order stencil, but the nonlinear correction supplies
consistency with the transport solution that generated the current
iterate. Consequently, at convergence of the high-order transport
iteration, the CMFD correction tends to the identity correction instead
of pushing the solution toward the solution of an unrelated diffusion
problem.

For a non-reflecting boundary face, OpenSn uses a one-sided boundary
leakage coefficient. Before transport currents are available this
coefficient is :math:`A_f/2`; after a transport update it is replaced by
the measured outward current divided by the owner coarse scalar flux.
Reflecting boundaries do not contribute net leakage to the CMFD balance.

The first CMFD operator assembled during initialization has no transport
current data yet, so it uses the diffusion face coefficients and the
initial boundary leakage approximation. After each transport update, the
neighboring coarse scalar fluxes and face outflows needed on processor
boundaries are exchanged, the transport net currents are reconstructed,
and the nonlinear CMFD operator is reassembled before solving the coarse
problem.

Two residuals characterize the coarse balance. The assembled-operator residual is

.. math::

   r_A = A(\Phi^{\text{HO}})\Phi^{\text{HO}} - b_A,
   \qquad
   b_A = \frac{1}{k}F(\Phi^{\text{HO}})\Phi^{\text{old}},

where :math:`A` is the assembled operator with the current closure. The transport-current
residual is

.. math::

   r_T = L_T\Phi^{\text{HO}} - b_A,

where :math:`L_T` has the removal and scattering terms of every group and replaces the face terms of
:math:`A` by the directly restricted transport net currents. OpenSn reports
:math:`\|r_A\|_2/\|b_A\|_2` and :math:`\|r_T\|_2/\|b_A\|_2` with ``verbose=True``. Both use the
complete restricted transport flux and production. They differ only by the face terms when the flux
of every inactive group, defined below, is zero, as it is after the first applied correction. Until
then they also differ by the terms of the inactive groups, because :math:`A` has an identity row for
each of them and omits their scattering into active groups. The residuals are diagnostics: the power
iteration decides convergence with its eigenvalue, fission-source and flux tests, which do not depend on
the coarse mesh.

A corrected update and an update whose correction was skipped are steps of two different
fixed-point maps, the accelerated and the unaccelerated power iteration. The power iteration's
tests estimate the error from the changes of its last three updates (two ratios of successive
changes), which measure one map only if those updates were all corrected or all skipped. CMFD
allows convergence only then, so an iteration whose every correction is skipped converges as the
unaccelerated power iteration does.

Matrix form and coarse solve
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The assembled system may be written as

.. math::

   A(\Phi^{\text{HO}})\Phi
   =
   \frac{1}{k}F(\Phi^{\text{HO}})\Phi ,

where the operator and cross sections are built from the latest
high-order transport iterate :math:`\Phi^{\text{HO}}`. The unknown
ordering is cell-major, with all CMFD energy groups for a coarse cell
stored contiguously. The spatial off-diagonal entries couple neighboring
coarse cells in the same coarse group; the cell-local block couples
coarse groups through scattering and fission production.

CMFD first finds the active coarse energy groups, those that a fission chain can supply. Each
nonzero scattering entry in a retained moment gives a directed edge from the incident coarse group
to the outgoing coarse group, and so does each nonzero entry of the fission production matrix,
including delayed production when enabled. The graph uses the union over materials on the mesh and
the transposed couplings in adjoint mode. Starting with every group active, CMFD keeps the groups
that production by the active groups reaches, directly or through a chain of scattering edges, and
repeats this until the set no longer changes. A group that produces fission neutrons but that no
active group feeds is therefore inactive. Combining materials and energy ranges can retain extra
groups. Streaming preserves energy, so this construction cannot miss a source path. If no group
remains, the problem has no nonzero eigenvalue, and CMFD throws an error.

An inactive group has no source in the eigenproblem: its transport equation is homogeneous, or its
only sources come from other inactive groups. Its flux in the fundamental mode is therefore zero.
CMFD solves the principal eigenproblem on the active groups. It retains the full vector layout by
inserting identity rows with zero right-hand sides for inactive groups and omitting their columns
from the active equations, so the coarse solution is zero there. The checks of the operator, the
Collatz-Wielandt bounds and the tests of the correction ratios use only active entries. The
correction applies the zero coarse solution to the transport iterate. Without this, the starting
flux of an inactive group would decay only as fast as scattering allows. If that group is fissile,
its fission neutrons would meanwhile dominate the production ratio that updates :math:`k`, which
could then stay near its starting value for many iterations. The final unaccelerated verification
uses all groups.

The coarse eigenproblem is solved only when it is certified to have a positive fundamental mode.
OpenSn checks that the assembled operator :math:`A` is a nonsingular M-matrix. Every active
restricted flux must be positive, so that every closure coefficient is defined and finite, every
off-diagonal entry nonpositive, and every diagonal entry positive: :math:`A` is then a Z-matrix.
A Z-matrix is a nonsingular M-matrix exactly when some :math:`x > 0` has :math:`Ax > 0`
(:cite:t:`berman1994nonnegative`, chapter 6). Strict
diagonal dominance by rows is the special case :math:`x = 1`. Strict dominance by columns gives
:math:`x = 1` for :math:`A^T` instead, which suffices because :math:`A` is a nonsingular M-matrix
exactly when :math:`A^T` is. The forward operator is dominant by columns, because its column sums
are the coarse absorption plus the boundary leakage, but the adjoint operator, whose energy
coupling is transposed while its face closures are not, need not be. OpenSn
computes the witness: for a nonsingular M-matrix, :math:`A^{-1} \ge 0` has no zero row, so
:math:`y = A^{-1}\mathbf{1} > 0` and :math:`Ay = \mathbf{1} > 0`, and for any other Z-matrix no
such vector exists. It solves :math:`Ay = \mathbf{1}` with the factorization that the first coarse
iteration uses, and checks :math:`y > 0` and :math:`Ay > 0` with an explicit product, so that a
passed test does not depend on the accuracy of the solve. The test is one-sided: a failed test
shows that :math:`A` is not a nonsingular M-matrix only if the computed :math:`y` has the signs of
:math:`A^{-1}\mathbf{1}`. A failed test therefore leaves :math:`A` uncertified, which skips the
correction, but it does not prove that :math:`A` is not an M-matrix. When the positivity test
fails, OpenSn applies the backward-error test of the coarse solves, described below, to the solve
of :math:`Ay = \mathbf{1}`. If that solve is not accepted, the correction is skipped as a failed
coarse linear solve. That reason names the failed solve, not the cause of the failed positivity
test. The :math:`2 \times 2` matrix with unit diagonal and off-diagonal entries :math:`-2` is
not an M-matrix, and even its exact witness :math:`(-1, -1)` fails the test, while an inaccurate
solve of it can also fail the backward-error test. An accepted solve does not settle the signs
either: a small backward error bounds the error of :math:`y` only through the condition number of
:math:`A`. For :math:`A = \mathrm{diag}(1, 10^{-12})`, a nonsingular M-matrix, a
computed :math:`y = (-1, 10^{12})` would have a backward error of about :math:`2 \times 10^{-12}`
and fail the test. Such a correction is skipped as not certified. A passed positivity test needs
no such check. A product entry counts as positive only beyond the rounding error bound of a sum of
:math:`n` terms, :math:`n\,u` times the sum of their magnitudes, with :math:`u` the unit roundoff
(:cite:t:`higham2002accuracy`, section 3.1). OpenSn also checks that the condensed production
:math:`F` is nonnegative and finite. Then :math:`A^{-1} \ge 0`, and
:math:`B = A^{-1}F \ge 0`. By the Perron-Frobenius theorem the spectral radius of :math:`B` is the
fundamental eigenvalue :math:`k_0`, with a nonnegative eigenvector, and for every positive
vector :math:`x` the Collatz-Wielandt bounds hold:

.. math::

   \min_i \frac{(Bx)_i}{x_i} \le k_0 \le \max_i \frac{(Bx)_i}{x_i}

(:cite:t:`varga2000matrix`, chapter 2). An update whose coarse
problem is not certified keeps the unaccelerated transport iterate, with a one-time warning that
reports which property failed.

OpenSn then solves the coarse k-eigenvalue problem with a Wielandt-shifted power iteration. The
coarse operator is fixed during these iterations; it is assembled from the latest high-order
transport iterate. With a shift :math:`k_s`, each iteration solves

.. math::

   \left(A - \frac{1}{k_s}F\right)\Phi^{(m+1)}
   =
   \left(\frac{1}{k^{(m)}} - \frac{1}{k_s}\right)F\Phi^{(m)} ,

and updates the eigenvalue estimate with the production :math:`P^{(m)}` of each iterate by

.. math::

   \frac{1}{k^{(m+1)}}
   =
   \frac{1}{k_s}
   + \left(\frac{1}{k^{(m)}} - \frac{1}{k_s}\right)\frac{P^{(m)}}{P^{(m+1)}} ,

which for :math:`k_s = \infty` is the usual update :math:`k^{(m+1)} = k^{(m)} P^{(m+1)}/P^{(m)}`.
The iteration converges by :math:`(1/k_0 - 1/k_s)/(1/k_1 - 1/k_s)` per iteration instead of by the
dominance ratio :math:`k_1/k_0`, which is close to one in large problems, and it converges to the
mode whose :math:`1/k` is nearest :math:`1/k_s`. For :math:`k_s > k_0` the spectral radius of
:math:`B/k_s` is below one, so

.. math::

   \left(A - \frac{1}{k_s}F\right)^{-1} = \left(I - \frac{B}{k_s}\right)^{-1} A^{-1}
   = \sum_{n=0}^{\infty} \left(\frac{B}{k_s}\right)^n A^{-1} \ge 0 ,

every iterate stays nonnegative, and the iteration converges to the fundamental mode.

The first iteration is unshifted. It applies :math:`B` to the restricted transport flux, which the
checks above ensure is positive. The shift :math:`k_s` of all further iterations is its
Collatz-Wielandt upper bound, raised by a round-off allowance of :math:`100\epsilon`, about
:math:`2 \times 10^{-14}`, relative to the bound. The bound can equal :math:`k_0`: when the start is
already an eigenvector, when only one coarse value has fission, and when :math:`B` is reducible.
For :math:`A = I`, :math:`F = \mathrm{diag}(2, 1)` and :math:`x = (1, 1)` the bounds are 1 and 2, and
:math:`k_0 = 2`. A shift at such a bound would make the operator singular, and the allowance keeps
the shift above :math:`k_0`. An inexact solve can still put the computed bound below :math:`k_0` by
more than the allowance. The shifted iteration then still converges to the eigenvalue nearest the
shift, which is :math:`k_0` unless the gap to :math:`k_1` is as small as the error of that solve, but
its iterates need not stay nonnegative. An iterate whose production is not positive ends the coarse
eigensolve without a correction, and a coarse value that is not positive skips the correction, so
such a shift never gives a correction with a negative ratio. The closer the transport iterate is to
the fundamental mode, the closer the bound is to :math:`k_0` and the faster the shifted iteration
converges. A shifted operator near singularity does not spoil the iterates: inverse iteration with a
backward stable solver gives an accurate eigenvector direction however close the shift is
:cite:t:`peters1979inverse`, :cite:t:`ipsen1997computing`.

The coarse eigensolve is an inner iteration of the power iteration. It stops when the change of
the production-normalized coarse flux, divided by :math:`1-\rho` with :math:`\rho` its estimated
convergence rate, and the relative change of :math:`k` are both below :math:`10^{-2}\,\delta`,
where :math:`\delta` is the relative change that the transport update made to the normalized
coarse flux. Both iterates are normalized by their coarse fission production with the coarse
data of the update, so :math:`\delta` is defined only when both productions are positive. If the
restricted iterate before the transport update has a production that is not positive and
finite, the coarse eigensolve is not attempted and the correction is skipped. An inner tolerance proportional to the outer change, with the factor :math:`\eta`
(the forcing term) below one, perturbs each outer update by at most :math:`\eta` times its change
:cite:t:`dembo1982inexact`. For an
outer iteration that converges linearly with rate :math:`\rho`, a change is at most
:math:`(1 + \rho)` times the error, so the perturbed rate is at most
:math:`\rho + \eta (1 + \rho)`. With :math:`\eta = 10^{-2}` it stays below one while
:math:`\rho < 0.98`, which covers coarse cells up to about 13 mean free paths. Measured rates
agree with the Fourier rates of exact coarse solves up to 0.988. A fixed tolerance would instead add an error of its size to every correction and stall the
outer iteration once its own error reached that level. At most 1000 iterations are done. A coarse
solve that reaches that limit, or whose production or eigenvalue is not a positive finite number,
gives no correction: that update is skipped, with a one-time warning.

The shifted iteration changes the amplitude of the coarse solution, so OpenSn rescales it to the
amplitude the unshifted iteration would reach.

The coarse linear solves use a PETSc direct LU factorization (SuperLU_DIST, MUMPS, or PETSc's
own LU on one rank) when the estimated memory of the factorization, from the nested-dissection
fill of the coarse graph, is at most 1 GiB per MPI rank, and FGMRES with an additive Schwarz
preconditioner and ILU(0) subdomain solves otherwise. A coarse solve is accepted when it is the
exact solution of a nearby system: its normwise backward error
:math:`\|r\|_2/(\|A\|_F\,\|x\|_2 + \|b\|_2)`, the smallest relative perturbation of the operator
and right-hand side that :math:`x` solves exactly :cite:t:`rigal1967compatibility`
(:cite:t:`higham2002accuracy`, theorem 7.1), must be within the relative tolerance of the linear
solver. The Frobenius norm :math:`\|A\|_F` is that of the rows of the active groups. The identity
rows of the inactive groups are not part of the system that is solved, and they would dominate the
norm of an operator with small coefficients. The residual :math:`r` covers every row. A solve whose
true residual norm :math:`\|r\|_2` is within the absolute tolerance of the
linear solver is also accepted. By default that tolerance is :math:`10^{-200}`, so only the
backward-error test applies unless a larger one is set. If
:math:`\|A\|_F\,\|x\|_2 + \|b\|_2` is zero, the backward error is undefined and the solve is not
accepted. That happens when the flux is so small that the squares of its values underflow. PETSc
reports success for
every direct solve and tests the preconditioned residual of iterative ones, so the test uses the
true residual. A relative residual :math:`\|r\|/\|b\|` is not used: near the eigenvalue the
shifted solution grows like :math:`\|b\|` over the distance of the shift from :math:`k_0`, and the
relative residual of a backward stable solve grows with it, although its direction is accurate.
If a coarse linear solve fails, the correction from that outer iteration is not applied.

The updated coarse eigenvalue is computed from the ratio of coarse
fission production rates. Define

.. math::

   P(\Phi)
   =
   \sum_{I,g_c,g_c^{\prime}}
   V_I F_{I,g_c^{\prime}\rightarrow g_c}\Phi_{I,g_c^{\prime}} .

Then

.. math::

   k^{(m+1)}
   =
   k^{(m)}
   \frac{P(\Phi^{(m+1)})}
        {P(\Phi^{(m)})}.

The production sum is reduced globally over all MPI ranks.

Prolongation and admissibility
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

After the coarse solve, OpenSn applies a multiplicative correction to the high-order transport
iterate. If :math:`\Phi^{\text{HO}}_{I,g_c}` is the restricted scalar flux
after the transport update and :math:`\Phi^{\text{CMFD}}_{I,g_c}` is the coarse solution, the
correction is unrelaxed, :math:`\Phi^{\text{corr}}_{I,g_c} = \Phi^{\text{CMFD}}_{I,g_c}`.

For every fine cell and node inside coarse cell :math:`I`, and for every
fine transport group :math:`g_f` belonging to coarse group :math:`g_c`,
the accepted candidate is prolonged as a ratio:

.. math::

   \phi^{\text{new}}_{\ell,i,n,g_f}
   =
   \phi^{\text{HO}}_{\ell,i,n,g_f}
   \frac{\Phi^{\text{corr}}_{I,g_c}}
        {\Phi^{\text{HO}}_{I,g_c}} .

The same ratio scales every flux moment :math:`\ell`, the scalar flux and the higher moments
alike, so the correction scales the angular flux that the moments describe. Scaling the scalar
flux alone would leave the higher moments of the transport iterate. After a large correction, such
as one that lowers the thermal flux many times next to a vacuum boundary, they would dominate the
anisotropic scattering source of the next sweep and make it negative.

An accepted correction scales the saved angular flux at every node and direction
and the outgoing partial currents on each fine face by this same cell and group ratio.
This preserves the zeroth moment and the outgoing angular integral even if the
iteration stops immediately after the correction.

The sweep also reads lagged angular fluxes: the incoming fluxes of opposing reflecting
boundaries and the fluxes where a sweep cycle is broken, within or between MPI ranks. They come
from the previous sweep, so they describe the transport iterate before the correction. Each is
scaled by the ratio of the cell that reads it, in every direction, so that the corrected iterate
describes one angular flux. Left unscaled, they would carry the uncorrected flux into the next
sweep. The scaling does not change the fixed point, where all ratios are one.

The ratio of an inactive group is zero. The checks above ensure that every active restricted flux is
positive, and with exact solves the coarse eigensolve keeps every coarse iterate nonnegative. An
active coarse value can still be exactly zero when the coarse operator does not connect it to any
fission source. An example is one group in two coarse cells that exchange no neutrons, of which only
the first is fissile: for :math:`A = I`, :math:`F = \mathrm{diag}(2, 0)` and :math:`x = (1, 1)`,
:math:`Bx = (2, 0)`. The group is active because fission supplies it in the first cell. A ratio of
an active group that is not positive and finite, from such a value or from a coarse solve that was
not accurate enough to keep the iterates nonnegative, skips the correction. The whole correction is
also skipped, keeping the unaccelerated transport update for that outer iteration, if it produces a
non-finite flux moment, the scalar flux or a higher moment, or a non-finite or non-positive
k-eigenvalue. The correction is not damped: its fixed point is the transport solution, and damping
only slows the approach to it.

The eigenvalue returned to the outer power iteration is consistent with the accepted fine-mesh
scalar flux. Let :math:`k_{\text{old}}` be the eigenvalue of the previous power iteration, and
:math:`P_{\text{prev}}`, :math:`P_{\text{tr}}` and :math:`P_{\text{corr}}` the fine-mesh fission
productions of the iterate before the transport update, of the transport update, and of the
corrected flux. The coarse eigensolve starts from the transport update with the eigenvalue
:math:`k_{\text{old}}`, and its solution is scaled so that the corrected flux reproduces the coarse
eigenvalue, so an applied correction returns

.. math::

   k = k_{\text{old}} \frac{P_{\text{corr}}}{P_{\text{tr}}} .

A skipped correction keeps the unaccelerated transport update and returns its power-iteration
eigenvalue

.. math::

   k = k_{\text{old}} \frac{P_{\text{tr}}}{P_{\text{prev}}}

at once, so that the outer iteration advances with the transport state.

CMFD Iteration Outline
~~~~~~~~~~~~~~~~~~~~~~

CMFD is a power-iteration accelerator in OpenSn. For each outer power
iteration:

#. The previous fine-mesh scalar flux is restricted to the CMFD mesh.
   This gives the coarse reference state for the new outer iteration.
#. The transport solver advances the high-order problem through the
   normal across-groupset process with ``sweeps_per_update`` within-group iterations (one by
   default) rather than a converged inner solve.
#. The new all-groups scalar flux is restricted to the CMFD mesh. The
   fine-group restricted flux is used for cross-section condensation, and
   the coarse-group restricted flux defines the current CMFD iterate.
#. Coarse-face net currents are reconstructed from the latest transport
   sweep. These currents define the nonlinear correction that makes the
   low-order current agree with the high-order current at the current
   iterate.
#. The nonlinear CMFD operator is assembled from the condensed material
   data, TPFA diffusion coupling, boundary leakage treatment, and the
   partial-current closure.
#. The coarse eigenproblem is certified: the active restricted fluxes are positive, the operator is an
   M-matrix, and the production is nonnegative and finite. An update whose coarse problem is not certified
   keeps the unaccelerated transport iterate.
#. A coarse power iteration, unshifted for one iteration and then shifted to the
   Collatz-Wielandt upper bound of that iteration, solves the low-order k-eigenvalue problem to a
   tolerance relative to the transport change. A coarse solve that does not converge to a
   positive, finite production and eigenvalue within 1000 iterations gives no correction.
#. An admissible correction multiplies the fine-mesh flux moments, stored directions, face
   outflows and lagged angular fluxes by the corresponding ratios.
#. The corrected fine-mesh scalar flux and corresponding fission-production
   ratio define the next power-iteration state. After three consecutive applied or skipped
   corrections, power iteration checks the eigenvalue, the optional cell fission sources and,
   unless ``flux_tol`` is zero, all flux moments. For moments :math:`u_n` normalized by total fission production, the
   measured change is :math:`\lVert u_n-u_{n-1}\rVert_2 / \lVert u_n\rVert_2` over all
   ranks, nodes, groups and moments. A final power iteration without acceleration checks
   the same quantities against the limits in the CMFD user guide.

Thus, the current implementation is not one accelerator per groupset. It
operates after the AGS transport update for the current outer iteration
and accelerates the all-groups scalar-flux balance.

Uncollided-flux Treatment
-------------------------

In streaming regions (low-density material), in regions with low amount
of scattering, and with localized small sources, the :math:`S_n` method
will exhibit ray effects (angular discretization error). These ray
effects can be mitigated by splitting the angular flux into uncollided
and collided components :cite:t:`hanuvs2019uncollided`:

.. math:: \Psi = \Psi^u + \Psi^c \,.

Then, the original transport problem
:math:`L\Psi = M\Sigma \Phi + MF\Phi + Q_{\text{ext}}` can be split into

#. The uncollided problem:

   .. math:: L\Psi^u =  Q_{\text{ext}}

   For this uncollided transport solve, one can compute the uncollided
   flux moments :math:`D\Psi^u` and the first-collision source moments

   .. math:: Q_{\text{fc}} =  M\Sigma \Phi^u + MF\Phi^u

   from scattering and, in a fissile material, fission production.
   :math:`F` is the fission production operator. It acts on the scalar
   moment only and includes delayed production whenever the fission source
   of the transport solve does.

#. The collided problem:

   .. math::

      \begin{cases}
              L\Psi^c & = M\Sigma \Phi^c + MF\Phi^c + Q_{\text{fc}} \\
              \Phi^c  & = D \Psi^c
          \end{cases}

Notes:

#. The inversion of the :math:`L` operator in the uncollided problem can
   be done using ray tracing, thus mitigating ray effects.

#. Ray tracing evaluates the optical depth
   :math:`\tau_g = \int_0^L \sigma_{t,g}\,ds` of the straight path between a
   point and the source. OpenSn has two ways of doing so, selected with
   ``ray_tracer``. The cell walk sums :math:`\sigma_{t,g}` times the chord over
   the cells along the path. The material-hull tracer uses the fact that the
   cross sections are constant in a material: it computes the length
   :math:`\ell_m` of the path in each material from its crossings with the
   faces between materials and with the domain boundary, and sets
   :math:`\tau_g = \sum_m \sigma_{t,g,m}\,\ell_m`. The lengths do not depend
   on the group. Both are the same integral, evaluated at the same quadrature
   points; see :ref:`material-hull-tracer`.

#. The near-source treatment described next can be applied to every cell
   (``method="ray_trace"``): all cells are then ray traced and no cell is
   swept. The ray-traced data of a cell, its projected flux and the leakage
   through its faces, do not depend on the other cells. By default the cells
   are then corrected for conservation from the source outward; the correction
   of a cell needs only the corrected leakage of the cells upwind of it, a few
   numbers per face and group. With ``conservation_correction=False`` the
   projected flux of every cell is kept as it is, no leakage is exchanged and
   no cell order is needed. Only this mode runs on several MPI ranks, and only
   with the material-hull tracer (``ray_tracer="material_hull"``); with the
   cell walk it requires one rank too. Each rank then traces its own cells
   without communication. The correction, when it is enabled, is split by
   energy group: each of the first :math:`\min(\text{groups}, \text{ranks})`
   ranks corrects the cells of all ranks in its own range of groups, in an
   order that depends only on the mesh, so the result does not depend on the
   partitioning.

#. Near a localized source the uncollided flux varies too steeply for the
   far-field treatment, and the cells that contain the source need a
   treatment of their own. The flux of a point source is singular at the
   source, and a small volumetric source has no singularity but a similarly
   steep near field. OpenSn's uncollided generator takes point sources, and,
   when every cell is ray traced with the material-hull tracer, steady
   volumetric sources given by blocks, whose emission is integrated along
   rays (see :ref:`material-hull-tracer`) and is not corrected for
   conservation. In the other modes a volumetric source can be supplied as
   weighted point sources at its volume-quadrature points (see the note on
   finite-volume sources below).
   Within the near-source region, OpenSn ray-traces both a volumetric
   least-squares projection of the scalar flux onto the local PWLD basis
   (from which cell removal is computed) and the outgoing face currents,
   using the point source's exact analytic attenuation, following the
   near-source treatment of :cite:t:`woodsford2026sweep`. For the true field,
   away from the source itself, :math:`\vec{\nabla}\cdot(\phi\vec{\Omega}_s)
   + \sigma_t\phi = 0`, so by the divergence theorem the incoming current
   plus the cell source equals the outgoing current plus absorption
   exactly; a mismatch between the two independently ray-traced quadratures
   is therefore purely a numerical artifact of finite quadrature resolution
   near the source's own near-singular field, not missing physics. OpenSn
   reconciles the two quadratures with the single shared scale factor from
   Eqs. (24)--(25) of :cite:t:`woodsford2026sweep`. It scales the raw
   least-squares projection (and thus removal) and outgoing currents by that
   factor, so that the cell's source, removal, and leakage balance exactly.
   Because no nonlinear positivity correction is applied, individual PWLD
   coefficients may be negative near the point-source singularity.
   The magnitude of that scale factor is reported as a diagnostic, with a
   warning if it becomes large. A large factor indicates that the local spatial
   flux shape is poorly resolved. The correction restores cell balance, but the
   mesh or source placement may still need refinement.

   The flux of a point source is singular at the source, so these
   quadratures cannot resolve it in the cell that contains the source. That
   cell is instead represented by its exact cell-average flux. With :math:`S`
   the emission rate of the point source in a group and
   :math:`R(\vec{\Omega})` the distance from the source to the cell boundary
   in direction :math:`\vec{\Omega}`, the volume integral of the flux and the
   leakage through face :math:`f` are

   .. math::

      \int_{V} \phi \, dV
      = \frac{S}{4\pi}\int_{4\pi}
        \frac{1 - e^{-\sigma_t R(\vec{\Omega})}}{\sigma_t} \, d\Omega ,
      \qquad
      J_f = \frac{S}{4\pi}\int_{\Omega_f} e^{-\sigma_t R(\vec{\Omega})} \, d\Omega ,

   where :math:`\Omega_f` is the solid angle subtended by face :math:`f`.
   OpenSn evaluates these over the cone from the source through each PWL side
   triangle of each face with a composite
   Gauss--Legendre rule in variables that keep the integrands smooth even when
   the source is close to a face, edge, or vertex of the cell. This makes the
   result much less sensitive to where the source lies than a rule in the
   original variables. The quadrature error still depends on the source position
   through the integration limits and the number of panels. The method applies
   to cells of any shape, provided every face is directly visible from the
   source, which is always the case in a convex cell. OpenSn accepts
   non-convex cells, for example in polyhedral meshes. In a non-convex 3D cell
   a ray from the source may leave the cell and re-enter it. If that happens,
   OpenSn falls back to the quadrature projection with a warning.

   In the source cell, every node of the scalar flux is set to the exact cell
   average. Because the flux is singular at the source, it varies strongly
   across the cell, and the cell-average treatment causes this variation to be
   lost. This loss in fidelity can only be reduced by refining the mesh around
   the source. The angular moments with :math:`\ell \geq 1` of the uncollided
   flux at a point :math:`\vec{r}` are the scalar flux times
   :math:`Y_{\ell m}(\vec{\Omega}_s)`, with :math:`\vec{\Omega}_s` the
   direction from the source to :math:`\vec{r}`. In the source cell they are
   formed from the constant cell average and projected onto the PWLD basis, so
   they still vary in space through :math:`Y_{\ell m}`. Accuracy near the
   source must still be checked through mesh refinement.

   The point source enters the balance of the source cell as
   :math:`S\,\Omega_c/(4\pi)`, where :math:`\Omega_c` is the solid angle the
   cell subtends at the source, computed exactly from the cell's faces. It
   equals :math:`S` for a source inside the cell, which must then be the only
   cell that contains it. A source on a vacuum boundary may belong to several
   cells, for example at a corner of the domain where several cells meet. Each
   of them receives :math:`S\,\Omega_c/(4\pi)`, and the faces between them,
   whose planes contain the source, carry no current. The remaining fraction
   leaves the domain directly and is counted as outflow. A source may also
   lie on :math:`k` reflecting planes. Its image across such a plane coincides
   with it, so none is made: the source has the strength :math:`S` of the whole
   source, of which :math:`2^{-k} S` is emitted into the domain and is its
   production rate. The fraction :math:`2^{-k} - \sum_c \Omega_c/(4\pi)`
   leaves through vacuum boundaries that contain the source, and is zero at the
   corner of three reflecting planes.

   When the source is close to an edge or vertex of its cell, it is also close
   to the cells that share that edge or vertex. Their quadrature leakages are
   then inaccurate, and because each near-source cell's correction factor is
   computed from the leakages it receives, the error propagates to every
   downstream cell. With the optional ``exact_near_source_leakage`` treatment,
   each convex near-source cell that shares a vertex with the source cell is
   integrated exactly over direction. The leakage through an outgoing face
   :math:`f` is

   .. math::

      J_f = \frac{S}{4\pi}\int_{\Omega_f} e^{-\tau(\vec{\Omega})} \, d\Omega ,

   where :math:`\tau` is the optical depth from the source to the face along
   :math:`\vec{\Omega}`, found by ray tracing, so heterogeneous media are
   handled. With :math:`\Delta(\vec{\Omega})` the chord length through the
   cell and :math:`\tau_{in} = \tau - \sigma_t \Delta` the optical depth to
   where the ray enters it, the volume integral is

   .. math::

      \int_{V} \phi \, dV
      = \frac{S}{4\pi}\sum_{f\,\mathrm{outgoing}}\int_{\Omega_f}
        e^{-\tau_{in}(\vec{\Omega})}\,
        \frac{1 - e^{-\sigma_t \Delta(\vec{\Omega})}}{\sigma_t} \, d\Omega ,

   which reduces to :math:`\Delta` as :math:`\sigma_t \to 0`. OpenSn
   evaluates the factor as :math:`-\mathrm{expm1}(-\sigma_t\Delta)/\sigma_t`,
   which has no cancellation error for small :math:`\sigma_t \Delta`, so
   optically thin cells need no Taylor expansion; only
   :math:`\sigma_t\Delta = 0` uses the limit :math:`\Delta`. These are the
   same integrals as for the cell containing the source, which is the case
   :math:`\tau_{in} = 0` with :math:`\Delta` the distance to the face, and
   OpenSn evaluates both with the same routine. The directions are integrated
   over each face side triangle by fanning it out from the point of the
   triangle closest to the source, with the radius graded by a :math:`\sinh`
   substitution, so the integrands remain smooth however close the source is
   to the cell. The two treatments differ only in how the flux inside the cell
   is represented: the projected flux shape of a neighbor cell is rescaled to
   the exact volume integral, while the source cell, whose projection cannot
   resolve the singularity, uses the constant cell average.

#. Finite-volume sources can be approximated externally by weighted point
   sources, for example at volume-quadrature points. Those quadrature points
   and the spatial mesh should be selected together so the point sources do
   not lie close to cell boundaries. Convergence must be checked with respect
   to both discretizations. The uncollided problem uses explicit point sources
   and must run with exactly one MPI rank, except when every cell is ray traced
   with the material-hull tracer (``method="ray_trace"`` and
   ``ray_tracer="material_hull"``), as described above. On that rank, physical sources are processed
   sequentially. ``OPENSN_NUM_THREADS`` parallelizes the bulk sweep over energy
   groups, and the ray tracing of the near-source region and reflected-image
   projection over cells. The conservation correction of the near-source cells,
   which depends on the corrected leakages of their upstream cells and so
   follows the cells from the source outward, and moment accumulation remain
   single-threaded. The resulting
   HDF5 file can be used by a subsequent collided calculation on the same mesh
   with one or more MPI ranks.

#. Planar, mutually orthogonal reflecting symmetry boundaries are represented
   by image sources; no image is made across a plane that contains the source.
   To compute attenuation from an image source, OpenSn
   reflects any portion of the ray outside the physical domain back into the
   domain, then performs the standard attenuation calculation along the
   resulting physical path. Each image copies the group-dependent strength of
   its physical source point. Thus an image of a point used in a weighted
   approximation of a finite-volume source retains that point's source weight.
   Image-source flux is projected with the standard finite-element volume
   quadrature and receives no near-source conservation correction. This
   image-source construction is an OpenSn extension to the published algorithm.
   For image sources, absorption is computed using the volume quadrature, while
   outflow is computed using a separate face quadrature. Because these
   integrations have no conservation correction, their finite-quadrature errors
   are not forced to satisfy particle balance, and the resulting discrepancy
   appears in the reported balance residual.

#. The published method considered isotropic scattering and therefore needed
   only the scalar uncollided flux. OpenSn extends it to anisotropic scattering
   by constructing higher angular moments without an :math:`S_n` angular
   quadrature. For a point source at :math:`\vec{r}_s`, the uncollided angular
   flux at :math:`\vec{r}` is concentrated in the ray direction

   .. math::

      \vec{\Omega}_s(\vec{r}) =
      \frac{\vec{r}-\vec{r}_s}{\lVert\vec{r}-\vec{r}_s\rVert},

   so its moments are

   .. math::

      \phi^u_{\ell,m,g}(\vec{r}) =
      Y_{\ell,m}\!\left(\vec{\Omega}_s(\vec{r})\right)
      \phi^u_g(\vec{r}).

   OpenSn evaluates this product at each finite-element volume quadrature point
   and projects it onto the local PWLD basis. In cell :math:`K`, the nodal
   coefficients satisfy

   .. math::

      \sum_j M^K_{ij}\Phi^{u,K}_{\ell,m,g,j}
      \simeq
      \sum_q b_i(\vec{r}_q)
      Y_{\ell,m}\!\left(\vec{\Omega}_s(\vec{r}_q)\right)
      \phi^u_g(\vec{r}_q) J_q w_q,

   where :math:`M^K_{ij}=\int_K b_i b_j\,dV`. This projection is performed
   separately for every physical and reflected source and the resulting
   coefficients are summed. The real spherical-harmonic convention is the
   one defined in :doc:`background`; in particular, :math:`Y_{0,0}=1`, so the
   zeroth moment is the scalar flux. ``scattering_order`` selects the maximum
   :math:`\ell` written to the HDF5 file and must be at least the scattering
   order of the collided calculation.

#. The collided problem is quite similar to a standard :math:`S_n` so
   the solution techniques described early apply straightforwardly. The
   first-collision source plays the role of the external source in this
   problem.

#. The same split applies to the adjoint problem with a point detector as the
   adjoint source. OpenSn solves the adjoint along the quadrature directions
   with the transposed transfer and production matrices (see
   :doc:`adjoint`). In that orientation the adjoint uncollided flux of a point
   detector is the uncollided flux above, because it depends only on
   :math:`\sigma_t`, and the first-collision source is
   :math:`Q^\dagger_{\text{fc}} = M\Sigma^T \Phi^{u\dagger} + MF^T \Phi^{u\dagger}`,
   with the delayed production in :math:`F^T` transposed as well. The
   uncollided moments are added to the collided solution before the adjoint
   solution is reoriented, which
   multiplies the moments of degree :math:`\ell` by :math:`(-1)^\ell`. The
   physical adjoint uncollided angular flux at :math:`\vec{r}` is therefore
   concentrated in the direction :math:`-\vec{\Omega}_s(\vec{r})`, toward
   the detector.


References
----------
    
.. bibliography::
   :style: unsrtalpha
   :filter: False

   DSA_wang_ragusa
   adams1993two
   adams_barbu_eig_2023
   adams_larsen_iter_methods
   cho2003pcmfd
   fichtl2009krylov
   guthrie1999gmres
   hanuvs2019uncollided
   berman1994nonnegative
   dembo1982inexact
   higham2002accuracy
   ipsen1997computing
   larsen_DSA_1984
   morel1982synthetic_anisotropic
   peters1979inverse
   rigal1967compatibility
   varga2000matrix
   zhu2016optimally
   morel_smm_2024
   woodsford2026sweep
   openmoc_cmfd
   oliveira1998preconditioned
   pattonapplication
   ragusa_hanus_TG_2020
   ragusaturcksinMIP_PWL2014
   reed1971effectiveness
   saad1986gmres
   saad2003iterative
   warsa2004krylov
