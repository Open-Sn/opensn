Adjoint Flux Formalism
======================

Discrete adjoint formulation
----------------------------

Using OpenSn's standard discrete angular operators, the multigroup adjoint
transport equation for quadrature direction :math:`\vec{\Omega}_n` is

.. math::

   \begin{gathered}
   -\frac{1}{v_g}\frac{\partial \psi^{\dagger,g}_n(\vec{r},t)}{\partial t}
   -\vec{\Omega}_n\cdot\vec{\nabla}\psi^{\dagger,g}_n(\vec{r},t)
   +\sigma_t^g(\vec{r},t)\psi^{\dagger,g}_n(\vec{r},t) \\=
   \sum_{g'=1}^{G}\sum_{\ell,m}
   \frac{2\ell+1}{\mathcal{N}}\sigma^{g\to g'}_{s,\ell}(\vec{r})
   Y_{\ell,m}(\vec{\Omega}_n)\phi^{\dagger,g'}_{\ell,m}(\vec{r},t)
   +Q^{\dagger,g}_{\mathrm{ext},n}(\vec{r},t),
   \qquad 1\le g\le G.
   \end{gathered}

Here :math:`\psi^{\dagger,g}_n` and
:math:`Q^{\dagger,g}_{\mathrm{ext},n}` denote the angular flux and source
in direction :math:`\vec{\Omega}_n`. The discrete moments and quadrature
normalization are

.. math::

   \phi^{\dagger,g}_{\ell,m}(\vec{r},t)
   =\sum_{n=1}^{N_{\mathrm{dir}}}w_nY_{\ell,m}(\vec{\Omega}_n)
   \psi^{\dagger,g}_n(\vec{r},t),
   \qquad
   \mathcal{N}=\sum_{n=1}^{N_{\mathrm{dir}}}w_n=1.

OpenSn normalizes the quadrature weights to one, so the reconstruction
prefactor :math:`(2\ell+1)/\mathcal{N}` reduces to :math:`2\ell+1`.
See :doc:`discretization` for the discrete angular operators.

Note that:

#. streaming is reversed, the streaming term now has a :math:`-` sign,

#. time is reversed, the temporal derivative term now has a :math:`-`
   sign,

#. the energy transfer in the scattering term has been reversed (now
   they are from :math:`g` to :math:`g'`),

#. a similar reversal of the energy transfer in the fission term is
   required when fission is included,

#. an external adjoint source is present.

Adjoint boundary conditions of Dirichlet type are now supplied either as
a known outgoing adjoint flux

.. math:: \psi^{\dagger,g}(\vec{r},\vec{\Omega},t) = \psi^{\dagger,g}_{\text{out}}(\vec{r},\vec{\Omega},t) \qquad \forall \vec{r} \in \Gamma^+

where

.. math:: \Gamma^+ = \big\{ \vec{r} \in \Gamma  \text{ such that } \vec{\Omega}\cdot\vec{n}(\vec{r}) > 0 \big\} \,.

| Adjoint final conditions are supplied in time:

  .. math:: \psi^{\dagger,g}(\vec{r},\vec{\Omega},t=T) = h^g_T(\vec{r},\vec{\Omega},g) \qquad \forall \vec{r}\in \mathcal{D},\ \forall g \in [1,G], \ \forall\vec{\Omega}\in \mathcal{S}^2

| Multigroup :math:`S_n` codes can be used to perform adjoint
  calculations. One only needs to adjust the calculation as follows:

#. Transpose the multigroup transfer cross sections.

#. Interpret the :math:`S_n` flux solution in direction
   :math:`\vec{\Omega}` as the adjoint flux in direction
   :math:`-\vec{\Omega}`.

#. Interpret the :math:`S_n` source in direction :math:`\vec{\Omega}`
   as the adjoint source evaluated in direction :math:`-\vec{\Omega}`.
   The user is responsible for doing this for direction-dependent adjoint
   data. See :doc:`../userguide/adjoint_response`.

| Finally, it is important for the user to recognize that because the
  multigroup inner product is the dot product, the adjoint multigroup
  source for group :math:`g` represents the analytic adjoint flux
  averaged over group :math:`g` rather than integrated over group
  :math:`g`. As a consequence, the multigroup adjoint flux for group
  :math:`g` represents analytic adjoint flux averaged over group
  :math:`g` rather than integrated over group :math:`g`.
| The adjoint flux is useful for computing:

-  quantities of interest,

-  first-order sensitivity in quantities of interest (see
   :ref:`theory_xs_sensitivity`),

-  an importance map.

Theory: adjoint response identity
---------------------------------

The continuous formulation explains why an adjoint solution can be used to
compute a detector response. For clarity, consider a steady-state problem
with vacuum forward and adjoint boundary conditions. Define the inner product

.. math::

   (f,h)=\sum_g\int_{\mathcal{D}}d^3r
   \int_{\mathcal{S}^2}d\Omega\,
   f^g(\vec{r},\vec{\Omega})h^g(\vec{r},\vec{\Omega}).

Let :math:`L` be the forward transport operator, including collision and
scattering, and :math:`L^\dagger` its adjoint. Integration by parts reverses
the streaming direction; the vacuum boundary conditions eliminate the
boundary term. Transposing the energy-transfer terms then gives
:math:`(L\Psi,\Psi^\dagger)=(\Psi,L^\dagger\Psi^\dagger)`. With
:math:`L\Psi=Q_{\mathrm{ext}}` and
:math:`L^\dagger\Psi^\dagger=Q^\dagger_{\mathrm{ext}}`, this yields

.. math::

   (\Psi,Q^\dagger_{\mathrm{ext}})
   =(\Psi^\dagger,Q_{\mathrm{ext}}).

For a detector reaction rate, choose
:math:`Q^{\dagger,g}_{\mathrm{ext}}=\sigma^g_{\mathrm{det}}`. The same
response can then be evaluated using either solution:

.. math::

   R=(\Psi,\sigma_{\mathrm{det}})
    =(\Psi^\dagger,Q_{\mathrm{ext}}).

These equations use continuous solid-angle integrals. In the discrete
formulation, use quadrature-weighted sums and the corresponding discrete
flux and source normalization defined above. Nonzero boundary data and
time-dependent problems introduce additional boundary and initial/final
terms in the response identity.

Discrete implementation
-----------------------

OpenSn supports adjoint calculations only for Cartesian geometries with the
standard angular operators (``operator_method='standard'``). Cylindrical and
spherical coordinate systems contain angular-redistribution terms whose
discrete transpose requires a dedicated curvilinear adjoint sweep. Galerkin
operators are excluded for the reason given at the end of this section.

OpenSn does not sweep in reversed directions. In adjoint mode it transposes
the energy-transfer and fission cross sections and solves the resulting
problem with the forward sweeps. The computed angular flux for direction
:math:`\vec{\Omega}_n` is then the adjoint angular flux for
:math:`-\vec{\Omega}_n`. Because
:math:`Y_{\ell m}(-\vec{\Omega})=(-1)^\ell Y_{\ell m}(\vec{\Omega})`, each
computed flux moment of degree :math:`\ell` carries a factor
:math:`(-1)^\ell`. After the solve, the steady-state, power-iteration, and
nonlinear k-eigenvalue solvers reorient the solution: each flux moment of
degree :math:`\ell` is multiplied by :math:`(-1)^\ell` (moments of odd degree
change sign) and each stored angular flux is exchanged with that of the
opposite direction. Afterward, the stored adjoint angular flux at index
:math:`n` is :math:`\Psi^\dagger(\vec{\Omega}_n)`, and forward and adjoint
quantities with the same direction index refer to the same direction. Energy
groups are not reordered; the adjoint flux of group :math:`g` remains at group
index :math:`g`.

Quadrature sets for lower spatial dimensions store one representative per
direction class, so the opposite direction is taken within that class:
:math:`(\Omega_x, \Omega_y, -\Omega_z)` for 1D slab quadratures and
:math:`(-\Omega_x, -\Omega_y, \Omega_z)` for 2D quadratures, which hold only
:math:`\Omega_z \geq 0`. The factor :math:`(-1)^\ell` still applies to the
moments these quadratures retain: 1D slab quadratures keep only :math:`m=0`,
for which :math:`P_\ell(-\mu)=(-1)^\ell P_\ell(\mu)`, and 2D quadratures keep
only moments with :math:`\ell+m` even, for which the factor :math:`(-1)^m`
produced by :math:`(-\Omega_x, -\Omega_y, \Omega_z)` equals
:math:`(-1)^\ell`.

The across-groupset (AGS) iteration visits groupsets in ascending index order
by default in both modes. Setting ``ags_groupset_order="auto"`` selects ascending
order in forward mode and descending order in adjoint mode. Within a groupset,
all groups are solved together. Between groupsets, transposition reverses each
transfer. For example, if the only transfer between groupsets is downscatter,
an adjoint sweep through the groupsets in descending order can resolve the
coupling in one pass. The order affects convergence but preserves the solution.
See :doc:`../userguide/iterative_methods`.

A moment source :math:`Q` enters the discrete equations for each direction as
:math:`Q/W`, where :math:`W=\sum_n w_n` is the quadrature weight sum. Responses
expressed through angular fluxes therefore carry a factor :math:`W`, for example
:math:`R = W\sum_n w_n \int \Psi^\dagger_n\, q_n\, dV`, while responses
expressed through flux moments, such as :math:`\int \phi^\dagger Q\, dV`, do
not. OpenSn quadratures are normalized so that :math:`W=1`; the response
evaluator and the cross-section sensitivity postprocessor nevertheless apply
the factor so that they remain correct for any normalization.

For the supported configurations, the transposed-cross-section sweep is the
exact transpose of the discretized operator, and forward and adjoint responses
agree to solver tolerance. With respect to the quadrature inner product, the
exact discrete adjoint of the scattering operator
:math:`\mathrm{M2D}\,\Sigma\,\mathrm{D2M}` is
:math:`\mathrm{diag}(w)^{-1}(\mathrm{M2D}\,\Sigma\,\mathrm{D2M})^T\mathrm{diag}(w)`.
For the standard operators this equals
:math:`\mathrm{M2D}\,\Sigma^T\,\mathrm{D2M}`, which is what transposing the
cross sections produces. For Galerkin operators the two agree only when
:math:`G=W\,\mathrm{M2D}^T\mathrm{diag}(w)\,\mathrm{M2D}` commutes with
:math:`\Sigma`. That does not hold in general for anisotropic scattering with
multidimensional Galerkin sets, so OpenSn rejects Galerkin quadratures in
adjoint mode.

.. _theory_xs_sensitivity:

First-order cross-section sensitivities
---------------------------------------

The sensitivity of a response :math:`R` to a cross-section coefficient
:math:`x` is the derivative :math:`\partial R/\partial x`. The coefficient is a
total cross section :math:`\sigma_t^g`, a scattering transfer moment
:math:`\sigma_{s,\ell}^{g'\to g}`, or a fission production coefficient
:math:`\nu\sigma_{f,g'}`, in a selected set of cells. A finite-difference
estimate needs at least one additional forward solve for every coefficient and
every set of cells (two for a central difference), and the difference of two
nearly equal responses carries the iteration error of both solves. With the
forward and the adjoint solutions, each derivative is instead an inner product
of the two solutions, so for one response, one forward and one adjoint solve
give the sensitivities to all coefficients in all regions
:cite:p:`stacey2007nuclear`. OpenSn evaluates
these inner products with
:py:class:`pyopensn.post.CrossSectionSensitivityPostprocessor`; see
:ref:`userguide_xs_sensitivity` for its use.

Fixed-source problems
^^^^^^^^^^^^^^^^^^^^^

Write the forward problem as :math:`A\Psi=Q_{\mathrm{ext}}`, where

.. math::

   A = \vec{\Omega}\cdot\vec{\nabla} + \sigma_t - S - F

contains streaming, collision, scattering :math:`S`, and fission production
:math:`F`, and let :math:`A^\dagger\Psi^\dagger=Q^\dagger_{\mathrm{ext}}` be
the adjoint problem for the response :math:`R=(\Psi,Q^\dagger_{\mathrm{ext}})`
(see `Theory: adjoint response identity`_). Assume that the sources
:math:`Q_{\mathrm{ext}}`, the boundary data, and the response function
:math:`Q^\dagger_{\mathrm{ext}}` do not depend on :math:`x`. Differentiating
the forward problem gives
:math:`A\,\partial\Psi/\partial x=-(\partial A/\partial x)\Psi`, so

.. math::

   \frac{\partial R}{\partial x}
   =\Big(\frac{\partial\Psi}{\partial x},A^\dagger\Psi^\dagger\Big)
   =\Big(A\frac{\partial\Psi}{\partial x},\Psi^\dagger\Big)
   =-\Big(\Psi^\dagger,\frac{\partial A}{\partial x}\Psi\Big).

The derivative of the flux does not appear, so no additional solve is needed
for each coefficient. Each coefficient enters :math:`A` linearly, so
:math:`\partial A/\partial x` is the term of :math:`A` that contains :math:`x`,
with :math:`x` set to one in the selected cells and to zero elsewhere:

- :math:`\partial A/\partial\sigma_t^g` is the identity on the angular flux
  of group :math:`g`, in every direction, in the selected cells, and zero on
  the other groups and in the other cells. The sensitivity is
  :math:`-(\Psi^{\dagger,g},\Psi^g)` over the selected cells, negative when
  both solutions are positive.
- :math:`\partial A/\partial\sigma_{s,\ell}^{g'\to g}` is minus the scattering
  of moments of degree :math:`\ell` from group :math:`g'` into group :math:`g`.
  The sensitivity is the adjoint-weighted scattering source, with a plus sign.
- :math:`\partial A/\partial\nu\sigma_{f,g'}` is minus the part of the fission
  production operator that acts on group :math:`g'` (column :math:`g'` of
  :math:`F`), divided by :math:`\nu\sigma_{f,g'}`, because the fission
  spectra and the delayed-neutron fraction are held fixed. The sensitivity is
  the adjoint-weighted fission source from group :math:`g'`, divided by
  :math:`\nu\sigma_{f,g'}`, with a plus sign.

The total cross section, the scattering moments, and the production
coefficients are treated as independent coefficients: a change of
:math:`\sigma_{s,0}^{g\to g'}` alone leaves :math:`\sigma_t^g` unchanged. A
change of a reaction cross section that also changes the total cross section,
such as a change :math:`\delta` of :math:`\sigma_{s,0}^{g\to g'}` with
:math:`\sigma_t^g` increased by the same :math:`\delta`, changes the response
by :math:`(\partial R/\partial\sigma_t^g+\partial R/\partial\sigma_{s,0}^{g\to g'})\,\delta`
to first order.

If the response function depends on the perturbed coefficient, for example a
reaction rate of the same cross section, the derivative has the additional
direct term :math:`(\Psi,\partial Q^\dagger_{\mathrm{ext}}/\partial x)`. The
postprocessor computes only the adjoint term above.

k-eigenvalue problems
^^^^^^^^^^^^^^^^^^^^^

Write the forward eigenvalue problem as :math:`L\Psi=k^{-1}F\Psi` with
:math:`L=\vec{\Omega}\cdot\vec{\nabla}+\sigma_t-S`, and the adjoint problem as
:math:`L^\dagger\Psi^\dagger=k^{-1}F^\dagger\Psi^\dagger` with the same
:math:`k`. Differentiating the forward problem with respect to :math:`x` and
taking the inner product with :math:`\Psi^\dagger` removes the terms in
:math:`\partial\Psi/\partial x`, because
:math:`(L^\dagger-k^{-1}F^\dagger)\Psi^\dagger=0`. The remaining terms give

.. math::

   \frac{\partial k}{\partial x}
   =\frac{k\,\big(\Psi^\dagger,\frac{\partial F}{\partial x}\Psi\big)
          -k^2\,\big(\Psi^\dagger,\frac{\partial L}{\partial x}\Psi\big)}
         {\big(\Psi^\dagger,F\Psi\big)}.

The numerators are the fixed-source sensitivities above:
:math:`-(\Psi^\dagger,\partial L/\partial x\,\Psi)` for total and scattering
coefficients, and :math:`(\Psi^\dagger,\partial F/\partial x\,\Psi)` for
production coefficients. ``ApplyKEigenvalueScaling(k)`` therefore multiplies
the total and scattering sensitivities by :math:`k^2/(\Psi^\dagger,F\Psi)` and
the production sensitivities by :math:`k/(\Psi^\dagger,F\Psi)`. The ratio does
not depend on the normalization of :math:`\Psi` or :math:`\Psi^\dagger`. The
result is :math:`\partial k/\partial x`, or :math:`x\,\partial k/\partial x`
with ``relative=True``. The usual relative sensitivity coefficient
:math:`(x/k)\,\partial k/\partial x` is the relative result divided by
:math:`k`. When the selected cells contain materials with different values of
:math:`x`, the relative result weights each cell by its own value; see the end
of the next section.

Discrete form
^^^^^^^^^^^^^

OpenSn applies these formulas to the discrete equations, not to the continuous
ones. Because the adjoint sweep is the exact transpose of the discrete operator
(see `Discrete implementation`_), the result is the derivative of the discrete
response or eigenvalue, to the tolerance of the two solves, and not an
approximation of the continuous derivative. The inner product is the one
in which the discrete adjoint identity holds:

.. math::

   (f,h)_h = W\sum_{n}w_n\sum_g\sum_{\mathrm{cells}}\sum_{i,j}
   f^g_{n,i}\,M_{ij}\,h^g_{n,j},

with the quadrature weights :math:`w_n`, their sum :math:`W`, and the cell mass
matrix :math:`M_{ij}=\int b_ib_j\,dV` of the finite-element basis functions
:math:`b_i`. The collision, scattering, and fission terms enter the discrete
equations through this mass matrix.

For the total cross section, :math:`\partial A/\partial\sigma_t^g` acts on
each direction separately, so the sensitivity is a sum over all directions of
:math:`\Psi^\dagger_n\Psi_n` and needs the forward and adjoint angular fluxes
(``save_angular_flux=True`` in both solves). The scattering and fission
sources are computed from flux moments: a moment source of degree :math:`\ell`
enters direction :math:`n` as
:math:`\sum_m \frac{2\ell+1}{W}Y_{\ell,m}(\vec{\Omega}_n)\,Q_{\ell,m}`, where
:math:`m` runs over the orders of degree :math:`\ell` that the quadrature
retains, and the fission source is the case :math:`\ell=0`. Its inner product
with :math:`\Psi^\dagger` therefore contains
:math:`\sum_n w_nY_{\ell,m}(\vec{\Omega}_n)\Psi^\dagger_n=\phi^\dagger_{\ell,m}`,
and the factors :math:`W` cancel:

.. math::

   \frac{\partial R}{\partial\sigma_{s,\ell}^{g'\to g}}
   =(2\ell+1)\sum_m\sum_{\mathrm{cells}}\sum_{i,j}
   \phi^{\dagger,g}_{\ell,m,i}\,M_{ij}\,\phi^{g'}_{\ell,m,j},
   \qquad
   \frac{\partial R}{\partial\nu\sigma_{f,g'}}
   =\sum_{\mathrm{cells}}\frac{1}{\nu\sigma_{f,g'}}\sum_g\sum_{i,j}
   F_{gg'}\,\phi^{\dagger,g}_{0,i}\,M_{ij}\,\phi^{g'}_{0,j},

where :math:`m` runs over the retained orders of degree :math:`\ell`,
:math:`\phi_0` is the moment of degree zero, and :math:`F_{gg'}` is the fission
production matrix the solvers apply. The coefficient :math:`\nu\sigma_{f,g'}`
and the matrix :math:`F_{gg'}` are those of the material of each cell, so the
division is done cell by cell. These sensitivities need only the flux moments.
The denominator :math:`(\Psi^\dagger,F\Psi)` of the eigenvalue formula reduces
in the same way
to :math:`\sum_{g,g'}\sum_{\mathrm{cells}}\sum_{i,j}
F_{gg'}\,\phi^{\dagger,g}_{0,i}\,M_{ij}\,\phi^{g'}_{0,j}`. The formulas for each
type, including the treatment of delayed neutrons and of materials with
:math:`\nu\sigma_{f,g'}=0`, are listed in :ref:`userguide_xs_sensitivity`.

In the sensitivities, the sums over cells run over the selected cells; the
denominator of the eigenvalue formula sums over all cells. The result is the
derivative with respect to the coefficient in those cells, with the coefficient
in the other cells held fixed. If the selected cells contain materials with
different values :math:`x_c` of the coefficient, the absolute result is the
derivative for the same additive change :math:`\delta` of every :math:`x_c`.
The relative result multiplies the contribution of each cell by its own
:math:`x_c` before the sum,

.. math::

   \sum_{c}x_c\,\frac{\partial R}{\partial x_c},

which is the derivative of :math:`R` with respect to :math:`\epsilon` for the
same fractional change :math:`x_c\to(1+\epsilon)\,x_c` of every :math:`x_c`.
It equals :math:`x\,\partial R/\partial x` only when all selected cells have
the same value :math:`x`. The sensitivities of disjoint sets of cells that
cover the domain add up, for absolute results, to the sensitivity to the same
additive change of the coefficient in every cell, and for relative results to
the sensitivity to the same fractional change of the coefficient in every
cell.

The sensitivity gives the first-order change of the response,
:math:`R(x+\delta x)\approx R(x)+(\partial R/\partial x)\,\delta x`. The
neglected terms are of second order in :math:`\delta x`.

References
----------

.. bibliography::
   :style: unsrtalpha
   :filter: False

   stacey2007nuclear
