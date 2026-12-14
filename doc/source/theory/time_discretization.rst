Time Discretization
===================

This section describes how OpenSn discretizes the time-dependent transport
equation with delayed-neutron precursors,

.. math::

   \frac{1}{v^g}\frac{\partial \psi^g}{\partial t}
   + \vec{\Omega}\cdot\vec{\nabla}\psi^g + \sigma_t^g \psi^g
   = \sum_{g'} M \Sigma^{g'\to g} \Phi^{g'} + M F_p \Phi
   + \sum_j \chi_{d,j}^g \lambda_j C_j + Q^g(t),

.. math::

   \frac{dC_j}{dt} = \gamma_j \sum_{g} \nu_d\sigma_f^{g} \phi_{0,0}^{g}
   - \lambda_j C_j ,

where :math:`F_p` is the prompt fission operator, :math:`\gamma_j` the
fractional yield of precursor family :math:`j` (relative to the delayed
production :math:`\nu_d\sigma_f`), :math:`\lambda_j` its decay constant, and
:math:`\chi_{d,j}` its emission spectrum. The spectra carry the discrete
normalization of the moment-to-discrete operator described in
:doc:`discretization`.

Theta scheme
------------

A step from :math:`t^n` to :math:`t^{n+1} = t^n + \Delta t` uses the theta
scheme, :math:`0 < \theta \le 1` (backward Euler for :math:`\theta = 1`,
Crank-Nicolson for :math:`\theta = 1/2`), written in intermediate form. The
solver computes the state at :math:`t^{n+\theta} = t^n + \theta\Delta t` from

.. math::

   \frac{\psi^{n+\theta} - \psi^n}{v\,\theta\Delta t}
   + \vec{\Omega}\cdot\vec{\nabla}\psi^{n+\theta} + \sigma_t\psi^{n+\theta}
   = S\bigl(\psi^{n+\theta}\bigr) + Q\bigl(t^{n+\theta}\bigr),

where :math:`S` collects scattering, prompt fission, and the delayed source,
and then extrapolates

.. math::

   \psi^{n+1} = \frac{\psi^{n+\theta} - (1-\theta)\psi^n}{\theta},

and likewise for the flux moments. This is equivalent to the standard theta
method: :math:`(\psi^{n+1}-\psi^n)/(v\Delta t)` equals the right-hand side
evaluated at :math:`\theta\psi^{n+1} + (1-\theta)\psi^n`. In the sweep, the
time term adds :math:`1/(v\theta\Delta t)` to the total cross section and
:math:`\psi^n/(v\theta\Delta t)` to the source.

Volumetric and point sources, and time-dependent boundary conditions, are
evaluated at :math:`t^{n+\theta}`: at the end of the step for backward Euler
and at the midpoint for Crank-Nicolson. A source or boundary with an on/off
window is active for a step when :math:`t^{n+\theta}` lies in the closed window,
up to a tolerance of :math:`10^{-12}` times the larger magnitude of the
evaluation time and the finite window bound. There is no minimum absolute
tolerance, so this comparison also applies to short pulses near time zero.
Consequently, accumulation from a negative time origin that leaves a small
negative value at an intended zero endpoint is treated as outside a window
starting at zero; there is no absolute tolerance to absorb that cancellation.

All terms that depend on the flux being solved for, including prompt fission
and the implicit part of the delayed source, are treated implicitly within the
step.

The within-group and two-grid diffusion synthetic acceleration operators
(WGDSA, TGDSA) are built for the same operator: the time absorption
:math:`\tau_g = 1/(v_g\theta\Delta t)` is added to the removal cross section
and to the transport cross section in the diffusion coefficient,
:math:`D_g = 1/\bigl(3(\sigma_{tr,g} + \tau_g)\bigr)`, and the two-grid energy
spectrum is computed with :math:`\sigma_{t,g} + \tau_g`. The operators are
rebuilt when :math:`\Delta t` or :math:`\theta` changes.

Delayed-neutron precursors
--------------------------

Precursor concentrations are stored at the same spatial nodes as the scalar
flux. Applying the theta scheme to the precursor equation gives

.. math::

   C_j^{n+\theta} = \frac{C_j^n + \theta\Delta t\,\gamma_j F_d\phi^{n+\theta}}
   {1 + \theta\Delta t\,\lambda_j},
   \qquad F_d\phi = \sum_g \nu_d\sigma_f^g\phi_{0,0}^g ,

which is substituted into the delayed source of the transport step. The
delayed source then consists of an implicit part proportional to
:math:`\phi^{n+\theta}`, and the decay of the inventory from the previous step,
:math:`\chi_{d,j}\lambda_j C_j^n/(1+\theta\Delta t\lambda_j)`. After the
transport solve, the precursors are updated with the same
:math:`\phi^{n+\theta}` and extrapolated to :math:`t^{n+1}` like the flux.

A steady-state source solve with precursors stores the equilibrium concentrations
:math:`C_j = \gamma_j F_d\phi/\lambda_j`. A transient started from this converged
state remains stationary when the material, sources, and boundaries are unchanged.
The k-eigenvalue solver instead stores
:math:`C_j = \gamma_j F_d\phi/(k_\mathrm{eff}\lambda_j)`, consistent with its
fission source scaled by :math:`1/k_\mathrm{eff}`. The physical transient removes
that scaling, so a noncritical eigenstate generally grows or decays even when
the inputs are unchanged. The stationary guarantee applies to an equilibrated
critical eigenstate (:math:`k_\mathrm{eff}=1`). Replacing the fissionable cross
sections by ones with :math:`\nu_p` and :math:`\nu_d` divided by
:math:`k_\mathrm{eff}` makes the eigenstate critical, and the stored precursors
are then exactly at equilibrium for them.
With ``use_precursors=False`` the model is prompt only: delayed
neutrons are omitted from steady-state, k-eigenvalue, and transient solves,
which lowers :math:`k_\text{eff}` by approximately the delayed fraction.

Particle balance
----------------

With the rates evaluated at the intermediate state, the scheme satisfies the
discrete balance

.. math::

   \frac{N^{n+1} - N^n}{\Delta t} = P\bigl(t^{n+\theta}\bigr)
   + I\bigl(t^{n+\theta}\bigr) - A\bigl(t^{n+\theta}\bigr)
   - L\bigl(t^{n+\theta}\bigr),

where :math:`N = \sum_g \int \phi_{0,0}^g/v^g\,dV` is the particle inventory
and :math:`P`, :math:`I`, :math:`A`, and :math:`L` are the production
(including fission and precursor decay), boundary inflow, absorption, and
leakage rates. The transient balance table reports these rates at
:math:`t^{n+\theta}`, and its inventory residual measures how well this
statement holds for the last step; it is at the level of the iterative
tolerances for any :math:`\theta`.

BDF2
----

With ``time_scheme="bdf2"`` the transient solver uses the second-order backward
differentiation formula with variable steps. For the step
:math:`\Delta t = \Delta t_n` that follows a step :math:`\Delta t_{n-1}`, with
the step ratio :math:`\omega = \Delta t_n/\Delta t_{n-1}`, the formula

.. math::

   \frac{1}{v\Delta t}\left[\frac{1+2\omega}{1+\omega}\psi^{n+1}
   - (1+\omega)\psi^n + \frac{\omega^2}{1+\omega}\psi^{n-1}\right]
   + \vec{\Omega}\cdot\vec{\nabla}\psi^{n+1} + \sigma_t\psi^{n+1}
   = S\bigl(\psi^{n+1}\bigr) + Q\bigl(t^{n+1}\bigr)

is solved as a backward-Euler step of size :math:`\theta_n\Delta t` from a
starting state :math:`\hat\psi`,

.. math::

   \frac{\psi^{n+1} - \hat\psi}{v\,\theta_n\Delta t}
   + \vec{\Omega}\cdot\vec{\nabla}\psi^{n+1} + \sigma_t\psi^{n+1}
   = S\bigl(\psi^{n+1}\bigr) + Q\bigl(t^{n+1}\bigr),

.. math::

   \theta_n = \frac{1+\omega}{1+2\omega}, \qquad
   w = \frac{\omega^2}{1+2\omega}, \qquad
   \hat\psi = (1+w)\,\psi^n - w\,\psi^{n-1} .

For constant steps, :math:`\theta_n = 2/3` and
:math:`\hat\psi = (4\psi^n - \psi^{n-1})/3`. The sweep adds
:math:`1/(v\theta_n\Delta t)` to the total cross section and
:math:`\hat\psi/(v\theta_n\Delta t)` to the source, and the WGDSA and TGDSA
operators use the time absorption :math:`\tau_g = 1/(v_g\theta_n\Delta t)`.
The solution is :math:`\psi^{n+1}` itself, with no extrapolation. Sources and
boundary conditions are evaluated at :math:`t^{n+1}`.

The precursors use the same formula,

.. math::

   C_j^{n+1} = \frac{\hat C_j + \theta_n\Delta t\,\gamma_j F_d\phi^{n+1}}
   {1 + \theta_n\Delta t\,\lambda_j}, \qquad
   \hat C_j = (1+w)\,C_j^n - w\,C_j^{n-1},

and the delayed source of the step is its implicit part proportional to
:math:`\phi^{n+1}` plus
:math:`\chi_{d,j}\lambda_j \hat C_j/(1+\theta_n\Delta t\lambda_j)`.

A fresh solve has no previous level. Its first step uses :math:`\omega = 0`,
which gives backward Euler. A restart with compatible BDF2 history uses both
saved levels on the first resumed step. Without that history, the first
resumed step uses backward Euler.

For a smooth solution, the :math:`O(\Delta t^2)` local error of one
backward-Euler startup step preserves second-order accuracy. A jump in a
source or material coefficient can make the time derivative discontinuous.
Using a level from before the jump in the first BDF2 step after it can
reduce the observed order to one, even when a step ends exactly at the jump.
To start a new history there, initialize a fresh solver on the current
problem with ``initial_state="existing"`` and no ``read_restart_path``.

When using BDF2 history, OpenSn enforces the zero-stability bound
:math:`\omega < 1 + \sqrt{2}`.
:py:meth:`~pyopensn.solver.TransientSolver.Advance` rejects a step at or above
this limit. :py:meth:`~pyopensn.solver.TransientSolver.Execute` limits the
step to twice the previous step without changing the nominal ``dt``.

BDF2 is L-stable and damps modes much faster than the time step.
Crank-Nicolson lacks this damping. For smooth solutions and constant steps,
the BDF2 error is about four times the Crank-Nicolson error. The leading
local errors per unit time are
:math:`\tfrac{1}{3}\Delta t^2\,\partial_t^3\psi` and
:math:`\tfrac{1}{12}\Delta t^2\,\partial_t^3\psi` in magnitude.

With the rates :math:`R = P + I - A - L` evaluated at :math:`t^{n+1}`, the
step satisfies
:math:`N^{n+1} - \hat N = \theta_n\Delta t\,R\bigl(t^{n+1}\bigr)` with
:math:`\hat N = (1+w)N^n - w N^{n-1}`, so

.. math::

   N^{n+1} - N^n = \theta_n\Delta t\,R\bigl(t^{n+1}\bigr)
   + w\bigl(N^n - N^{n-1}\bigr).

The transient balance table reports the rates at :math:`t^{n+1}` and this
predicted inventory change.

Initial state
-------------

A transient starts from the problem's current state. When the problem stores
the angular flux of a preceding solve, that angular flux is used as
:math:`\psi^0`, together with the converged boundary angular fluxes for
reflecting boundaries. Only when no angular flux is stored is :math:`\psi^0`
reconstructed from the scalar flux by sweeping with the source held fixed.
When an initial-condition restart includes :math:`k_\mathrm{eff}`, reconstruction
uses its eigenvalue-scaled fission source. The subsequent transient uses the
physical, unscaled fission source.

Without the original operator and sources, reconstruction is an approximation.
The rebuilt angular flux is rescaled independently at each node and group to
match the saved scalar flux. If a finite positive rescaling is unavailable, an
isotropic distribution with that scalar flux is used. This preserves the initial
particle inventory, but does not guarantee the original angular distribution or
higher moments. The rescaling does not update the reconstructed lagged or
reflecting boundary angular fluxes, so approximate reconstruction can also leave
interior and boundary angular fluxes inconsistent at the first transient step.
A significant scalar-flux correction is reported relative to the maximum
absolute saved scalar flux.
For the most faithful reconstruction, retain the original cross sections,
sources, and boundary conditions until the switch to time-dependent mode.
