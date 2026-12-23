Device assembly of sweep sources
================================

A ``DiscreteOrdinatesProblem`` with ``use_gpus=True`` assembles supported
sources on the device for steady and transient Cartesian sweeps. One assembler
serves unfused AAH, fused AAH, and CBC sweeps.

Scope
-----

CUDA, HIP and SYCL use the same source assembler. The kernels support
within- and across-groupset scattering, including suppression of same-group
scattering, and prompt fission. They also support equilibrium delayed
fission in steady problems and the theta-method precursor source in transient
problems, including BDF2 steps.
It accepts explicit source moments and numeric point and volumetric sources.
The host projects numeric source objects at the current problem time.

For a steady fixed-source problem supplied with an uncollided-flux file,
the first-collision source replaces external fixed sources. Supported
device sweeps use these moments and iterate on the collided flux.

The host assembles sources for user source and moment callbacks. Sweeps can
also accept prescribed source moments from the host. Angular reconstruction
uses host assembly when the caller needs source moments on the host.

Data flow and ownership
-----------------------

The source kernel writes the active groupset in the problem's sweep source
mirror. The assembler packs transfer rows when the cross sections, groupset ranges,
or adjoint mode change. Each row has separate ranges for other groupsets,
other groups in the same groupset, and the same group. Source group indices
increase within each range. The kernels loop over each requested range and
skip the same-group entry when the request suppresses same-group scattering.
The sorted order changes the order of the sum, so results can differ from the
host source by round-off.

The kernel adds explicit fixed moments before scattering and fission and
adds projected point and volumetric sources last. A nonfinite projected sum
uses host assembly. Floating-point contraction and grouping can change
rounding. Cancellation can increase the relative error.

The problem owns its device buffers and recreates the layout-dependent data
on runtime rebuilds. Transfer-matrix revisions trigger scattering uploads
after in-place cross-section updates, assignment or adjoint transpose
construction. The device sweep also refreshes its total cross sections before
communicating. Stable requests reuse packed rows for locally owned materials.
An across-groupset scattering request on a full-width groupset has no
outside inputs after range validation. It skips the scattering upload and
arithmetic when the request has no within-group scattering. The host
source scratch is initialized when a Krylov matrix action uses host
assembly. The device path uses that action's prescribed zero base without
resetting or scanning the host buffer. Numeric fixed-source projection
recomputes the current strengths into reusable storage.
Only the active groups of the P0 projection are uploaded for numeric sources.
The kernel indexes the flux and source moments through the problem's
flux-moment layout. For each request, it sends the groupset blocks of the
host flux iterate that the request reads and any needed fixed coefficients,
when the device copy is out of date. The immediately following sweep uses the
result of source assembly.
Device assembly uploads existing host source moments only when the active
groupset has a nonzero base.

The device can reuse a resident ``phi_old`` groupset block when its content
token matches. Writes update the token, and ``CopyBlockFrom`` copies it with
the values. After a sweep, the device retains the swept block with the
``phi_new`` token. Classic Richardson can reuse it through ``CopyBlockFrom``.
Krylov redirects ``phi_old`` to a Krylov vector, so redirected blocks have no
token and are reread. Builds without ``NDEBUG`` compare values on reuse.
Explicit source moments have a revision that each write gives a new value, and
the device keeps the last block it received. Projected point and volumetric
sources are compared with the last values sent. Each is sent only when it
changed.

The source kernels run on the null stream and the host does not wait for
them. The sweep preparation then clears the flux and the outflow tallies of
the groupset on the null stream and records an event there. Each sweep stream
waits for that event before its first launch of the sweep. These are the AAH
angle set streams, the fused AAH lane streams, and the CBCD worker lane
streams. Each sweep preparation records one event, for device-assembled and
host-assembled sources. Each active sweep stream adds one wait without blocking
the host. ``cudaStreamWaitEvent`` makes all later work on the
stream wait for the work captured by the event (CUDA Runtime API, stream
management), and ``hipStreamWaitEvent`` does the same on HIP. On SYCL, the
in-order sweep queue submits a barrier that depends on the event
(``sycl_ext_oneapi_enqueue_barrier``). The power-iteration fission base runs
on the null stream before the source kernels, so the event also covers it.
Host reads of the source moments are copies on the null stream, which run
after the source. Standard WGS requests restore their original
host source scratch state when the solve exits.

The assembler uses one production matrix ``F`` per locally used fissile
cross section, with destination rows and source columns restricted to the
represented groups. With delayed production active, each steady row
includes the yield-weighted equilibrium delayed spectrum times delayed
nu-fission. In a transient solve, the assembler multiplies each family's
emission spectrum by its fractional yield and by
:math:`\lambda_j \theta \Delta t / (1 + \lambda_j \theta \Delta t)`, where
:math:`\lambda_j` is the decay constant of family :math:`j`, :math:`\theta`
is the stage weight, and :math:`\Delta t` is the time step. A BDF2 step is
solved as a backward Euler step of a different size, so it uses
:math:`\theta = 1` and that size as :math:`\Delta t`. The assembler
transposes both production terms in adjoint mode.
Setup tests whether ``F[g][g'] = a[g] b[g']`` within a relative tolerance of
``16 u`` for each entry, with ``u = 2^-53``, and with exact zeros where ``F``
is zero. The bound in ``ProductionFactorTolerance`` applies to coefficient
reconstruction. The computed factors must pass the test even for rank-one
data. A ratio that
underflows during setup can cause dense storage. The dot product and the
subsequent scaling also round during source evaluation. The same factor test
applies to the transposed matrix in adjoint mode. A factored material stores
``2 G`` values and gets the fission source of a node in ``O(G)`` operations:
one weighted sum ``b . phi``, then ``a[g]`` times the sum. Delayed production
with the same spectrum as prompt production preserves rank one. With other
spectra, the represented production matrix can still have rank one. The factor
test selects the stored representation. The dense representation uses eight
bytes per represented group pair. The source from the previous precursor
inventory uses separate emission coefficients. It contributes to source
requests that include this inventory, such as the right-hand side of a
transient solve. OpenSn refreshes the production tables when the cross sections,
adjoint mode, delayed-production option, or product
:math:`\theta \Delta t` changes.

Power iteration assembles the P0 fission source once per outer iteration,
scales it by the current inverse eigenvalue, and reuses it in every sweep
that accepts a base in that iteration. It also publishes the compact result
to host Q for acceleration and other host observers. If an acceleration
pre-hook changes host Q, the active iteration uses the generic host-base
upload. Each nonlinear residual uses the same input iterate for every
groupset and scales only the fission term by the inverse eigenvalue. The
eigenvalue update uses the flux already returned to the host.

Host and device scattering and
fission restrict input and output groups to those represented by the
problem. For a truncated group system, balance counts scattering out of
the represented groups as effective absorption and only counts fission
production into the represented groups.

Device outflow observations
---------------------------

Each nondeterministic device sweep clears the active groups' face outflow
tallies on the device and preserves the other groups' latest values. This
applies to both device-assembled and host-assembled sources.

Balance, leakage and CMFD publish the completed tallies before reading them.
Deterministic sweeps leave outflow on the host. Their device mesh
omits the face tally pointers. After the scheduler finishes, the host
recomputes the active groups' tallies from angular flux in a fixed order.
Standalone C++ bank and cell-view accesses synchronize locally, including
through views acquired before the sweep. A read leaves both copies current. A
host write or a writable bank borrow makes the host copy authoritative.
Reacquire a raw bank borrow after a solver or lifecycle operation. A cell
view remains valid until its bank layout is replaced.

A runtime rebuild that retains the bank also retains its device tallies
and completion state. A new layout starts with zero tallies. Restart files
carry flux and angular state and leave outflow tallies to the sweep that
produces them. Device CBC retains unlagged reflecting angular flux on the
device after a sweep. A host reader requests the affected boundaries before it
reads those values. The host owns incoming source data and the lagged
reflecting data used by the next sweep. Spatial lagged faces follow the
ordinary delayed-exchange path.

Sweep completion
----------------

Unfused AAH starts ready angle sets on the host pool. Fused AAH services
batches on the calling thread across the configured GPU lanes. Both wait for
ordinary incoming data before launching the affected angle set. Stream
completion, including any copies, precedes MPI publication and reflection
readiness. Both use the same delayed exchange and copy boundary data and stored
angular flux needed by the host after the schedule completes. A CBC worker records a
completion event on its stream after each submission. The worker waits for
completion before it publishes outgoing angular flux or releases reflecting
dependencies. On HIP, the event uses a system-scope release.

Unfused and fused AAH share device face mappings across angle sets with
compatible sweep orderings. Each angle set keeps its own flux buffers.
Fused AAH checks that its two-warp or two-wavefront linear block fits the
compiled block limit.

Device CBC shares ordinary face metadata across compatible angle sets and
groupsets.
Each angle set keeps its own local face flux. During setup, device CBC checks
double-precision atomic addition, the block size, and the kernel-argument limits
reported by the backend. HIP reports no kernel-argument limit, so device CBC
uses 32768 bytes there, about the CUDA limit. Its variable-size kernel uses the
smallest compiled node cap that covers the rank's largest cell. The caps are 4,
8, and 10 nodes.

Sweep preparation
-----------------

Device source assembly and sweep preparation are local to each rank. They use no
MPI communication, so a sweep has no added reduction. An error raised on one
rank ends the run on every rank.

The preparation is the same for device-assembled, host-assembled, and already
supplied source moments. It uploads the source block when the device does not
have it, then clears the active outflow groups and the active device flux block
on the null stream. The flux needs no upload. Inactive flux blocks retain their
values and the host receives the finished active block. If preparation
fails after a rank may have started clearing, the affected groups on
that rank are incomplete until a subsequent sweep of those groups
finishes. The other groups retain their latest device values. Bank publication
raises while any group is incomplete.

For ``B`` stored faces, ``G`` groups and ``g`` active groups, the clear
writes ``8*B*g`` bytes per nondeterministic sweep. When a partial sweep
follows host ownership, an upload of ``8*B*G`` bytes preserves the inactive
groups. A sweep over the full bank can start from device zeroes. The first
host read of new device tallies transfers ``8*B*G`` bytes back. With device
ownership unchanged, repeated sweeps require no further outflow copies. These are logical copy
sizes. An empty bank skips the clear and outflow copies.
