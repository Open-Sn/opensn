Device assembly of sweep sources
================================

A ``DiscreteOrdinatesProblem`` with ``use_gpus=True`` assembles supported
sources on the device. The same assembler serves ordinary and fused AAH
and CBC sweeps.

Scope
-----

CUDA, HIP and SYCL use the same source assembler. The kernel supports
steady within- and across-groupset scattering, including suppression of
same-group scattering, and prompt and equilibrium delayed fission.
It accepts explicit source moments and numeric point and volumetric sources.
Numeric source objects are projected on the host at the current problem time.

The problem adds the first-collision source to the fixed source moments during
setup. For supported device sweeps, the device uses all these moments and
iterates on the collided flux.

The host assembles sources for user source and moment callbacks. Sweeps can
also accept prescribed source moments from the host. Angular reconstruction
uses host assembly when the caller needs source moments on the host. Boundary
handling and the steady-state requirement follow the sweep configuration.

Data flow and ownership
-----------------------

The source kernel writes the active groupset in the problem's sweep source
mirror. The transfer rows are packed once per cross-section revision with
their source groups in increasing order. Setup splits each row into the
entries that come from other groupsets, the entries that come from the
groupset of the row, and the same-group entry. The kernels read each part in
one loop without a test per entry, and skip the same-group entry when
same-group scattering is suppressed. The sorted order changes the order of
the sum, so results can differ from the host source by round-off.

The source uses a row kernel or a tiled kernel. The tiled kernel shares
flux reads over nodes of one material when the index range and shared memory
permit it. The tile size is limited by block size and available shared
memory. It rounds down to a wave multiple when at least one wave fits, or
to a power of two below one wave. If fewer than two nodes fit or the
request has no flux columns to share, the source uses the row kernel.
With explicit fixed moments, the kernel starts with
the nodal fixed value. For numeric point and volumetric objects, it adds their
projected sum after scattering and fission. It uses host assembly if the projected sum is
nonfinite. Floating-point contraction and grouping of the projected fixed
terms can change rounding. With cancellation, the relevant round-off scale
is machine epsilon times the sum of the magnitudes of the contributing
scattering, fission and fixed terms.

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
when the device does not hold them already (see below). The caller passes
the result of source assembly directly to the immediately following sweep.
Device assembly uploads existing host source moments only when the active
groupset has a nonzero base.

The device keeps a copy of the whole flux iterate ``phi_old`` with a content
token for each groupset block. Each call that can write a block of a
``GroupsetBlockedVector`` first gives the block a new token from one counter
of the process, and ``CopyBlockFrom`` copies the token with the values. A
redirected block has no token. The source sends a block only when the host
token differs from the device token. After each device sweep, the device copy
of the swept groupset takes the swept flux with a device-to-device copy and
the token of the host ``phi_new`` block. Classic Richardson then copies
``phi_new`` to ``phi_old`` with ``CopyBlockFrom``, so the next source sends
no flux. Krylov methods redirect ``phi_old`` to the Krylov vector, so their
source still sends the block. Builds without ``NDEBUG`` compare the device
copy with the host block when they skip a send. Explicit source moments have
a revision that each write gives a new value, and the device keeps the last
block it received. Projected point and volumetric sources are compared with
the last values sent. Each is sent only when it changed.

The source kernels run on the null stream and the host does not wait for
them. After its last kernel, the source records an event on the null stream.
Each sweep stream waits for that event before its first launch after the
source: each AAH angle set stream, each fused AAH lane stream and each CBC
angle set stream. So each source evaluation has one event record and one
stream wait per sweep stream that launches, and no host wait. A wait does
not block the host. ``cudaStreamWaitEvent`` makes all later work on the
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
represented groups. If delayed production is enabled, each row includes
the yield-weighted equilibrium delayed spectrum times delayed nu-fission.
In adjoint mode the assembler transposes the prompt and delayed terms.
Setup tests whether ``F[g][g'] = a[g] b[g']`` within a relative tolerance of
``16 u`` for each entry, with ``u = 2^-53``, and with exact zeros where ``F``
is zero. Data with ``F = chi nu_sigma_f^T`` give at most three roundings per
entry (product, scale and the prompt plus delayed sum), and the factor adds
two, so a rank-one matrix passes; the bound is derived in
``ProductionFactorTolerance``. The transpose of a rank-one matrix is also
rank one, so the test applies in adjoint mode too. A factored material stores
``2 G`` values and gets the fission source of a node in ``O(G)`` operations:
one weighted sum ``b . phi``, then ``a[g]`` times the sum. Delayed production
with the same spectrum as prompt production preserves rank one. With other
spectra, the represented production matrix can still have rank one. The factor
test selects the stored representation. The dense representation uses eight
bytes per represented group pair. Precursor terms
do not use these tables. The tables are refreshed after an XS revision or a
change in the mode or delayed-production option.

Power iteration assembles the P0 fission source once per outer iteration,
scales it by the current inverse eigenvalue, and reuses it in every sweep
that accepts a base in that iteration. It also publishes the compact result
to host Q for acceleration and other host observers. If an acceleration
pre-hook changes host Q, the active iteration uses the generic host-base
upload. Each nonlinear residual uses the same input iterate for every
groupset and scales only the fission term by the inverse eigenvalue. The
eigenvalue update uses the flux already returned to the host.

Every rank completes device source preparation through the same collective
error check before sweep communication, including ranks with empty local
layouts and ranks using host fallback. Host and device scattering and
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

Device source assembly and local sweep preparation share one collective
error check before sweep communication. The source kernel clears the active
outflow slice in the same launch and stream completion as source assembly.
When this launch also covers every energy group it zeroes the device flux
destination, so the sweep needs no upload of the host zero vector. The
host still receives the finished flux. Partial groupsets retain their
destination uploads to preserve inactive flux values.
A sweep with host-assembled or already supplied source moments completes
its clear on the preparation stream before entering the collective. If preparation
fails after a rank may have started clearing, the affected groups on
that rank are incomplete until a subsequent sweep of those groups
finishes. The other groups retain their latest device values. Bank publication
raises while any group is incomplete. A collective host consumer agrees
the publication error across all ranks.

For ``B`` stored faces, ``G`` groups and ``g`` active groups, the clear
writes ``8*B*g`` bytes per nondeterministic sweep. When a partial sweep
follows host ownership, an upload of ``8*B*G`` bytes preserves the inactive
groups. A sweep over the full bank can start from device zeroes. The first
host read of new device tallies transfers ``8*B*G`` bytes back. Repeated sweeps between
host observations have no further outflow copies. These are logical copy
sizes. An empty bank skips the clear and outflow copies.
