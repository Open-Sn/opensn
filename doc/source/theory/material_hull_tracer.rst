.. _material-hull-tracer:

Material-Hull Segment Tracing
=============================

The optical depth of a straight path through the mesh is needed wherever a
quantity is ray traced. This chapter describes how the length of a segment in
each material is computed without visiting the cells along the segment, from the
faces between materials only. The implementation is in
``framework/mesh/raytrace``: ``MaterialHull``, ``HullSegmentTracer`` and its two
implementations.

Motivation
----------

The optical depth between two points is

.. math::

   \tau_g = \int_0^L \sigma_{t,g}\bigl(\mathbf{x}_0 + s\,\boldsymbol{\Omega}\bigr)\,ds
          = \sum_m \sigma_{t,g,m}\,\ell_m ,

where :math:`g` is the energy group, :math:`\mathbf{x}_0` the start point of the
segment, :math:`\boldsymbol{\Omega}` the unit vector along it, :math:`s` the
distance from :math:`\mathbf{x}_0` along it, :math:`L` its length,
:math:`\sigma_{t,g}` the macroscopic total cross section, in the inverse of the
length unit of the mesh coordinates (:math:`\sigma_{t,g,m}` in material
:math:`m`), so that the optical depth :math:`\tau_g` is dimensionless, and
:math:`\ell_m` the length of the segment in material :math:`m`. Cross
sections are constant in a material, so a face between two cells of the same
material does not change the integrand. Only the faces across which the material
changes matter, together with the faces on the domain boundary. A mesh can have
millions of cells and only a few material regions. When these regions are compact,
their surfaces stay fixed as the mesh is refined, and the refinement is about
uniform and shape-regular in three dimensions, the faces on these surfaces are
few: their number grows like the two-thirds power of the number of cells.
Refinement concentrated near the surfaces puts a larger share of the faces on
them. The
hull is not always small: materials that alternate from cell to cell, such as thin
layers each one cell thick, put a number of faces proportional to the number of
cells on the hull, and the tracer then has no advantage over a walk through the
cells.

The lengths :math:`\ell_m` do not depend on the energy group. They are computed
once per segment and combined with the cross sections of every group.

The material hull
-----------------

A material hull is built from a three-dimensional mesh; ``MaterialHull::Extract``
throws ``std::invalid_argument`` for a mesh of another dimension. It loops over the
faces of the mesh and keeps a face when

- its two cells have different block ids, or
- it is a domain-boundary face. Its far side is the *exterior*, a material of its
  own with a zero cross section.

A kept face with more than three vertices is turned into triangles in the same
way the piecewise-linear spatial discretization defines the surface of a cell:
it is split into one triangle per edge around the face centroid, which is the
average of the face vertices. The tracer therefore sees the faceted geometry of
the solver, including for non-planar faces, and each such hull triangle is a
side triangle of the discretization, identified by its cell, face and side.

A face with three vertices is planar, so splitting it would not change the
surface: it is kept as one triangle, with side 0. On a tetrahedral mesh this
gives a third of the triangles of the split, and no edges or vertices inside a
face for a segment to pass through. Two neighboring faces share their mesh
edges whether or not they are split, so the hull stays closed.

Each triangle stores its three vertices, the material on each side, the boundary
id of a boundary face, and the cell, face and side it comes from. The normal
:math:`(\mathbf{v}_1 - \mathbf{v}_0) \times (\mathbf{v}_2 - \mathbf{v}_0)` points
from the *back* material, that of the cell that wrote the triangle, to the
*front* material. Materials are indices into the sorted list of block ids; the
index after the last block id is the exterior.

A material region does not have to be convex, and nothing in the tracer assumes
it is: a segment may enter and leave the same region several times.

Parallel meshes
~~~~~~~~~~~~~~~

``Extract`` is collective. A face between two cells is written by the cell with
the lower global id, which is a local cell on exactly one rank; the block id of
the other cell is available there because ghost cells carry their block id. The
triangles of all ranks are gathered on every rank and sorted by (global cell id,
face, side). The hull is then the same on every rank and for every
partitioning, and a rank can trace any segment without communication.

The cost is the memory of one copy of the hull per rank.

Crossing a triangle
-------------------

``IntersectSegmentTriangle`` is the edge-function test of Woop, Benthin and Wald
("Watertight Ray/Triangle Intersection", Journal of Computer Graphics Techniques
2(1), 2013), in double precision. The triangle is sheared into a frame in which
the segment runs along one axis. With :math:`\mathbf{a}`, :math:`\mathbf{b}`,
:math:`\mathbf{c}` the sheared vertices relative to the start point, the edge
functions are

.. math::

   e_{ab} = a_x b_y - a_y b_x, \qquad
   e_{bc} = b_x c_y - b_y c_x, \qquad
   e_{ca} = c_x a_y - c_y a_x ,

and the line of the segment crosses the triangle when the three have the same
sign and their sum, twice the sheared area of the triangle, is not zero. The
position of the crossing along the segment is
:math:`(e_{bc} a_z + e_{ca} b_z + e_{ab} c_z) / (e_{ab} + e_{bc} + e_{ca})`, a
fraction of the segment length, and the segment crosses the triangle only when
this fraction lies in :math:`[0, 1]`: a triangle beyond either end point is not
crossed even though the signs agree. The common sign tells whether the segment
runs from the back side to the front side.

A segment that passes through an edge or a vertex of the hull must be counted by
the right triangles: once when it goes through a surface, and either twice or
not at all when it only touches one. Two rules ensure this.

#. *The triangles that share an edge compute the same value for it.* The edge
   function is evaluated from the two end points taken in lexicographic order,
   in a function that is never inlined, and the sign is flipped for the triangle
   that runs along the edge the other way. The two values are then exact
   opposites. The same holds for the sheared coordinates of a shared vertex. The
   file is compiled without floating-point contraction: a fused multiply-add
   would round one of the two products of an edge function only, so an edge
   function that is exactly zero, as those of a triangle seen edge-on are, could
   become nonzero in some builds and escape the second rule.
#. *A zero is resolved as an infinitesimal displacement.* When an edge function
   is exactly zero the segment passes through the edge or one of its vertices.
   The sign is then that of the edge function of a segment displaced by
   :math:`(\varepsilon, \varepsilon^2)` in the sheared frame,

   .. math::

      e(\mathbf{p}, \mathbf{q}) + \varepsilon\,(p_y - q_y) + \varepsilon^2\,(q_x - p_x) ,

   which is never zero for an edge of nonzero sheared length. Every triangle
   uses the same displacement, so the triangles report what one displaced
   segment would cross.

A triangle seen edge-on has a zero sheared area and is not crossed.

Lengths per material
--------------------

``ComputeMaterialLengths`` turns the crossings of a segment into the lengths
:math:`\ell_m`. The material at the end point of the segment is supplied by the
caller. Let :math:`L` be the length of the segment and :math:`t_k = f_k L` the
distance of crossing :math:`k` from the start point, :math:`f_k \in [0, 1]` being
its fraction; the crossing leaves material :math:`b_k` and enters material
:math:`a_k`. With :math:`[\cdot]` equal to one when its condition holds and to zero
otherwise,

.. math::

   \ell_m = [m = m_\text{end}]\,L + \sum_k t_k \bigl([b_k = m] - [a_k = m]\bigr) .

For a segment of length 2 that crosses from material :math:`A` into its end
material :math:`B` at its midpoint, :math:`t_1 = 1` and the formula gives
:math:`\ell_A = 1` and :math:`\ell_B = 2 - 1 = 1`.

The sum does not depend on the order of the crossings, so they do not have to be
sorted or paired. It is anchored at the end point for a reason: a crossing at the
start point has :math:`t_k \approx 0` and weighs nothing. A start point that lies
inside a hull facet, which is the case of every face quadrature point on a material
interface, therefore needs no special treatment. Whether or not round-off reports
the facet, the lengths are the same.

The same crossings give a check. The quantity

.. math::

   [m = m_\text{end}] + \sum_k \bigl([b_k = m] - [a_k = m]\bigr)

is one for the material at the start point and zero for every other material.
``ComputeMaterialLengths`` returns the start material found this way, or
``HullSegmentTracer::INVALID_MATERIAL`` when the crossings do not satisfy the
identity, which means a crossing was missed or counted twice. It also returns
``INVALID_MATERIAL`` when a length is negative by more than :math:`10^{-9} L`,
which means that crossings were missed in pairs, and when a material index is
out of range. A caller that knows the material at the start point should
compare.

These checks can miss errors. A segment that enters a material and leaves it
again, with both crossings missed, keeps every net count and every length
nonnegative: the check passes and the length inside is assigned to the material
around it.

The start material is only defined for a start point that does not lie on a
facet between two materials. On such a facet, the crossing at fraction zero may
be reported or not; the lengths are the same either way, but the returned start
material is the material on either side of the facet. A caller that compares
must then accept both, as the uncollided problem does for its face quadrature
points. The end-point rule below does not apply to start points: a start point
may lie inside any facet.

A start point on an edge or a vertex of the hull is different, because each of
the facets that meet there rounds its own fraction. A segment that leaves the
edge of a region tangentially touches the region and crosses either no facet or
two, both at fractions within round-off of zero; if one of them rounds into
:math:`[0, 1]` and the other does not, the crossings are inconsistent and
``INVALID_MATERIAL`` is returned, although the lengths are well defined. The same
holds on an edge where three materials meet. A caller whose start points can lie
on an edge of the hull must therefore handle ``INVALID_MATERIAL``, for instance
by moving the start point slightly into its cell and tracing again.

The end point
~~~~~~~~~~~~~

A crossing at the end point has the full weight :math:`L`, so the end point must
not lie on a facet that can be reported. ``MaterialHull::FindEndPointExclusions``
handles this once per end point, not per segment: it tests every triangle of the
hull, at a cost proportional to the size of the hull.

- a point inside a material touches no triangle;
- a point on the domain boundary returns the boundary triangles that contain it.
  They are passed to the tracer as excluded triangles, and the end material is
  that of the cell the point belongs to;
- a point on a facet between two materials has no defined end material, and the
  function throws ``std::invalid_argument``.

The exclusions assume that the segment reaches the point from inside the domain,
through a cell that contains the point. A segment that reaches a boundary point
from the exterior, which can happen in a non-convex domain, crosses an excluded
triangle at the point, and that crossing is not reported. With the material of
the cell as end material its crossings are then inconsistent, or consistent with
a start material other than the material at the start point: a segment with no
other crossing, such as one from outside a cube to a point of its face, is
consistent with either end material. The procedure therefore needs the material
at the start point. A caller that cannot rule out an exterior approach compares
it with the start material returned, and when they differ traces again with the
exterior as end material.

A triangle is matched when it passes within :math:`10^{-10}` times its longest
edge of the point, whether or not it contains it, so that a point given with a
little round-off is still found on its face. Near an end point, the hull must
therefore not have two surfaces closer than this distance, such as the two walls
of a narrow vacuum gap or the two sides of a very thin layer, and an end point
must not lie this close to a facet it is not on: such a facet is excluded too.

The fraction of a crossing carries a round-off of a few units in the last place,
so a facet within about :math:`10^{-16} L` of the end point can be reported or
missed. This is why the end point must be farther than this round-off, about
:math:`10^{-15} L`, from every facet that is not excluded. The tolerance above
covers this as long as :math:`L` is less than about :math:`10^5` times the
length of the edges of the hull near the end point.

Implementation
--------------

``HullSegmentTracer`` is the interface: it is built from a hull, ``Trace`` returns the
crossings of a batch of segments and ``TraceLengths`` their lengths per material.
A tracer is only read after construction, so several threads may trace with it at
the same time.

``BruteForceSegmentTracer`` tests every triangle against every segment. It is the
reference for tests.

``BVHSegmentTracer`` is the tracer for production use. It builds a binary
bounding volume hierarchy with the binned surface-area heuristic and tests only
the triangles in the boxes a segment passes through. The boxes are padded by
more than the round-off of the box test and of the triangle test, including the
round-off from a start point far from the origin, and both tracers use the same
triangle test, so their crossings are identical.

``Trace`` adds the work it does to a ``HullTraceCounters``: segments, segment-box
tests, segment-triangle tests and crossings. The counts depend only on the hull and
on the segments, not on the machine, which makes them the measure to compare
search strategies with.

``HullSegmentTracer::Create`` selects a tracer by name; there is no default. A
tracer built on a third-party library would be a third implementation of the
interface, enabled by its own CMake option.

Segments that share their end point
-----------------------------------

The paths of an uncollided calculation all end at a source, and those from one
cell start close to one another. Two classes use this. Both find the same
crossings as ``Trace``, with the same triangle test, so a result does not depend
on which is used.

**Candidates of a box.** ``HullSegmentTracer::CollectCandidates`` returns the
triangles that a segment from a point of a box to a point, the apex, can cross,
and ``TraceCandidates`` tests segments against them. ``BVHSegmentTracer`` searches
its hierarchy once with the *shaft* of the box and the apex, their convex hull
(Haines and Wallace, 1991). The shaft is described by its bounding box and by
the planes through the apex and the edges of the box that are on its outline
seen from the apex, at most six; a box of the hierarchy that lies outside one of
them holds no candidate. The description is conservative, and the shaft is
padded by the margin of the hierarchy. The cost per segment is one triangle test
per candidate, so this pays off only when the shaft meets few triangles. It does
not when the paths run along a surface of the hull, as they do next to a
boundary plane that contains the source.

**Direction grid.** Seen from the apex, a segment that ends there is one
direction, and it can only cross the triangles that cover this direction and are
not farther from the apex than its start point. ``DirectionGridTracer`` bins the
directions on the six faces of a cube centered at the apex. On a face, with
:math:`w` the coordinate along its axis and :math:`(u, v)` the two others
divided by :math:`w`, a triangle clipped to the pyramid of the face projects
onto a convex polygon. The triangle is listed, with the bounding rectangle of
that polygon and its distance to the apex, in every bin the rectangle touches.
The list of a bin is sorted by distance. A segment computes its face and
:math:`(u, v)`, goes through the list of its bin up to the distance of its start
point, and tests the triangles whose rectangle holds :math:`(u, v)`. There is no
search.

The rectangle of a thin or slanted triangle is much larger than the triangle. A
triangle whose three vertices are in front of the apex, :math:`w > 0`, projects
onto the triangle of its projected vertices, its *outline*. When the three
project within eight face widths, the outline is kept, in single precision, and
a direction inside the rectangle is tested against its three edges before the
triangle test. On the Kobayashi meshes this brings the number of triangle tests
per path from three times the number of crossings down to the number of
crossings.

The grid is conservative for three reasons:

- the rectangles and the outlines are enlarged by :math:`10^{-5}`, in the units
  of :math:`(u, v)`, and the pyramid of a face by as much before clipping, so a
  direction on the border of two faces finds the triangle on both. The rounding
  of an outline to single precision is below :math:`10^{-6}`;
- a segment is accepted only when its end point is within :math:`10^{-12}` of
  the size of the hull from the apex, and the triangles within :math:`10^{-6}`
  of that size from the apex are tested by every segment. A crossing farther
  than that is seen from the apex within :math:`10^{-6}` of the direction of
  the start point, which the enlargement covers;
- the listed distance is a lower bound, in single precision, of the distance
  to the triangle.

A segment that does not end at the apex is handed to the tracer the grid was
built from. The memory of the grid is one entry of 28 bytes per triangle and
bin and one outline of 24 bytes per triangle and face, and it is built in one
pass over the triangles followed by a sort.

Use in the uncollided problem
-----------------------------

``UncollidedProblem`` uses the tracer when ``ray_tracer="material_hull"``. The
hull, the tracer, the total cross section of each hull material and the hull
material of each cell are built at the start of ``Execute``, once for all
sources. For each source, ``FindEndPointExclusions`` gives the triangles to
ignore and the material at the source is that of its cell.

``RaytraceLineInto`` computes the optical depth of one path either with
``ComputeCellWalkOpticalDepth`` or with ``ComputeHullOpticalDepth``. Everything
else, the quadrature points, the projection, the exact integration next to the
source and the conservation correction, is shared by the two tracers.

``hull_tracer_search`` selects how ``ComputeHullOpticalDepth`` finds the
crossings of a path. Its default, ``"auto"``, is resolved by ``ResolveHullSearch``
when the problem is constructed: ``"source_directions"`` with
``method="ray_trace"``, where the table of a source serves every cell, and
``"segment"`` with ``method="sweep"``, where it would serve the near-source
cells only. The paths to image sources are traced from every cell with either
method, so for them ``"auto"`` is always ``"source_directions"``.
``BuildMaterialHull`` logs the searches in use.

- ``"segment"``: ``Trace``, for every path.
- ``"cell_shaft"``: each thread keeps the candidates of the cell and source it
  is working on, collected for the bounding box of the vertices of the cell, and
  calls ``TraceCandidates``. A path whose start point is not in that box searches
  the hierarchy.
- ``"source_directions"``: a ``DirectionGridTracer`` is built for each physical
  source before its cells are traced and released afterwards, so one grid exists
  at a time on each rank. The constructor counts the offsets of the bins and the
  entries, with checked arithmetic, before it allocates them, and throws
  ``DirectionGridTracer::TooLarge`` when their memory while the grid is built,
  the entries being held twice for the sort, would exceed a limit, 2 GiB by
  default. The problem then traces the paths to that source with ``Trace``, and
  warns. The limit applies to this estimate, not to the peak memory: the
  outlines and the triangles near the source, which grow with the number of
  triangles and not with the number of bins, are not counted, and while the list
  of entries grows its old and new storage coexist, up to a fifth more near the
  limit.

For a path to an image source, ``"source_directions"`` uses the grid of its
physical source in the unfolded hull (below): ``ProjectReflectedImageSources``
then takes the images of one physical source at a time and builds that grid
before their cells are traced. ``"segment"`` and ``"cell_shaft"`` use ``Trace``
on the unfolded hull.

``hull_tracer_statistics`` gathers a ``HullTraceCounters`` and the time of the
searches in each thread; the threads add them to those of the problem when they
are done, and ``ReportHullStatistics`` sums them over the ranks. When a
diagnostics file is written, a thread also adds what its statistics gained
while it traced a cell to the statistics of that cell
(``AddHullCellStatistics``); a cell is traced by one thread at a time, so this
needs no lock. ``ReportHullStatistics`` gathers the statistics of the cells on
rank 0 and orders them by global cell id.

``ComputeHullOpticalDepth`` checks every path:

- The start material returned by ``ComputeMaterialLengths`` must be the material
  of the cell the point belongs to. For a point on a face of the cell, the
  material beyond that face is accepted too.
- If the check fails, the start point is displaced into the cell by about
  :math:`10^{-10}` of its distance to the cell centroid, slightly sideways so
  that it also leaves any plane of symmetry, and the path is traced again, up
  to four times. The number of retries is logged: a path traced again twice
  counts twice.
- A path to a physical source on a vacuum boundary can reach the source from the
  exterior, through a vacuum region of a non-convex domain. It crosses one of
  the excluded triangles at the source, so the material just before the source
  is the exterior, and every attempt above fails. Its crossings are then
  evaluated with the exterior as end material; when they are consistent the
  path has a length in the exterior and gives zero flux, as below.
- A path that still fails is an error.
- A path to an image source with more than :math:`10^{-9}` of its length in the
  exterior is an error: an image source must see every cell through the mesh.
  A path to a physical source in that case gives zero flux, as described below.

Volumetric rays fold at reflecting planes and use the original hull. When
at least one point source has a distinct image, ``BuildMaterialHull`` also
builds the *unfolded hull*. A path to an image is traced straight in this
hull. It mirrors the original hull across every combination of the planes,
which are mutually orthogonal, without the triangles on the planes, whose two
sides are then the same material. A mirrored triangle keeps its materials; after
an odd number of reflections two of its vertices are swapped, so that its normal
still points from the back material to the front material. The path from a
point to an image source, unfolded, is the mirror image of the straight segment
from the mirrored point (``MirrorPoint``) to the physical source, and that
segment is traced in the unfolded hull, with the triangles of the unfolded hull
at the physical source excluded (``SourcePoint::unfolded_excluded_triangles``).
Every image of a source thus ends at the same point, and one direction grid
serves the source and all its images. The unfolded hull has :math:`2^p` times
the triangles of the hull, less those on the planes, for :math:`p` reflecting
planes. Tracing a straight segment also avoids the points where a folded path
meets the planes, which can lie on the edge where a material interface meets a
reflecting plane.

A source on reflecting planes has no image across them
(``SourcePoint::on_plane_mask``), so sources can have different numbers of
images. Each image records the index of its physical source
(``physical_source_index``), from which ``BuildMaterialHull`` takes its end
material and its excluded triangles in the unfolded hull.

The cell walk (``ray_tracer="cell_walk"``) does not use the hull. It follows a
path from cell to cell with ``MeshSegmentTracer``
(``framework/mesh/raytrace/mesh_segment_tracer.h``), which computes the exact
interval of the fixed path in each cell and resolves paths through mesh edges
and vertices without moving them. It is built only in that mode, so a
material-hull run neither pays for it nor depends on the cells it accepts. A
path to a physical source that leaves a non-convex domain through a vacuum
boundary gives zero flux there and is counted in a warning. The material-hull
tracer does the same when a path to a physical source has a length in the
exterior material, more than 1e-9 of the path; the count is summed over the
ranks before the warning. The threshold separates a path that only touches the
boundary, whose length in the exterior is round-off, from a path that runs
outside the mesh. A vacuum gap that a path crosses over less than 1e-9 of its
length is therefore taken for a touch, and the path is attenuated as if the gap
were not there.

Ray tracing every cell on several ranks
---------------------------------------

With ``method="ray_trace"`` every cell is traced and corrected, and with the
material-hull tracer this runs on several ranks. The work is split in two.

``TraceNearSourceCell`` computes what a cell needs from ray tracing: the leakage
through its outgoing faces, its projected flux, and the exact integrals of the
cells next to the source. It reads nothing that another cell writes. Each rank
runs it for its own cells, on ``OPENSN_NUM_THREADS`` threads, against its copy
of the hull, in batches of at most 16384 cells. The projected flux of a batch
goes to the flux vector and only the numbers the correction needs, a few per
face and group, are kept for every cell, so a rank holds the ray-traced data of
one batch at a time.

``CorrectCellBalance`` applies the conservation correction to one cell. Its
inputs are the corrected leakage of the cells upwind and a few numbers of the
cell itself: its raw leakages, the integral of its projected flux, its total
cross section and the part of the source emitted into it.
The cells must be corrected one after the other, from the source outward: a
cell is ready when the cells upwind of it are done, and among the ready cells
the lowest global id goes first. The groups, however, are independent: the
correction of a group reads nothing of the other groups. ``CorrectRayTracedCells``
therefore splits the groups into contiguous ranges over the first
:math:`\min(\text{groups}, \text{ranks})` ranks. Each of these ranks receives
the face data of every cell (orientation, neighbor, whether the face is on a
vacuum boundary) and the numbers of every cell in its own groups, corrects the
whole mesh in its groups, and sends each rank the scale factors of its cells,
which scale their fluxes. With 64 groups on 64 ranks or more, each of 64 ranks
corrects one group: the serial work and the memory of the correction are
divided by 64. The order depends only on the mesh and the arithmetic of a group
is the same whichever rank does it, so the fluxes do not depend on the
partitioning or on the number of ranks; only the totals that are summed over
groups for the report (the outflow, the sums of the summary) change in the last
digits. Rank 0 keeps the totals that do not depend on the group, and gathers
the summary and, when a diagnostics file is written, the scale factors of every
cell and group.

More things make the run collective:

- The orientation of a face is decided by the cell with the lower global id. On
  a partition boundary that cell can be a ghost; the rank then decides from the
  ghost's copy of the face, which has the same vertices and therefore the same
  centroid and normal as on the rank that owns it.
- When HDF5 is built with MPI-IO, every rank writes its own cells into the
  output file, with collective writes at offsets that follow from the cell
  counts of the lower ranks, so the file holds the cells of all ranks, rank
  after rank, and nothing is gathered. Otherwise rank 0 creates and writes the
  file, gathering one dataset at a time, and a failure there is rethrown on
  every rank, so that no rank waits for a rank that has stopped. The file is
  the same either way.
- The work of a rank on its own cells makes no MPI call: the tracing, the
  projection of the image sources and the accumulation of the moments. A
  failure in it on one rank, such as a path with inconsistent crossings, is
  raised on every rank before the next collective, with the message of the
  lowest failing rank.
- A rank sees only the faces between its own cells, so it cannot tell whether
  the face orientations form a cycle around the source. ``BuildSweepOrdering``
  therefore leaves a cycle to ``CorrectRayTracedCells``, which reports it on
  any number of ranks; without the correction no order is needed and a cycle is
  no error.

The default method keeps its own correction loop, because the corrected leakage
of a near-source cell also feeds the sweep of the bulk cells next to it; it
calls the same ``CorrectCellBalance``, on batches of at most 16384 cells taken
in sweep order. A batch is traced on the threads and corrected before the next
is traced, and only the corrected leakage of a cell is kept, until the last
cell downwind of it has read it. The result does not depend on the batch size:
the cells are corrected in the same order with the same arithmetic.

With ``conservation_correction=False`` the second half is left out.
``KeepRayTracedCells`` replaces ``CorrectRayTracedCells``: each rank stores the
projected flux of its own cells as it is and adds the ray-traced leakage
through the vacuum boundary faces of these cells to the outflow. Nothing is
gathered on rank 0 and no scale factor is sent back. The ranks exchange four
totals only: the fraction of the source emitted into the cells of the source,
which gives the part emitted out of the domain, the two counts of the cells
integrated exactly, and the number of cells. The flux of a cell is computed
from that cell alone, so it does not depend on the partitioning or on the
number of threads.

What is lost is the balance of each cell and, with it, the global balance to
round-off. ``FinalizeBalance`` then reports the source against the removal of
the projected flux and the uncorrected leakage through the boundary, states
that this balance is not expected to close, and does not treat a removal above
the source as an error. What is gained is that the leakage error of a cell is
no longer handed to the cells downwind of it as inflow, where it changes the
scale factor of cells whose projected flux was accurate, and that the pass over
all cells is gone. The switch requires ``method="ray_trace"``:
with the default method the corrected leakage of the near-source cells is the
inflow of the swept cells, and ``CheckConfigurationErrors`` rejects it. The
diagnostics file then has no scale factors and no balance residuals. A
residual of the uncorrected flux would need, for each cell, the leakage of the
cells upwind of it, which on a partition boundary belong to another rank.

Volumetric sources
------------------

A source that is constant in each block, :math:`q_{m,g}` in hull material
:math:`m`, is not split into point sources. At a point :math:`\mathbf{x}` the
uncollided angular flux in the direction of travel :math:`\boldsymbol\Omega` is
the emission along the ray from :math:`\mathbf{x}` towards
:math:`-\boldsymbol\Omega`, attenuated to the point. Between two hull crossings
the material, and with it :math:`q` and :math:`\sigma_t`, is constant, so the
integral along each piece :math:`k` of length :math:`L_k` is exact:

.. math::

   \psi_g(\mathbf{x}, \boldsymbol\Omega) = \frac{1}{4\pi} \sum_k q_{m_k,g}\,
   e^{-\tau_{k,g}} \, \frac{1 - e^{-\sigma_{t,m_k,g} L_k}}{\sigma_{t,m_k,g}},

where :math:`\tau_{k,g}` is the optical depth from the point to the start of
piece :math:`k`. The walk along the crossings takes the crossings at one
position together, as for the lengths per material, and stops where the ray
leaves the domain through a vacuum boundary. At a reflecting boundary the ray
is folded back into the domain, and the triangles of the reflecting boundaries
are excluded from the search; the paths to image sources are instead traced
straight in the unfolded hull.

The scalar flux and the moments at each volume quadrature point follow from an
angular quadrature, and are projected on the cell as the flux of the image
sources is. Near the sources (within 1.25 radii of the centre of the sphere
that bounds the emitting cells and their images) the quadrature covers the
sphere of directions; farther away it covers the cone that holds the bounding
sphere, which is all a ray can see of the sources. The sphere is only a bound
of the box that holds the emitting cells and their images: a direction whose
ray misses this box is left out, since its flux is zero, and the other rays
are traced from the point to a hundredth of the radius past where they leave
the box, beyond which they meet no source, or to the far side of the sphere if
that is nearer, as it is close to a corner of the box. Each remaining direction
costs one traced path, so the cost is that of a point source per direction. The
outflow
through the vacuum boundary is integrated in the same way at the face
quadrature points. A ray from such a point ignores the boundary triangles at the
point on its first piece only, where it cannot cross them again; a piece folded
back at a reflecting plane can reach the same triangle, and leaves the domain
there. These triangles are found among those of the face alone
(``MaterialHull::FindFaceEndPointExclusions``), so their cost does not grow
with the size of the hull.

This flux is not corrected for conservation: inside and near a volume source,
the flux crosses a face both ways, so the cells have no order from the source
outward. The balance table therefore does not close to round-off; on the
Kobayashi dog-leg it closes to :math:`4\times10^{-4}` of the production.

Verification
------------

``test/unit/framework/mesh/material_hull_test.cc`` and ``hull_segment_tracer_test.cc``
run at one, two and four ranks. The reference is a description of the materials
on a grid of boxes that shares no code with the tracer: its triangles are written
down directly and the length of a segment in each material is obtained by
clipping the segment against every box. The tests cover segments through hull
vertices and edges, a non-convex region that is entered more than once, an edge
where three materials meet, start points on a facet, end points at a corner of
the domain, a start point far from the origin, a segment in the plane of a
triangle, tracing against every cell face, the cell-by-cell walk of
``RayTracer``, and every quadrature point of a regular mesh whose source is
placed so that some paths pass exactly through mesh edges.

The regression tests in
``test/python/modules/linear_boltzmann_solvers/transport_uncollided`` run the
analytic uncollided problems with both tracers against the same reference
values, compare the two tracers and the two tracer backends directly, and run
``method="ray_trace"`` on one, two and four ranks with the same reference
values.

The two searches for segments that share their end point are compared, crossing
by crossing, with ``BruteForceSegmentTracer``, for end points inside the domain,
on a corner, a face and an edge of its boundary, and within :math:`2\times
10^{-7}` of the boundary. The start points include points on the planes of the
hull, points whose segment runs within a plane of the hull or through one of its
vertices, and points at and around the end point. The regression variants with
``hull_tracer_search`` keep the flux checks of the other variants and check the
numbers of paths, segments and crossings of a run with
``hull_tracer_backend="brute_force"``. The variants with ``compare_search``
solve the problem a second time with ``"segment"`` and require every value of
the flux of every rank to be equal, bit for bit, to that of the default search.
The variants with ``conservation_correction=False`` check the uncorrected flux
against the analytic references on one, two and four ranks and the balance
that is reported for it; those with ``compare_correction`` also solve with the
correction and require the ratio of the two fluxes to be the same at all nodes
of a cell, to round-off, and its extremes to be the smallest and the largest
scale factor of the corrected solve.
