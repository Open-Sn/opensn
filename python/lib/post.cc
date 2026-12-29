// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/postprocessors/cross_section_sensitivity_postprocessor.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/postprocessors/volume_postprocessor.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/postprocessors/surface_postprocessor.h"
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include <algorithm>
#include <vector>

namespace opensn
{

namespace
{

/// Copies a 2D array to a new NumPy array, which later changes of `values` do not affect.
py::array_t<double>
CopyToNumPy(const NDArray<double, 2>& values)
{
  const auto dims = values.dimension();
  const std::vector<py::ssize_t> shape(dims.begin(), dims.end());
  py::array_t<double> copy(shape);
  std::copy_n(values.data(), values.size(), copy.mutable_data());
  return copy;
}

} // namespace

// Wrap post processors
void
WrapPostprocessors(py::module& post)
{
  // clang-format off
  // Volume post-processor
  auto vp = py::class_<VolumePostprocessor, std::shared_ptr<VolumePostprocessor>>(
    post,
    "VolumePostprocessor",
    R"(
    Volume post-processor.

    Wrapper of :cpp:class:`opensn::VolumePostprocessor`.
    )"
  );
  vp.def(
    py::init(
      [](py::kwargs& params)
      {
        return VolumePostprocessor::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct a volume post processor object.

    Parameters
    ----------
    problem : LBSProblem
        A handle to an existing LBS problem.
    block_ids : List[int], optional
        Block restriction for the postprocessor. Empty/unspecified means no block restriction.
    logical_volumes : List[LogicalVolume], optional
        Logical volumes to restrict the computation to.
    value_type : str, optional
        Type of value to compute: 'integral' (default), 'max', 'min', or 'avg'.
    group : int, optional
        Single group to compute (mutually exclusive with groupset).
    groupset : int, optional
        Single groupset to compute (mutually exclusive with group).
    multiplier : float, optional
        Constant multiplier. Default 1.0.
    group_multipliers : List[float], optional
        Group-wise multipliers, one per group.
    xs_multiplier : str, optional
        Name of a 1D cross section (one value per group) used as a group-wise multiplier.
        Materials without an optional standard cross section (``sigma_f``, ``nu_sigma_f``,
        ``chi``, ``inv_velocity``, ``energy_deposition``, or ``stopping_power``; e.g. ``sigma_f``
        of a non-fissile material) contribute zero, but at least one material in the problem
        must have it. A custom cross section must be defined on every material the
        postprocessor selects, which is every material when ``block_ids`` is empty. At most one of
        ``multiplier``, ``group_multipliers``, and ``xs_multiplier`` may be given.

    Raises
    ------
    ValueError
        If the block or logical-volume restriction selects no cells on any rank.

    Notes
    -----
    Construction and :meth:`Execute` are collective and must be called on all MPI ranks.
    Cells are selected by centroid. ``integral`` and ``avg`` use the physical volume (the full
    revolution in RZ and 1D spherical geometry); ``max`` and ``min`` use nodal values.
    )"
  );
  vp.def(
    "Execute",
    [](VolumePostprocessor& self)
    {
      self.Execute();
    },
    R"(
    Execute the postprocessor. Collective.

    Raises
    ------
    ValueError
        If ``xs_multiplier`` is not a known cross-section name, no material in the problem has
        that cross section, a custom cross section is missing from some selected material, or the
        cross section of some selected material does not have one value per group.
    )"
  );
  vp.def(
    "GetValue",
    [](VolumePostprocessor& self)
    {
      // A copy, so that a later Execute does not change an array the caller holds.
      return CopyToNumPy(self.GetValue());
    },
    R"(
    Returns the value of the postprocessor.

    Rows correspond to the spatial restriction (i.e. logical volumes, if specified)
    Columns correspond to the energy restrictions (i.e. groups, or groups within a groupset if specified)

    The result is a copy of the values of the last :meth:`Execute`. A later :meth:`Execute` does
    not change an array returned earlier.
    )"
  );

  auto xs_sens =
    py::class_<CrossSectionSensitivityPostprocessor,
               std::shared_ptr<CrossSectionSensitivityPostprocessor>>(
      post,
      "CrossSectionSensitivityPostprocessor",
      R"(
    Cross-section sensitivity postprocessor.
    )"
    );
  xs_sens.def(
    py::init(
      [](py::kwargs& params)
      {
        return CrossSectionSensitivityPostprocessor::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct a cross-section sensitivity postprocessor.

    sigma_t sensitivities use angular fluxes. Scattering and production
    sensitivities use flux moments.

    Parameters
    ----------
    problem : DiscreteOrdinatesProblem
        A handle to an existing discrete ordinates problem.
    block_ids : List[int], optional
        Block restriction for the postprocessor. Empty/unspecified means no block restriction.
    logical_volumes : List[LogicalVolume], optional
        Logical volumes to restrict the computation to.
    sensitivity_type : str, optional
        Sensitivity type: 'sigma_t' (default), 'scatter', or 'production'. 'production' is the
        sensitivity to nu_sigma_f of the selected source group with the fission spectra and the
        delayed-neutron fraction held fixed, so it scales column ``group`` of the fission
        production operator the solvers apply (prompt and, with delayed neutrons included,
        delayed production). Where nu_sigma_f of that group is zero, the column does not define
        the spectrum, so the relative sensitivity is zero and the absolute one is rejected.
    group : int, optional
        Group for sigma_t or production sensitivities.
    moment : int, optional
        Legendre order of the scattering moment for scatter sensitivities, at most the problem's
        scattering order. Aliased by 'ell'. Specify at most one of the two.
    ell : int, optional
        Alias for 'moment'. Specify at most one of 'moment' and 'ell'.
    from_group : int, optional
        Source group for the scatter coefficient.
    to_group : int, optional
        Destination group for the scatter coefficient.
    relative : bool, optional
        Return relative sensitivities x*dR/dx instead of dR/dx. Default False. When the selection
        holds materials with different values x_c, the result is the sum of x_c*dR/dx_c over those
        materials.
    forward_flux_moments : str, optional
        Forward flux-moment file prefix. Empty (default) uses the current phi, which requires a
        forward problem. The file must have been written by a forward problem.
    adjoint_flux_moments : str, optional
        Adjoint flux-moment file prefix. Empty (default) uses the current phi, which requires an
        adjoint problem whose solver has finished. The file must have been written by an adjoint
        problem after its solver finished, so that it holds the physically oriented adjoint.
    forward_angular_fluxes : str, optional
        Forward angular-flux file prefix. Empty (default) uses the current psi, which requires a
        forward problem without an uncollided flux (its psi holds only the collided part) that
        stores its angular flux (``options={"save_angular_flux": True}``). The file must have
        been written by a forward problem.
    adjoint_angular_fluxes : str, optional
        Adjoint angular-flux file prefix. Empty (default) uses the current psi, which requires an
        adjoint problem without an uncollided flux whose solver has finished and that stores its
        angular flux. The file must have been written by an adjoint problem after its solver
        finished.
    flux_moments_single_file : bool, optional
        Read flux moments from the single file ``<prefix>.h5`` instead of the file set
        ``<prefix><k>.h5``. Default False. A single file can be read on any number of ranks; it
        must not record a set of more than one file.

    Raises
    ------
    ValueError
        If a selection is invalid or selects no cells. ``Execute`` and
        ``ApplyKEigenvalueScaling`` raise ``ValueError`` if a forward term would come from the
        current state of an adjoint problem or an adjoint term from the current state of a forward
        problem or of an adjoint problem whose solver has not finished. This also rejects leaving
        both prefixes of a pair empty. ``Execute`` also raises ``ValueError`` for a sigma_t term
        from the current state of a problem that does not store its angular flux, and for an
        absolute production sensitivity when a selected fissionable block has zero nu_sigma_f in
        the selected group.
    RuntimeError
        If ``group``, ``moment``, ``ell``, ``from_group``, or ``to_group`` is negative.
        ``Execute`` and ``ApplyKEigenvalueScaling`` raise ``RuntimeError`` if a file cannot be
        read or does not match the problem, if a forward term would come from an adjoint file, or
        if an adjoint term would come from a forward or solver-oriented file.

    Notes
    -----
    Construction, :meth:`Execute`, and :meth:`ApplyKEigenvalueScaling` are collective. Every MPI
    rank must construct the postprocessor with the same selections and call them together. The
    flux-moment and angular-flux files may have been written by any number of ranks with any
    partitioning of the same mesh; see :ref:`userguide_transport_state_files`.

    The postprocessor does not check that a forward term taken from the current state has been
    solved. A forward problem that has not been solved holds a zero flux, so an :meth:`Execute`
    that passes the other checks returns zero sensitivities instead of an error.
    :meth:`ApplyKEigenvalueScaling` then raises ``ValueError`` because the fission normalization
    is zero. Solve the forward problem before :meth:`Execute`.

    :meth:`ApplyKEigenvalueScaling` states which flux moments and cross sections its
    normalization must use.

    A term from the current state is read in place, not copied. A term read from a file is held
    in memory until :meth:`Execute` or :meth:`ApplyKEigenvalueScaling` returns: the angular flux
    of every groupset for sigma_t, or the flux moments otherwise. While the file is read, the
    ranks exchange its values in rounds. In each round a rank packs up to 64 MiB of values to
    send, or the values of one cell if that cell alone is larger. While it packs them it holds
    them up to three times (as read from the file, as records, and packed), so its peak is about
    three times the packed amount, plus the values that the other ranks send it.
    )"
  );
  xs_sens.def(
    "Execute",
    [](CrossSectionSensitivityPostprocessor& self)
    {
      self.Execute();
    },
    R"(
    Execute the postprocessor.
    )"
  );
  xs_sens.def(
    "ApplyKEigenvalueScaling",
    [](CrossSectionSensitivityPostprocessor& self, const double k_eff)
    {
      self.ApplyKEigenvalueScaling(k_eff);
    },
    py::arg("k_eff"),
    R"(
    Scale the previously computed sensitivities to k-eigenvalue sensitivities.

    The normalization is :math:`\langle \phi^\dagger, F \phi \rangle`, with :math:`F` the
    fission production operator the solvers apply (prompt and, with delayed neutrons included,
    delayed production). Collective.

    The normalization is computed when this method is called, from the flux moments and cross
    sections at that time; the numerator comes from :meth:`Execute`. For ``'scatter'`` and
    ``'production'``, the flux moments must be those that :meth:`Execute` read. For
    ``'sigma_t'``, they must come from the same solves as the angular fluxes that
    :meth:`Execute` read: an eigenvector is defined only up to a constant factor, and two solves
    of the same problem can normalize it differently. For a term read from files, set both the
    angular-flux and the flux-moment prefix to files written after the same solve. If the
    problem is solved again, a flux file is rewritten, or the cross sections change between the
    two calls, call :meth:`Execute` again before this method.

    Parameters
    ----------
    k_eff : float
        Forward k-eigenvalue used in the first-order k-sensitivity normalization.

    Raises
    ------
    RuntimeError
        If ``Execute`` has not been called, or the current values are already scaled. Call
        ``Execute`` again before scaling again.
    )"
  );
  xs_sens.def(
    "GetValue",
    [](CrossSectionSensitivityPostprocessor& self)
    {
      // A copy, so that a later Execute or ApplyKEigenvalueScaling does not change an array the
      // caller holds.
      return CopyToNumPy(self.GetValue());
    },
    R"(
    Returns the sensitivity values as a 2D array indexed as ``result[region][column]``.

    There is one row per logical volume, or a single row if no logical volumes are given.
    Columns correspond to the selected groups (``'sigma_t'``), to the selected scattering moments
    (``'scatter'``), or to a single entry (``'production'``).

    The result is a copy of the values of the last successful :meth:`Execute`, k-eigenvalue
    scaled if :meth:`ApplyKEigenvalueScaling` has succeeded since, and is the same on every rank.
    A later :meth:`Execute` or :meth:`ApplyKEigenvalueScaling` does not change an array returned
    earlier. Before the first :meth:`Execute` every value is zero. If an error from
    :meth:`Execute` is caught, the values and the scaling state are still those of the previous
    call.
    )"
  );
  // Surface post-processor
  auto sp = py::class_<SurfacePostprocessor, std::shared_ptr<SurfacePostprocessor>>(
    post,
    "SurfacePostprocessor",
    R"(
    Surface post-processor.

    Wrapper of :cpp:class:`opensn::SurfacePostprocessor`.
    )"
  );
  sp.def(
    py::init(
      [](py::kwargs& params)
      {
        return SurfacePostprocessor::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct a surface post-processor object. Collective.

    Parameters
    ----------
    problem : DiscreteOrdinatesProblem
        A handle to an existing discrete ordinates problem.
    value_type : str, required
        Type of value to compute: 'integral', 'max', 'min', or 'avg'. 'max' and 'min' are the
        extrema of the face-integrated current over the selected faces. 'avg' is the integral
        divided by the area of the selected faces.
    current_type : str, required
        Type of current to compute: 'incoming', 'outgoing', or 'net'. Incoming values are
        negative, because inward directions have a negative dot product with the outward face
        normal. Outgoing values are non-negative. Net is the outgoing current plus the signed
        incoming current.
    boundaries : List[str], required
        Names of the boundaries to restrict the computation to. At least one is required.
        These are the names the problem accepts, so an orthogonal RZ mesh uses 'rmin', 'rmax',
        'zmin', and 'zmax'. In RZ and 1D spherical geometry, values are physical and include the
        full angular extent, as in ComputeLeakage.
    logical_volumes : List[LogicalVolume], optional
        Logical volumes restricting the selected boundary faces. A face is selected, whole,
        when its centroid is inside the logical volume. Each logical volume gives one result
        row.
    group : int, optional
        Single group to compute (mutually exclusive with groupset).
    groupset : int, optional
        Single groupset to compute (mutually exclusive with group).
    )"
  );
  sp.def(
    "Execute",
    [](SurfacePostprocessor& self){
      self.Execute();
    },
    R"(
    Execute the postprocessor. Collective.

    The currents come from the last solve of the problem. After a time step with theta < 1,
    they are at t^{n+theta}, the time at which the step swept. After a time step that failed
    once its sweeps began to overwrite the stored angular flux, every current type raises
    ValueError until a solve completes, ZeroPsi is called, or restart data replace the angular
    flux.

    The incoming angular flux is the one the last solve recorded. A solve records it only when
    it stores the angular flux. Otherwise the postprocessor reads it from the boundaries as they
    are now, and takes zero for every boundary that is not reflecting when the problem uses
    source moments, as the sweeps do. This differs from what the solve used if the boundary
    conditions or use_source_moments were changed after the solve. After the stored angular flux is replaced, as by
    ZeroPsi, ReadAngularFluxes, or restart data, the outgoing currents are still those of the
    last sweep. Solve again before computing currents in these cases.
    )"
  );
  sp.def(
    "GetValue",
    [](SurfacePostprocessor& self)
    {
      return self.GetValue();
    },
    R"(
    Returns the value of the postprocessor as a list of lists, indexed as
    ``result[region][column]``.

    Rows correspond to the logical volumes, or to a single row for the whole surface if no
    logical volumes are given. Columns correspond to the selected groups in order: all groups,
    the single selected group, or the groups of the selected groupset.

    The result is a copy of the values of the last successful Execute() and is the same on every
    rank. Before the first Execute() every value is zero. An Execute() that raises leaves the
    values of the previous call, so check that Execute() succeeded before using the result.
    )"
  );
  // clang-format on
}

// Wrap the post-processing components of OpenSn.
void
py_post(py::module& pyopensn)
{
  py::module post = pyopensn.def_submodule("post", "Post-processing module.");
  WrapPostprocessors(post);
}

} // namespace opensn
