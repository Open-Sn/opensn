// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include "framework/materials/interpolator/cartesian_grid.h"
#include "framework/materials/interpolator/interp_xs.h"
#include "framework/materials/interpolator/interpolator.h"
#include "framework/materials/interpolator/linear_interpolator.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/materials/pointwise_xs/pointwise_xs.h"
#include "framework/materials/pointwise_xs/xsfile.h"
#include <pybind11/stl.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

namespace
{

/**
 * A read-only memoryview of a copy of `values`. The copy is a bytes object that the memoryview
 * keeps alive, so the view does not depend on the cross section that produced the values.
 */
py::object
SnapshotMemoryview(const std::span<const double> values)
{
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
  const py::bytes bytes(reinterpret_cast<const char*>(values.data()),
                        values.size() * sizeof(double));
  const auto view = py::reinterpret_steal<py::object>(PyMemoryView_FromObject(bytes.ptr()));
  if (not view)
    throw py::error_already_set();
  return view.attr("cast")("d");
}

/// A Python property that returns a snapshot of a one-dimensional cross section.
py::cpp_function
XSGetter(XSSpan<double> (MultiGroupXS::*getter)() const)
{
  return {[getter](const MultiGroupXS& self)
          {
            const auto values = (self.*getter)();
            return SnapshotMemoryview(values);
          }};
}

/// A copy of a transfer matrix, for Python.
struct SparseMatrixSnapshot
{
  SparsityPattern pattern;
  std::vector<double> values;

  SparseMatrixView View() const { return {&pattern, values.data()}; }
};

} // namespace

// Wrap multi-group cross section
void
WrapMultiGroupXS(py::module& xs)
{
  // clang-format off
  // transfer matrix
  auto sparse_matrix = py::class_<SparseMatrixSnapshot>(
    xs,
    "SparseMatrix",
    R"(
    Read-only copy of a transfer matrix.

    Rows are destination groups and columns are source groups. The copy does not
    change when the cross section that produced it changes.
    )"
  );
  sparse_matrix.def(
    "GetValueIJ",
    [](const SparseMatrixSnapshot& self, std::size_t i, std::size_t j)
    { return self.View().GetValueIJ(i, j); },
    R"(
    Get the value at matrix entry ``(i, j)``, or 0 when the entry is not stored.

    Parameters
    ----------
    i: int
        Row (destination group).
    j: int
        Column (source group).
    )",
    py::arg("i"),
    py::arg("j")
  );
  sparse_matrix.def_property_readonly(
    "shape",
    [](const SparseMatrixSnapshot& self)
    { return py::make_tuple(self.pattern.GetNumRows(), self.pattern.GetNumCols()); },
    "Get the matrix shape as ``(rows, columns)``."
  );
  sparse_matrix.def_property_readonly(
    "num_columns_per_row",
    [](const SparseMatrixSnapshot& self)
    {
      std::vector<std::size_t> counts;
      counts.reserve(self.pattern.GetNumRows());
      for (std::size_t i = 0; i < self.pattern.GetNumRows(); ++i)
        counts.push_back(self.pattern.RowSize(i));
      return counts;
    },
    "Get the number of stored columns in each row."
  );

  // abstract multi-group cross section
  auto multigroup_xs = py::class_<MultiGroupXS, std::shared_ptr<MultiGroupXS>>(
    xs,
    "_MultiGroupXS",
    R"(
    Base class of the multi-group cross sections.

    Wrapper of :cpp:class:`opensn::MultiGroupXS`. It cannot be constructed; use
    :py:class:`pyopensn.xs.PointwiseXS` or an interpolator.

    Array properties such as ``sigma_t`` return read-only memoryviews of a copy
    of the current values. They do not change when the cross section changes
    later.
    )"
  );

  // pointwise cross section
  auto pointwise_xs = py::class_<PointwiseXS, MultiGroupXS, std::shared_ptr<PointwiseXS>>(
    xs,
    "PointwiseXS",
    R"(
    Multi-group cross sections stored at one state.

    Wrapper of :cpp:class:`opensn::PointwiseXS`.

    The Python API has three types of methods:

    - Creation/loading methods such as ``CreateSimpleOneGroup``,
      ``LoadFromOpenSn``, ``LoadFromOpenMC``, and ``LoadFromCEPXS`` populate an
      existing object.
    - ``Scale`` mutates the current object.
    - ``Combine`` returns a new cross-section object and does not mutate inputs.

    Array properties such as ``sigma_t`` return read-only memoryviews of a copy
    of the current values. They do not change when the cross section changes
    later.
    )"
  );
  pointwise_xs.def(
    py::init(
      []()
      {
        return std::make_shared<PointwiseXS>();
      }),
    "Create an empty multi-group cross section."
  );
  pointwise_xs.def(
    "CreateSimpleOneGroup",
    [](PointwiseXS& self, double sigma_t, double c, double velocity) {
      self.ReplaceContents(PointwiseXS::CreateSimpleOneGroup(sigma_t, c, velocity));
    },
    R"(
    Populate this object with a one-group cross section.

    Parameters
    ----------
    sigma_t: float
        Total cross section.
    c: float
        Scattering ratio.
    velocity: float, optional
        Group velocity. If provided and positive, inverse velocity
        is populated with 1.0/velocity.

    Notes
    -----
    This method mutates ``self`` by replacing its current contents.
    )",
    py::arg("sigma_t"),
    py::arg("c"),
    py::arg("velocity") = 0.0
  );
  pointwise_xs.def(
    "LoadFromOpenSn",
    [](PointwiseXS& self, const std::string& file_name)
    {
      self.ReplaceContents(PointwiseXS::LoadFromOpenSn(file_name));
    },
    py::arg("file_name"),
    R"(
    Load multi-group cross sections from an OpenSn cross section input file
    into this object.

    Format is as follows (for transfers, gprime denotes the departing group and g is the arrival
    group).

    .. code-block:: none

       # Add comment lines, as needed
       NUM_GROUPS ng
       NUM_MOMENTS nmom

       SIGMA_T_BEGIN
       0 value
       .
       .
       ng-1 value
       SIGMA_T_END

       SIGMA_A_BEGIN
       0 value
       .
       .
       ng-1 value
       SIGMA_A_END

       TRANSFER_MOMENTS_BEGIN
       M_GFROM_GTO_VAL 0 0 0 value
       .
       M_GFROM_GTO_VAL moment gfrom gto value
       .
       M_GFROM_GTO_VAL nmom-1 ng-1 ng-1 value
       TRANSFER_MOMENTS_END

    Notes
    -----
    This method mutates ``self`` by replacing its current contents.
    )"
  );
  pointwise_xs.def_static(
    "Combine",
    [](const std::vector<std::pair<std::shared_ptr<MultiGroupXS>, double>>& combinations)
    { return std::make_shared<PointwiseXS>(PointwiseXS::Combine(combinations)); },
    R"(
    Return a new combined cross-section.

    Parameters
    ----------

    combinations: List[Tuple[pyopensn.xs.PointwiseXS or pyopensn.xs.InterpXS, float]]
        List of ``(cross_section, density)`` pairs.
        The density values are linear weights used to combine raw cross sections.

    Returns
    -------
    pyopensn.xs.PointwiseXS
        A new combined cross-section object. The input cross sections are not
        modified.

    Notes
    -----
    Let :math:`d_i` be the supplied density for cross section :math:`i`.

    - Raw XS terms are density-weighted sums:
      :math:`\sigma = \sum_i d_i \sigma_i`
      (e.g. total, absorption, fission, transfer, production).
    - Named custom 1D XS are preserved and combined with the same density weighting.
    - Fission spectra and precursor yields are weighted by fissile density
      fraction so their sums remain normalized.
    - All inputs must have the same number of groups. Inputs may omit energy
      bounds; all supplied bounds must match per group, and the result keeps them.
    - CEPXS stopping power and energy-deposition responses are density-weighted
      along with the other cross sections. Particle-species energy bounds are preserved.
    - If inverse velocity is present, all inputs must have identical values.

    Examples
    --------

    >>> xs_1 = PointwiseXS()
    >>> xs_1.CreateSimpleOneGroup(sigma_t=1, c=0.5)
    >>> xs_2 = PointwiseXS()
    >>> xs_2.CreateSimpleOneGroup(sigma_t=2, c=1./3.)
    >>> combo = [
    ...     ( xs_1, 0.5 ),
    ...     ( xs_2, 3.0 )
    ... ]
    >>> xs_combined = PointwiseXS.Combine(combo)
    )",
    py::arg("combinations")
  );
  pointwise_xs.def(
    "LoadFromOpenMC",
    [](PointwiseXS& self,
       const std::string& file_name,
       const std::string& dataset_name,
       double temperature,
       const std::vector<std::string>& extra_xs_names)
    {
      self.ReplaceContents(
        PointwiseXS::LoadFromOpenMC(file_name, dataset_name, temperature, extra_xs_names));
    },
    R"(
    Load multi-group cross sections from an OpenMC cross-section file into this
    object.

    Notes
    -----
    This method mutates ``self`` by replacing its current contents.

    When the library has delayed groups, each becomes a precursor family, and the
    delayed data of a fissionable dataset is read in OpenMC's beta form (``beta``
    with ``nu-fission`` and ``chi``; used whenever ``beta`` exists) or its
    prompt/delayed form (``prompt-nu-fission``, ``delayed-nu-fission``,
    ``chi-prompt`` and ``chi-delayed``), with ``decay-rate``. Matrix and angular
    representations are not supported. Each family gets one fractional yield, its
    share of the delayed nu-fission summed over the groups; a warning is logged
    when the data give the families group-dependent shares, which this
    approximates. See the user guide section on OpenMC delayed-neutron data.
    )",
    py::arg("file_name"),
    py::arg("dataset_name"),
    py::arg("temperature"),
    py::arg("extra_xs_names") = std::vector<std::string>()
  );
  pointwise_xs.def(
    "LoadFromCEPXS",
    [](PointwiseXS& self,
       const std::string& file_name,
       int material_id,
       bool csda_format,
       const std::vector<std::string>& particle_order)
    {
      self.ReplaceContents(
        PointwiseXS::LoadFromCEPXS(file_name, material_id, csda_format, particle_order));
    },
    R"(
    Load multi-group cross sections from a CEPXS-BFP binary cross-section file.

    Parameters
    ----------
    file_name : str
        CEPXS-BFP Fortran-record binary library to load.
    material_id : int, default=0
        Material id to load from the CEPXS library.
    csda_format : bool, default=False
        Interpret the CEPXS rows using OpenSn's CSDA charged-particle convention.
        This also imports stopping power. Both formats import energy deposition
        and the custom 1D XS ``charge_deposition`` used by the
        ``csda_charge_deposition`` field function.
    particle_order : List[str], default=[]
        Particle species for each energy block in BXSLIB order. Valid entries
        are ``"photon"``, ``"electron"``, and ``"positron"``. OpenSn obtains
        block sizes from the energy resets in the file and supports at most one
        block of each type. For a single-block CSDA library, a block with
        nonzero stopping power is inferred as electrons. A single block with
        zero stopping power remains unknown so that void materials can inherit
        the problem species. Multi-block CSDA libraries require this argument.

    Notes
    -----
    Use ``csda_format=True`` together with
    ``DiscreteOrdinatesProblem(..., options={"csda_enabled": True})`` for CSDA
    charged-particle transport.

    CSDA libraries are not standard CEPXS output. Generating them requires a
    modified version of CEPXS; contact the OpenSn developers for more
    information.

    This method mutates ``self`` by replacing its current contents.
    )",
    py::arg("file_name"),
    py::arg("material_id") = 0,
    py::arg("csda_format") = false,
    py::arg("particle_order") = std::vector<std::string>()
  );
  pointwise_xs.def(
    "Scale",
    &PointwiseXS::Scale,
    R"(
    Scale the cross sections in-place.

    Notes
    -----
    Scaling does not compound. Each call scales from the original baseline data.
    Named custom 1D XS are scaled along with the standard 1D cross-section data.
    CEPXS stopping power and energy-deposition responses are also scaled;
    energy-group bounds are unchanged.
    )",
    py::arg("factor")
  );
  multigroup_xs.def_property_readonly(
    "num_groups",
    &MultiGroupXS::GetNumGroups,
    "Get number of energy groups."
  );
  multigroup_xs.def_property_readonly(
    "scattering_order",
    &MultiGroupXS::GetScatteringOrder,
    "Get Legendre scattering order."
  );
  multigroup_xs.def_property_readonly(
    "num_precursors",
    &MultiGroupXS::GetNumPrecursors,
    "Get number of precursors."
  );
  multigroup_xs.def_property_readonly(
    "is_fissionable",
    &MultiGroupXS::IsFissionable,
    "Check if the material is fissile."
  );
  multigroup_xs.def_property_readonly(
    "sigma_t",
    XSGetter(&MultiGroupXS::GetSigmaTotal),
    "Get total cross section."
  );
  multigroup_xs.def_property_readonly(
    "sigma_a",
    XSGetter(&MultiGroupXS::GetSigmaAbsorption),
    "Get absorption cross section."
  );
  multigroup_xs.def_property_readonly(
    "energy_deposition",
    XSGetter(&MultiGroupXS::GetEnergyDeposition),
    "Get energy deposition cross section."
  );
  multigroup_xs.def_property_readonly(
    "sigma_f",
    XSGetter(&MultiGroupXS::GetSigmaFission),
    "Get fission cross section."
  );
  multigroup_xs.def_property_readonly(
    "chi",
    XSGetter(&MultiGroupXS::GetChi),
    "Get neutron fission spectrum."
  );
  multigroup_xs.def_property_readonly(
    "nu_sigma_f",
    XSGetter(&MultiGroupXS::GetNuSigmaF),
    "Get neutron production due to fission."
  );
  multigroup_xs.def_property_readonly(
    "nu_prompt_sigma_f",
    XSGetter(&MultiGroupXS::GetNuPromptSigmaF),
    "Get prompt neutron production due to fission."
  );
  multigroup_xs.def_property_readonly(
    "nu_delayed_sigma_f",
    XSGetter(&MultiGroupXS::GetNuDelayedSigmaF),
    "Get delayed neutron production due to fission."
  );
  multigroup_xs.def(
    "has_custom_xs",
    &MultiGroupXS::HasCustomXS,
    "Check if a custom XS is available.",
    py::arg("name")
  );
  multigroup_xs.def(
    "get_custom_xs",
    [](const MultiGroupXS& self, const std::string& name)
    {
      const auto values = self.GetCustomXS(name);
      return SnapshotMemoryview(values);
    },
    "Get a copy of a custom XS vector.",
    py::arg("name")
  );
  multigroup_xs.def(
    "custom_xs_names",
    &MultiGroupXS::GetCustomXSNames,
    "Get a list of custom XS entries."
  );
  multigroup_xs.def_property_readonly(
    "inv_velocity",
    XSGetter(&MultiGroupXS::GetInverseVelocity),
    "Get inverse velocity."
  );
  multigroup_xs.def_property_readonly(
    "production_matrix",
    [](const MultiGroupXS& self)
    {
      const auto matrix = self.GetProductionMatrix();
      std::vector<std::vector<double>> rows;
      rows.reserve(matrix.size());
      for (std::size_t g = 0; g < matrix.size(); ++g)
      {
        const auto row = matrix[g];
        rows.emplace_back(row.begin(), row.end());
      }
      return rows;
    },
    R"(
    Get a copy of the fission production matrix, as a list of rows.

    Rows are destination groups and columns are source groups. The matrix is
    empty for a material that is not fissionable.
    )"
  );
  multigroup_xs.def(
    "GetTransferMatrix",
    [](const MultiGroupXS& self, unsigned int ell)
    {
      const auto matrix = self.GetTransferMatrix(ell);
      return SparseMatrixSnapshot{*matrix.GetPattern(), matrix.Values().ToVector()};
    },
    R"(
    Get a copy of the transfer matrix of Legendre moment ``ell``.

    Parameters
    ----------
    ell: int
        Legendre moment.

    Returns
    -------
    pyopensn.xs.SparseMatrix
    )",
    py::arg("ell")
  );
  // clang-format on
}

// Wrap the cross-section interpolators
void
WrapInterpolator(py::module& xs)
{
  // clang-format off
  // grid
  auto cartesian_grid = py::class_<CartesianGrid, std::shared_ptr<CartesianGrid>>(
    xs,
    "CartesianGrid",
    R"(
    Rectilinear grid of state points for cross-section interpolation.

    Wrapper of :cpp:class:`opensn::CartesianGrid`.
    )"
  );
  cartesian_grid.def(
    py::init(
      [](const std::vector<std::vector<double>>& grid_data)
      {
        return std::make_shared<CartesianGrid>(grid_data);
      }),
    R"(
    Construct a grid from the coordinates of each dimension.

    Parameters
    ----------
    grid_data: List[List[float]]
        One list per dimension, at most 8 dimensions. Each list holds at least
        two coordinates in strictly increasing order.
    )",
    py::arg("grid_data")
  );
  cartesian_grid.def_property_readonly(
    "shape",
    [](const CartesianGrid& self)
    {
      const auto shape = self.GetShape();
      return std::vector<std::uint32_t>(shape.begin(), shape.end());
    },
    "Get the number of coordinates in each dimension."
  );
  cartesian_grid.def(
    "GetGrid",
    [](const CartesianGrid& self, std::uint32_t d)
    {
      if (d >= self.GetShape().size())
        throw std::out_of_range("CartesianGrid.GetGrid: dimension " + std::to_string(d) +
                                " is out of range for " + std::to_string(self.GetShape().size()) +
                                " dimensions.");
      const auto points = self.GetGrid(d);
      return std::vector<double>(points.begin(), points.end());
    },
    "Get the coordinates of dimension ``d``.",
    py::arg("d")
  );
  cartesian_grid.def(
    "__repr__",
    [](const CartesianGrid& self)
    {
      std::ostringstream os;
      os << "CartesianGrid([";
      const auto shape = self.GetShape();
      for (std::uint32_t d = 0; d < shape.size(); ++d)
      {
        os << (d > 0 ? ", [" : "[");
        const auto points = self.GetGrid(d);
        for (std::size_t i = 0; i < points.size(); ++i)
          os << (i > 0 ? ", " : "") << points[i];
        os << "]";
      }
      os << "])";
      return os.str();
    }
  );

  // interpolated cross section
  auto interp_xs = py::class_<InterpXS, MultiGroupXS, std::shared_ptr<InterpXS>>(
    xs,
    "InterpXS",
    R"(
    Multi-group cross sections at one state point of an interpolator.

    Wrapper of :cpp:class:`opensn::InterpXS`. Obtain one with
    :py:meth:`pyopensn.xs.Interpolator.Evaluate`. It can be used wherever a
    :py:class:`pyopensn.xs.PointwiseXS` is accepted, such as in ``xs_map`` or as
    an input of :py:meth:`pyopensn.xs.PointwiseXS.Combine`, but it cannot be
    scaled or loaded.

    Every value is computed from the interpolator when it is read. Array
    properties such as ``sigma_t`` return read-only memoryviews of a copy of the
    values.
    )"
  );
  interp_xs.def_property_readonly(
    "state_point",
    [](const InterpXS& self)
    {
      const auto state_point = self.GetStatePoint();
      return std::vector<double>(state_point.begin(), state_point.end());
    },
    "Get the state point."
  );

  // interpolator
  auto interpolator = py::class_<Interpolator, std::shared_ptr<Interpolator>>(
    xs,
    "Interpolator",
    R"(
    Base class of the cross-section interpolators.

    Wrapper of :cpp:class:`opensn::Interpolator`. It cannot be constructed; use
    :py:class:`pyopensn.xs.LinearInterpolator`.
    )"
  );
  interpolator.def(
    "Evaluate",
    [](const std::shared_ptr<Interpolator>& self, const std::vector<double>& state)
    {
      return std::make_shared<InterpXS>(self, state);
    },
    R"(
    Return the cross sections at a state point.

    Parameters
    ----------
    state: List[float]
        The state point, one coordinate per grid dimension, inside the grid.
        A one-dimensional NumPy array is accepted.

    Returns
    -------
    pyopensn.xs.InterpXS
        Cross sections that share this interpolator.

    Raises
    ------
    ValueError
        If the state point does not have one coordinate per grid dimension.
    IndexError
        If the state point is outside the grid.
    )",
    py::arg("state")
  );

  // linear interpolator
  auto linear_interpolator =
    py::class_<LinearInterpolator, Interpolator, std::shared_ptr<LinearInterpolator>>(
    xs,
    "LinearInterpolator",
    R"(
    Multilinear interpolation of cross sections on a Cartesian grid.

    Wrapper of :cpp:class:`opensn::LinearInterpolator`.

    Every cross section is interpolated linearly between the corners of the grid
    cell that contains the state point, including the transfer and production
    matrices and the transport, diffusion, removal and within-group scattering
    values. The precursor families of the corners are kept, each yield
    multiplied by the weight of its corner, as
    :py:meth:`pyopensn.xs.PointwiseXS.Combine` does.

    The interpolator stores copies of the cross sections, so changes to them
    after construction have no effect.
    )"
  );
  linear_interpolator.def(
    py::init(
      [](const std::shared_ptr<CartesianGrid>& grid, const py::object& xs_data)
      {
        if (not grid)
          throw std::invalid_argument("LinearInterpolator: grid cannot be None.");
        const auto shape = grid->GetShape();
        const auto numpy = py::module_::import("numpy");
        const auto array = numpy.attr("asarray")(xs_data, py::arg("dtype") = "object");
        const auto array_shape = array.attr("shape").cast<std::vector<std::size_t>>();
        if (not std::equal(array_shape.begin(), array_shape.end(), shape.begin(), shape.end()))
          throw std::invalid_argument(
            "LinearInterpolator: the shape of xs_data does not match the shape of the grid.");
        std::vector<std::shared_ptr<PointwiseXS>> xs_vector;
        xs_vector.reserve(grid->GetSize());
        for (const auto& item : array.attr("ravel")("C"))
        {
          if (not py::isinstance<PointwiseXS>(item))
            throw py::type_error("LinearInterpolator: xs_data must hold PointwiseXS objects.");
          xs_vector.push_back(item.cast<std::shared_ptr<PointwiseXS>>());
        }
        return std::make_shared<LinearInterpolator>(*grid, xs_vector);
      }),
    R"(
    Construct a multilinear interpolator.

    Parameters
    ----------
    grid: pyopensn.xs.CartesianGrid
        The interpolation grid.
    xs_data: numpy.ndarray
        Array of :py:class:`pyopensn.xs.PointwiseXS` whose shape is the shape of
        ``grid``: ``xs_data[i, j, ...]`` holds the cross sections at grid point
        ``(i, j, ...)``. A nested list is accepted.

    Raises
    ------
    ValueError
        If the shapes differ, or the cross sections are not coherent: they must
        have the same groups, energy bounds, particle types, scattering order,
        number of precursors, fission flag, custom cross-section names and
        available data. Temperatures may differ. Transfer matrices may have
        different sparsity patterns.
    )",
    py::arg("grid"),
    py::arg("xs_data")
  );
  // clang-format on
}

// Wrap the cross section components of OpenSn
void
py_xs(py::module& pyopensn)
{
  py::module xs = pyopensn.def_submodule("xs", "Cross section module.");
  WrapMultiGroupXS(xs);
  WrapInterpolator(xs);
}

} // namespace opensn
