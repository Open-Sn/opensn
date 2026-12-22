// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/materials/multi_group_xs/xsfile.h"
#include <pybind11/stl.h>
#include <memory>
#include <string>
#include <vector>

#define XS_GETTER(method_name)                                                                     \
  py::cpp_function([](MultiGroupXS& self) { return convert_vector(self.method_name()); },          \
                   py::keep_alive<0, 1>())

namespace opensn
{

// Wrap multi-group cross section
void
WrapMultiGroupXS(py::module& xs)
{
  // clang-format off
  // multi-group cross section
  auto multigroup_xs = py::class_<MultiGroupXS, std::shared_ptr<MultiGroupXS>>(
    xs,
    "MultiGroupXS",
    R"(
    Multi-group cross section.

    Wrapper of :cpp:class:`opensn::MultiGroupXS`.

    The Python API currently has two types of methods:

    - Creation/loading methods such as ``CreateSimpleOneGroup``,
      ``LoadFromOpenSn``, and ``LoadFromOpenMC`` populate an existing object.
    - ``Scale`` mutates the current object.
    - ``Combine`` returns a new cross-section object and does not mutate inputs.

    After the problem is created, if you replace the contents of an assigned object with a
    creation or loading method, call :py:meth:`pyopensn.solver.LBSProblem.SetXSMap`
    on all ranks before the next accelerated solve. This rebuilds the diffusion
    operators even when the block assignments stay the same.
    )"
  );
  multigroup_xs.def(
    py::init(
      []()
      {
        return std::make_shared<MultiGroupXS>();
      }),
    "Create an empty multi-group cross section."
  );
  multigroup_xs.def(
    "CreateSimpleOneGroup",
    [](MultiGroupXS& self, double sigma_t, double c, double velocity) {
      self.ReplaceContents(MultiGroupXS::CreateSimpleOneGroup(sigma_t, c, velocity));
    },
    R"(
    Populate this object with a one-group cross section. All inputs must be finite.

    Parameters
    ----------
    sigma_t: float
        Non-negative total cross section.
    c: float
        Non-negative scattering ratio. Ratios greater than one represent net particle production
        in the transfer cross section.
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
  multigroup_xs.def(
    "LoadFromOpenSn",
    [](MultiGroupXS& self, const std::string& file_name)
    {
      self.ReplaceContents(MultiGroupXS::LoadFromOpenSn(file_name));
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
  multigroup_xs.def_static(
    "Combine",
    &MultiGroupXS::Combine,
    R"(
    Return a new combined cross-section.

    Parameters
    ----------

    combinations: List[Tuple[pyopensn.xs.MultiGroupXS, float]]
        List of non-null cross sections paired with finite density weights.
        The density values are linear weights used to combine raw cross sections.

    Returns
    -------
    pyopensn.xs.MultiGroupXS
        A new combined cross-section object. The input cross sections are not
        modified.

    Notes
    -----
    Let :math:`d_i` be the supplied density for cross section :math:`i`.

    - Raw XS terms are density-weighted sums:
      :math:`\sigma = \sum_i d_i \sigma_i`
      (e.g. total, absorption, transfer).
    - If the density weights of the fissionable inputs sum to less than
      :math:`10^{-12}`, the mixture is nonfissionable and omits fission
      and precursor data. At or above this cutoff, fission cross sections
      and production matrices use the same linear weights as the total.
      If any fissionable input supplies precursor data in this case, all
      fissionable inputs must supply them, including those with zero weight.
    - Named custom 1D XS are preserved and combined with the same density weighting.
    - Fission spectra and precursor yields are weighted by fissile density
      fraction. If any fissionable input with nonzero weight lacks a total
      spectrum, the result has an empty ``chi``.
    - All inputs must have the same number of groups. Inputs may omit energy
      bounds; all supplied bounds must match per group, and the result keeps them.
    - CEPXS stopping power and energy-deposition responses are density-weighted
      along with the other cross sections. Particle-species energy bounds are preserved.
    - If inverse velocity is present, all inputs must have identical values.
    - Particle types merge per group: an input without particle types, or with
      an unknown entry, takes the species of the other inputs, and different
      known species of a group raise an error. When the result has particle
      types, an input without them that has a nonzero zeroth-moment transfer
      between groups of different species raises an error, whether its
      absorption was given or inferred: an absorption inferred without particle
      types subtracts such a transfer as scattering, where the combined species
      make it a loss of the sending species. The combined fission data must
      also vanish outside the neutron groups, as for an input with particle
      types, so an input without them may have fission data in neutron groups
      only; otherwise an error is raised. The absorption cross sections are
      combined as given, not inferred again.

    Examples
    --------

    >>> xs_1 = MultiGroupXS()
    >>> xs_1.CreateSimpleOneGroup(sigma_t=1, c=0.5)
    >>> xs_2 = MultiGroupXS()
    >>> xs_2.CreateSimpleOneGroup(sigma_t=2, c=1./3.)
    >>> combo = [
    ...     ( xs_1, 0.5 ),
    ...     ( xs_2, 3.0 )
    ... ]
    >>> xs_combined = MultiGroupXS.Combine(combo)
    )",
    py::arg("combinations")
  );
  multigroup_xs.def(
    "LoadFromOpenMC",
    [](MultiGroupXS& self,
       const std::string& file_name,
       const std::string& dataset_name,
       double temperature,
       const std::vector<std::string>& extra_xs_names,
       const std::vector<std::string>& particle_types)
    {
      self.ReplaceContents(MultiGroupXS::LoadFromOpenMC(
        file_name, dataset_name, temperature, extra_xs_names, particle_types));
    },
    R"(
    Load multi-group cross sections from an OpenMC cross-section file into this
    object.

    Parameters
    ----------
    file_name : str
        OpenMC multi-group library (HDF5) to load.
    dataset_name : str
        Name of the cross-section dataset in the library.
    temperature : float
        Temperature of the data to load, in K.
    extra_xs_names : List[str], default=[]
        Names of additional one-dimensional datasets to load as custom cross
        sections.
    particle_types : List[str], default=[]
        Particle species of each group, one entry per group. Valid entries are
        ``"neutron"``, ``"photon"``, ``"electron"``, and ``"positron"``. The
        absorption cross section is then inferred from the transfers to groups
        of the same species only, and fission data must vanish outside the
        neutron groups. When empty, the groups have no particle types and the
        absorption is inferred from all transfers. A wrong number of entries,
        an unknown name, or fission data outside the neutron groups raises
        ``ValueError``.

    Notes
    -----
    This method mutates ``self`` by replacing its current contents.

    OpenMC absorption data are not read; the absorption is inferred from the
    total cross section and the zeroth-moment transfers.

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
    py::arg("extra_xs_names") = std::vector<std::string>(),
    py::arg("particle_types") = std::vector<std::string>()
  );
  multigroup_xs.def(
    "LoadFromCEPXS",
    [](MultiGroupXS& self,
       const std::string& file_name,
       int material_id,
       bool csda_format,
       const std::vector<std::string>& particle_order)
    {
      self.ReplaceContents(
        MultiGroupXS::LoadFromCEPXS(file_name, material_id, csda_format, particle_order));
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
  multigroup_xs.def(
    "LoadFromRadiant",
    [](MultiGroupXS& self, const std::string& file_name, int material_id)
    {
      self.ReplaceContents(MultiGroupXS::LoadFromRadiant(file_name, material_id));
    },
    R"(
    Load multi-group cross sections from an FMAC-M file written by Radiant.jl.

    Parameters
    ----------
    file_name : str
        FMAC-M text library written by Radiant's ``Cross_Sections.write``.
    material_id : int, default=0
        Zero-based index of the material to load from the library.

    Notes
    -----
    The particle species of each group comes from the particle names in the
    file. Each species keeps its own energy group structure, including its
    maximum energy and cutoff. Values are macroscopic at the material density
    used by Radiant, so combine or scale them with a factor of 1 for that
    density.

    The method imports total and transfer cross sections and, when the
    library contains them, energy deposition and the custom 1D XS
    ``charge_deposition``. Absorption is derived from the total and transfer
    cross sections.

    Charged-particle libraries for CSDA transport must be produced in
    Radiant's OpenSn CSDA mode with ``Cross_Sections.set_opensn_csda(true)``.
    That mode writes group-averaged restricted stopping powers, omits
    momentum transfer, and leaves the continuous slowing-down contributions
    out of the energy and charge deposition data because OpenSn computes
    them. OpenSn rejects libraries with momentum transfer, and libraries
    with stopping powers but no group-averaged stopping powers. The OpenSn
    CSDA mode is available in a modified version of Radiant. Contact the
    OpenSn developers for more information.

    Libraries produced in Radiant's OpenSn CSDA mode store reals with 17
    significant digits, which reproduce Radiant's double-precision values.
    Standard Radiant libraries store six significant digits. That rounding
    can shift the absorption derived from large total cross sections by
    about 1 cm^-1.

    This method mutates ``self`` by replacing its current contents.

    Raises
    ------
    RuntimeError
        If the file cannot be read, or its content is malformed or not
        supported.
    ValueError
        If ``material_id`` is out of range.
    )",
    py::arg("file_name"),
    py::arg("material_id") = 0
  );
  multigroup_xs.def(
    "Scale",
    &MultiGroupXS::Scale,
    R"(
    Scale the cross sections in-place by a finite, non-negative factor.

    Notes
    -----
    Scaling does not compound. Each call scales from the original baseline data.
    Named custom 1D XS are scaled along with the standard 1D cross-section data.
    CEPXS stopping power and energy-deposition responses are also scaled;
    energy-group bounds are unchanged.

    Scaling does not rebuild diffusion operators. If you scale an assigned object
    after the problem is created, call :py:meth:`pyopensn.solver.LBSProblem.SetXSMap` with
    the updated map on all ranks before the next accelerated solve.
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
  multigroup_xs.def(
    "GetScaleFactor",
    &MultiGroupXS::GetScaleFactor,
    "Get the scaling factor."
  );
  multigroup_xs.def_property_readonly(
    "sigma_t",
    XS_GETTER(GetSigmaTotal),
    "Get total cross section."
  );
  multigroup_xs.def_property_readonly(
    "sigma_a",
    XS_GETTER(GetSigmaAbsorption),
    "Get absorption cross section."
  );
  multigroup_xs.def_property_readonly(
    "particle_types",
    [](const MultiGroupXS& self)
    {
      std::vector<std::string> names;
      names.reserve(self.GetParticleTypes().size());
      for (const auto type : self.GetParticleTypes())
        names.push_back(ParticleTypeName(type));
      return names;
    },
    R"(
    Get the particle species of each group as a list of names: ``"neutron"``,
    ``"photon"``, ``"electron"``, ``"positron"``, or ``"unknown"`` for a group
    whose species could not be inferred. The list is empty when the cross
    sections have no particle types. A list whose entries are all ``"unknown"``,
    such as that of a CEPXS library loaded without ``particle_order``, means the
    same as an empty list: the groups have no known species.
    )"
  );
  multigroup_xs.def_property_readonly(
    "energy_deposition",
    XS_GETTER(GetEnergyDeposition),
    "Get energy deposition cross section."
  );
  multigroup_xs.def_property_readonly(
    "sigma_f",
    XS_GETTER(GetSigmaFission),
    "Get fission cross section."
  );
  multigroup_xs.def_property_readonly(
    "chi",
    XS_GETTER(GetChi),
    "Get the total neutron fission spectrum, or an empty vector if unavailable."
  );
  multigroup_xs.def_property_readonly(
    "nu_sigma_f",
    XS_GETTER(GetNuSigmaF),
    "Get neutron production due to fission."
  );
  multigroup_xs.def_property_readonly(
    "nu_prompt_sigma_f",
    XS_GETTER(GetNuPromptSigmaF),
    "Get prompt neutron production due to fission."
  );
  multigroup_xs.def_property_readonly(
    "nu_delayed_sigma_f",
    XS_GETTER(GetNuDelayedSigmaF),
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
    [](MultiGroupXS& self, const std::string& name)
    { return convert_vector(self.GetCustomXS(name)); },
    "Get a custom XS vector.",
    py::arg("name")
  );
  multigroup_xs.def(
    "custom_xs_names",
    &MultiGroupXS::GetCustomXSNames,
    "Get a list of custom XS entries."
  );
  multigroup_xs.def_property_readonly(
    "inv_velocity",
    XS_GETTER(GetInverseVelocity),
    "Get inverse velocity."
  );
  // clang-format on
}

// Wrap the cross section components of OpenSn
void
py_xs(py::module& pyopensn)
{
  py::module xs = pyopensn.def_submodule("xs", "Cross section module.");
  WrapMultiGroupXS(xs);
}

} // namespace opensn
