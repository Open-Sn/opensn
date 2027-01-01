// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/steady_state_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/volumetric_source/volumetric_source.h"
#include "framework/field_functions/field_function_grid_based.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/logical_volume/rpp_logical_volume.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include "framework/utils/collective_error.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

constexpr auto N = ParticleType::NEUTRON;
constexpr auto P = ParticleType::PHOTON;
constexpr auto E = ParticleType::ELECTRON;
constexpr auto U = ParticleType::UNKNOWN;

/// A transfer of a moment as (moment, from group, to group, value).
using Transfer = std::tuple<unsigned int, unsigned int, unsigned int, double>;

/// The cross sections that `read` loads from a new file of this rank in the temporary directory,
/// named after `stem` and with `extension`, into which `write` wrote. The file is removed. Throws
/// when the file cannot be written. Not collective.
template <typename Write, typename Read>
std::shared_ptr<MultiGroupXS>
ThroughTemporaryFile(const std::string& stem,
                     const std::string& extension,
                     const Write& write,
                     const Read& read)
{
  static int counter = 0;
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    (stem + "_r" + std::to_string(mpi_comm.rank()) + "_" + std::to_string(now) +
                     "_" + std::to_string(counter++) + extension);
  try
  {
    {
      std::ofstream out(path, std::ios::binary);
      write(out);
      out.close();
      if (out.fail())
        throw std::runtime_error("failed to write \"" + path.string() + "\"");
    }
    auto xs = std::make_shared<MultiGroupXS>(read(path.string()));
    std::filesystem::remove(path);
    return xs;
  }
  catch (...)
  {
    std::error_code error;
    std::filesystem::remove(path, error);
    throw;
  }
}

/// Loads a native file with the given total cross sections, transfers and species (none when
/// empty), followed by the sections in `extra`. SIGMA_A is given, so no absorption is inferred.
/// Without transfers the file has no transfer section. Each rank writes and reads a file of its
/// own. Collective: a failure on any rank, such as a file that cannot be written, is raised on
/// every rank, so that no rank goes on alone into the collective construction of a problem.
std::shared_ptr<MultiGroupXS>
Load(const std::vector<double>& sigma_t,
     const std::vector<Transfer>& transfers,
     const std::vector<std::string>& species,
     const std::string& extra = "")
{
  unsigned int moments = 1;
  for (const auto& [ell, from, to, value] : transfers)
    moments = std::max(moments, ell + 1);
  std::ostringstream text;
  text << "NUM_GROUPS " << sigma_t.size() << "\nNUM_MOMENTS " << moments << "\n";
  if (not species.empty())
  {
    text << "PARTICLE_TYPES_BEGIN\n";
    for (size_t g = 0; g < species.size(); ++g)
      text << g << " " << species[g] << "\n";
    text << "PARTICLE_TYPES_END\n";
  }
  text << "SIGMA_T_BEGIN\n";
  for (size_t g = 0; g < sigma_t.size(); ++g)
    text << g << " " << sigma_t[g] << "\n";
  text << "SIGMA_T_END\nSIGMA_A_BEGIN\n";
  for (size_t g = 0; g < sigma_t.size(); ++g)
    text << g << " " << 0.5 * sigma_t[g] << "\n";
  text << "SIGMA_A_END\n";
  if (not transfers.empty())
  {
    text << "TRANSFER_MOMENTS_BEGIN\n";
    for (const auto& [ell, from, to, value] : transfers)
      text << "M_GFROM_GTO_VAL " << ell << " " << from << " " << to << " " << value << "\n";
    text << "TRANSFER_MOMENTS_END\n";
  }
  text << extra;

  std::shared_ptr<MultiGroupXS> xs;
  RunWithCollectiveErrors(
    [&]
    {
      xs = ThroughTemporaryFile(
        "opensn_species_map",
        ".xs",
        [&](std::ostream& out) { out << text.str(); },
        [](const std::string& path) { return MultiGroupXS::LoadFromOpenSn(path); });
    });
  return xs;
}

const std::vector<double> kSigmaT2 = {1.0, 0.5};

/// Two groups, a neutron and a photon group, with the transfer 0 -> 1.
std::shared_ptr<MultiGroupXS>
NP()
{
  return Load(kSigmaT2, {{0, 0, 0, 0.5}, {0, 0, 1, 0.25}}, {"neutron", "photon"});
}

/// The same data without species.
std::shared_ptr<MultiGroupXS>
Untyped(const std::vector<Transfer>& transfers)
{
  return Load(kSigmaT2, transfers, {});
}

std::string
CEPXSAsset(const std::string& name)
{
  return (std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "xs" / name).string();
}

/// The CEPXS library `name` of the test assets, loaded by MultiGroupXS::LoadFromCEPXS with
/// `csda_format` and `particle_order`. Collective: a failure on any rank, such as a library that
/// cannot be read, is raised on every rank, so that no rank goes on alone into a collective step.
std::shared_ptr<MultiGroupXS>
LoadCEPXSAsset(const std::string& name,
               const bool csda_format,
               const std::vector<std::string>& particle_order)
{
  std::shared_ptr<MultiGroupXS> xs;
  RunWithCollectiveErrors(
    [&]
    {
      xs = std::make_shared<MultiGroupXS>(
        MultiGroupXS::LoadFromCEPXS(CEPXSAsset(name), 0, csda_format, particle_order));
    });
  return xs;
}

/// The cross sections without the transfers from groups num_groups and above into groups below
/// num_groups, which a problem of num_groups groups refuses: exported to the native format, those
/// transfer lines removed, and reloaded. The particle types of every group are kept. The export
/// must be read to its end and hold a complete transfer section, at least one removed transfer
/// must be nonzero, and the rewritten file must be written. Every transfer matrix of the result
/// must equal that of `xs` with the removed transfers zero. So an export that is truncated, or
/// that lacks the transfers to remove or any other, is refused instead of passing unchanged. Each
/// rank writes and reads a file of its own. Collective, as Load.
std::shared_ptr<MultiGroupXS>
WithoutOmittedGroupSources(const MultiGroupXS& xs, const unsigned int num_groups)
{
  std::shared_ptr<MultiGroupXS> reloaded;
  RunWithCollectiveErrors(
    [&]
    {
      static int counter = 0;
      const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
      const auto path = std::filesystem::temp_directory_path() /
                        ("opensn_species_map_export_r" + std::to_string(mpi_comm.rank()) + "_" +
                         std::to_string(now) + "_" + std::to_string(counter++) + ".xs");
      try
      {
        xs.ExportToOpenSnXSFile(path.string());
        std::ostringstream kept;
        {
          std::ifstream in(path);
          if (not in.is_open())
            throw std::runtime_error("failed to open the export \"" + path.string() + "\"");
          bool begun = false, ended = false;
          size_t removed = 0;
          std::string line;
          while (std::getline(in, line))
          {
            std::istringstream words(line);
            std::string token;
            words >> token;
            begun = begun or token == "TRANSFER_MOMENTS_BEGIN";
            ended = ended or (begun and token == "TRANSFER_MOMENTS_END");
            unsigned int ell = 0, from = 0, to = 0;
            double value = 0.0;
            if (token == "M_GFROM_GTO_VAL" and (words >> ell >> from >> to >> value) and
                from >= num_groups and to < num_groups)
            {
              if (value != 0.0)
                ++removed;
              continue;
            }
            kept << line << "\n";
          }
          if (in.bad() or not in.eof())
            throw std::runtime_error("failed to read the export \"" + path.string() + "\"");
          if (not ended)
            throw std::runtime_error("the export \"" + path.string() +
                                     "\" has no complete transfer section");
          if (removed == 0)
            throw std::runtime_error(
              "the export \"" + path.string() + "\" has no nonzero transfer from a group of " +
              std::to_string(num_groups) + " or above into a lower group to remove");
        }
        {
          std::ofstream out(path);
          out << kept.str();
          out.close();
          if (out.fail())
            throw std::runtime_error("failed to write \"" + path.string() + "\"");
        }
        reloaded = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
        std::filesystem::remove(path);

        // Every entry of either matrix, at its value in `xs`, or zero where it was removed.
        const auto& source = xs.GetTransferMatrices(false);
        const auto& result = reloaded->GetTransferMatrices(false);
        if (result.size() != source.size())
          throw std::runtime_error("the reload has " + std::to_string(result.size()) +
                                   " transfer moments, not " + std::to_string(source.size()));
        for (size_t ell = 0; ell < source.size(); ++ell)
        {
          if (result[ell].GetNumRows() != source[ell].GetNumRows() or
              result[ell].GetNumCols() != source[ell].GetNumCols())
            throw std::runtime_error("the reloaded transfer matrix of moment " +
                                     std::to_string(ell) + " has another size");
          for (const auto* matrix : {&source[ell], &result[ell]})
            for (size_t to = 0; to < matrix->rowI_indices.size(); ++to)
              for (const auto from : matrix->rowI_indices[to])
              {
                const double expected =
                  from >= num_groups and to < num_groups ? 0.0 : source[ell].GetValueIJ(to, from);
                const double found = result[ell].GetValueIJ(to, from);
                if (found != expected)
                {
                  std::ostringstream message;
                  message << std::setprecision(std::numeric_limits<double>::max_digits10)
                          << "the reloaded transfer of moment " << ell << " from group " << from
                          << " to group " << to << " is " << found << ", not " << expected;
                  throw std::runtime_error(message.str());
                }
              }
        }
      }
      catch (...)
      {
        std::error_code error;
        std::filesystem::remove(path, error);
        throw;
      }
    });
  return reloaded;
}

/// The message of the std::invalid_argument that `f` throws; fails the test when it throws none.
template <typename F>
std::string
InvalidArgument(const F& f)
{
  try
  {
    f();
  }
  catch (const std::invalid_argument& err)
  {
    return err.what();
  }
  ADD_FAILURE() << "no std::invalid_argument thrown";
  return "";
}

/// The message of the exception that `f` throws, or "" when it throws none. Not collective.
template <typename F>
std::string
ErrorOf(const F& f)
{
  try
  {
    f();
  }
  catch (const std::exception& err)
  {
    return err.what();
  }
  return "";
}

/// Whether `ok` holds on every rank. Collective: a fatal assertion on it is taken by every rank or
/// by none, so that no rank leaves the test while the others go on into a collective call.
bool
OnEveryRank(const bool ok)
{
  int every = ok ? 1 : 0;
  mpi_comm.all_reduce(every, mpi::op::min<int>());
  return every == 1;
}

/// Whether `text` is the same on every rank. Collective.
bool
SameOnEveryRank(const std::string& text)
{
  std::string first = text;
  int length = static_cast<int>(first.size());
  mpi_comm.broadcast(length, 0);
  first.resize(length);
  mpi_comm.broadcast(first.data(), length, 0);
  return OnEveryRank(first == text);
}

/// The parameters of a two-block 2D problem of num_groups groups with the given cross sections on
/// blocks 0 and 1, with CSDA when `csda` is true.
ParameterBlock
ProblemParams(const std::shared_ptr<MultiGroupXS>& left,
              const std::shared_ptr<MultiGroupXS>& right,
              const int num_groups = 2,
              const bool csda = false)
{
  auto grid = BuildSquareMesh(1.0, 4, 0.0);
  grid->SetUniformBlockID(0);
  ParameterBlock right_half;
  right_half.AddParameter("xmin", 0.5);
  right_half.AddParameter("xmax", 1.0);
  right_half.AddParameter("infy", true);
  right_half.AddParameter("infz", true);
  grid->SetBlockIDFromLogicalVolume(*RPPLogicalVolume::Create(right_half), 1, true);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, num_groups - 1}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature2DXY>(2, 4, 0)));
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock xs_map("xs_map");
  for (int block = 0; block < 2; ++block)
  {
    ParameterBlock entry(std::to_string(block));
    entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{block}));
    entry.AddParameter("xs", block == 0 ? left : right);
    xs_map.AddParameter(entry);
  }
  xs_map.ChangeToArray();
  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", num_groups);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  if (csda)
  {
    ParameterBlock options("options");
    options.AddParameter("csda_enabled", true);
    params.AddParameter(options);
  }
  return params;
}

/// The problem of ProblemParams.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::shared_ptr<MultiGroupXS>& left,
            const std::shared_ptr<MultiGroupXS>& right,
            const int num_groups = 2,
            const bool csda = false)
{
  return DiscreteOrdinatesProblem::Create(ProblemParams(left, right, num_groups, csda));
}

/// A problem that can be constructed without being built, so that its materials are not
/// initialized, and whose particle species map can be replaced.
class SpeciesMapProblem : public DiscreteOrdinatesProblem
{
public:
  /// Constructed only: the constructor parses the input and does not initialize the materials.
  static std::shared_ptr<SpeciesMapProblem> Construct(const ParameterBlock& params)
  {
    return std::shared_ptr<SpeciesMapProblem>(new SpeciesMapProblem(
      MakeInputParameters<DiscreteOrdinatesProblem>("DiscreteOrdinatesProblem", params)));
  }

  /// Constructed and built, as by DiscreteOrdinatesProblem::Create.
  static std::shared_ptr<SpeciesMapProblem> Create(const ParameterBlock& params)
  {
    return Build(Construct(params));
  }

  void SetParticleTypes(const std::vector<ParticleType>& particle_types)
  {
    particle_types_ = particle_types;
  }

private:
  explicit SpeciesMapProblem(const InputParameters& params) : DiscreteOrdinatesProblem(params) {}
};

} // namespace

TEST(ParticleSpeciesMapTest, MergesTheMaterials)
{
  const auto np = NP();
  const auto untyped = Untyped({{0, 0, 0, 0.5}});

  // No material with species: every group unknown.
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({}, 2), (std::vector<ParticleType>{U, U}));
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, untyped}, {1, untyped}}, 2),
            (std::vector<ParticleType>{U, U}));

  // A material without species takes the species of the others, whatever the block order.
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, untyped}, {1, np}}, 2),
            (std::vector<ParticleType>{N, P}));
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, np}, {5, untyped}}, 2),
            (std::vector<ParticleType>{N, P}));
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, np}, {1, np}, {2, np}}, 2),
            (std::vector<ParticleType>{N, P}));

  // A library whose species are all unknown has no species: it neither sets nor conflicts, even
  // with fewer simulated groups than it has.
  const auto unknown = LoadCEPXSAsset("Cu_40ge_40gp_p15_CEPXS_standard.bxslib", false, {});
  ASSERT_TRUE(OnEveryRank(unknown->GetParticleTypes().size() == 80U))
    << unknown->GetParticleTypes().size() << " entries";
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, unknown}}, 80),
            (std::vector<ParticleType>(80, U)));
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, unknown}}, 40),
            (std::vector<ParticleType>(40, U)));
  const auto labeled =
    LoadCEPXSAsset("Cu_40ge_40gp_p15_CEPXS_standard.bxslib", false, {"electron", "photon"});
  std::vector<ParticleType> ep(40, E);
  ep.resize(80, P);
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, unknown}, {1, labeled}}, 80), ep);
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, labeled}, {1, unknown}}, 80), ep);
}

TEST(ParticleSpeciesMapTest, RefusesConflictingSpecies)
{
  const auto np = NP();
  const auto pn = Load(kSigmaT2, {{0, 0, 0, 0.5}}, {"photon", "neutron"});
  const auto nn = Load(kSigmaT2, {{0, 0, 0, 0.5}}, {"neutron", "neutron"});
  const auto untyped = Untyped({{0, 0, 0, 0.5}});

  // The first conflicting group, naming the blocks that set its species. The later material
  // conflicts with the species the earlier one set.
  EXPECT_TRUE(InvalidArgument([&] { LBSProblem::ResolveParticleTypes({{0, np}, {2, pn}}, 2); })
                .ends_with("Materials assign conflicting particle species to group 0: neutron on "
                           "block 0 and photon on block 2."));
  EXPECT_TRUE(
    InvalidArgument([&] { LBSProblem::ResolveParticleTypes({{1, untyped}, {3, np}, {7, nn}}, 2); })
      .ends_with("Materials assign conflicting particle species to group 1: photon on block 3 "
                 "and neutron on block 7."));
  EXPECT_TRUE(
    InvalidArgument([&] { LBSProblem::ResolveParticleTypes({{0, nn}, {1, np}, {2, np}}, 2); })
      .ends_with("group 1: neutron on block 0 and photon on block 1."));

  // A material with species needs one per simulated group: fewer entries are refused. More
  // entries are not (see MapUsesTheFirstNumGroupsEntries).
  EXPECT_TRUE(InvalidArgument([&] { LBSProblem::ResolveParticleTypes({{0, untyped}, {4, np}}, 3); })
                .ends_with("Material on block 4: particle types are incompatible with the "
                           "configured number of groups (2 entries for 3 groups)."));
  // An untyped or all-unknown material with fewer groups is not judged here.
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, untyped}}, 3),
            (std::vector<ParticleType>{U, U, U}));
}

TEST(ParticleSpeciesMapTest, MapUsesTheFirstNumGroupsEntries)
{
  const auto np = NP();
  // Four groups, neutron, neutron, photon, photon, without transfers between species.
  const auto nnpp = Load({1.0, 0.5, 0.25, 0.125},
                         {{0, 0, 0, 0.5}, {0, 0, 1, 0.125}, {0, 2, 2, 0.0625}, {0, 2, 3, 0.03125}},
                         {"neutron", "neutron", "photon", "photon"});

  // The map is resolved from the first num_groups entries of each material; the others are
  // ignored, also where they would conflict.
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{4, np}}, 1), (std::vector<ParticleType>{N}));
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, nnpp}}, 2), (std::vector<ParticleType>{N, N}));
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, nnpp}}, 3), (std::vector<ParticleType>{N, N, P}));
  EXPECT_EQ(LBSProblem::ResolveParticleTypes({{0, nnpp}, {1, np}}, 1),
            (std::vector<ParticleType>{N}));
  EXPECT_TRUE(InvalidArgument([&] { LBSProblem::ResolveParticleTypes({{0, nnpp}, {1, np}}, 2); })
                .ends_with("group 1: neutron on block 0 and photon on block 1."));

  // A problem with fewer groups than a typed material builds, with the first entries as its map.
  {
    const auto problem = MakeProblem(nnpp, nnpp);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{N, N}));
  }
  {
    const auto problem = MakeProblem(nnpp, nnpp, 3);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{N, N, P}));
  }
  {
    // An untyped material may transfer across species beyond the simulated groups. (Not from an
    // omitted group into a simulated one, which the problem refuses for any material.)
    const auto untyped =
      Load({1.0, 0.5, 0.25, 0.125},
           {{0, 0, 0, 0.5}, {0, 1, 1, 0.25}, {0, 1, 3, 0.125}, {0, 3, 2, 0.0625}},
           {});
    const auto problem = MakeProblem(np, untyped);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{N, P}));
  }
  {
    const auto message = InvalidArgument([&] { MakeProblem(nnpp, np); });
    EXPECT_TRUE(message.find("Materials assign conflicting particle species to group 1: neutron "
                             "on block 0 and photon on block 1.") != std::string::npos)
      << message;
  }

  // A labeled CEPXS library of 40 electron and 40 photon groups in a 40-group problem without
  // CSDA: every simulated group is an electron group. The photon groups of the library feed the
  // electron groups, which a 40-group problem refuses, so those transfers are removed; the 80
  // particle types stay.
  {
    const auto labeled = WithoutOmittedGroupSources(
      *LoadCEPXSAsset("Cu_40ge_40gp_p15_CEPXS_standard.bxslib", false, {"electron", "photon"}), 40);
    std::vector<ParticleType> ep(40, E);
    ep.resize(80, P);
    ASSERT_TRUE(OnEveryRank(labeled->GetParticleTypes() == ep));
    const auto problem = MakeProblem(labeled, labeled, 40);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>(40, E)));
    // The rewrite refuses cross sections whose photon groups feed no electron group, on every
    // rank, so it cannot pass without removing a transfer.
    try
    {
      WithoutOmittedGroupSources(*labeled, 40);
      ADD_FAILURE() << "the rewrite accepted cross sections without a transfer to remove";
    }
    catch (const std::runtime_error& err)
    {
      EXPECT_NE(
        std::string(err.what())
          .find("has no nonzero transfer from a group of 40 or above into a lower group to remove"),
        std::string::npos)
        << err.what();
    }
  }
}

TEST(ParticleSpeciesMapTest, FewerGroupsGiveTheGroupCountErrorOnly)
{
  const auto np = NP();
  for (const auto& right : {np, Untyped({{0, 0, 0, 0.5}, {0, 0, 1, 0.25}})})
  {
    const auto message = InvalidArgument([&] { MakeProblem(np, right, 3); });
    EXPECT_TRUE(message.find("Cross-sections for block \"0\" have fewer groups (2) than the "
                             "simulation (3).") != std::string::npos)
      << message;
    EXPECT_EQ(message.find("particle types"), std::string::npos) << message;
    EXPECT_EQ(message.find("particle species"), std::string::npos) << message;
  }
}

TEST(ParticleSpeciesMapTest, CSDARefusesParticleTypesOfAnotherGroupCount)
{
  const std::string csda_message =
    "CSDA particle metadata is incompatible with the configured number of groups.";
  // A labeled CSDA library, and an unlabeled standard library (two particle blocks, so every entry
  // is unknown; a multi-block CSDA library needs particle_order). Both have 80 groups.
  for (const auto& [name, csda_format, order] :
       std::vector<std::tuple<std::string, bool, std::vector<std::string>>>{
         {"Cu_40ge_40gp_p15_CEPXS_CSDA.bxslib", true, {"electron", "photon"}},
         {"Cu_40ge_40gp_p15_CEPXS_standard.bxslib", false, {}}})
  {
    SCOPED_TRACE(name);
    const auto xs = LoadCEPXSAsset(name, csda_format, order);
    ASSERT_TRUE(OnEveryRank(xs->GetParticleTypes().size() == 80U))
      << xs->GetParticleTypes().size() << " entries";
    {
      const auto message = InvalidArgument([&] { MakeProblem(xs, xs, 40, true); });
      EXPECT_TRUE(message.find(csda_message) != std::string::npos) << message;
    }
    // Not without CSDA, and not with the library's own number of groups. Without CSDA the
    // 40-group problem is refused only because the omitted photon groups feed the electron groups.
    {
      const auto message = InvalidArgument([&] { MakeProblem(xs, xs, 40, false); });
      EXPECT_EQ(message.find(csda_message), std::string::npos) << message;
      EXPECT_EQ(message.find("CSDA"), std::string::npos) << message;
      EXPECT_TRUE(message.find("which the simulation omits, into simulated group") !=
                  std::string::npos)
        << message;
    }
    // Without those transfers the labeled library, with its 80 particle types, builds without
    // CSDA. (The native copy has no stopping power, so it cannot stand in for the CSDA case.)
    if (not order.empty())
    {
      const auto fed_by_none = WithoutOmittedGroupSources(*xs, 40);
      ASSERT_TRUE(OnEveryRank(fed_by_none->GetParticleTypes() == xs->GetParticleTypes()));
      EXPECT_NO_THROW(MakeProblem(fed_by_none, fed_by_none, 40, false));
    }
    // With the library's own number of groups the CSDA metadata fits: the labeled CSDA library
    // builds, and the unlabeled standard library, without stopping powers, is refused for that.
    if (csda_format)
      EXPECT_NO_THROW(MakeProblem(xs, xs, 80, true));
    else
    {
      const auto message = InvalidArgument([&] { MakeProblem(xs, xs, 80, true); });
      EXPECT_EQ(message.find(csda_message), std::string::npos) << message;
      EXPECT_NE(message.find("CSDA requires at least one charged-particle group with nonzero "
                             "stopping power."),
                std::string::npos)
        << message;
    }
  }
}

TEST(ParticleSpeciesMapTest, RefusesUntypedMaterialsTransferringAcrossSpecies)
{
  const auto np = NP();
  const std::vector<ParticleType> map = {N, P};

  // An untyped material whose moment-0 transfer crosses the map's species.
  EXPECT_TRUE(InvalidArgument(
                [&]
                {
                  LBSProblem::CheckUntypedMaterials(
                    {{0, np}, {3, Untyped({{0, 0, 0, 0.5}, {0, 0, 1, 0.25}})}}, map);
                })
                .ends_with("Material on block 3 has no particle types but transfers between "
                           "neutron and photon groups (from group 0 to group 1); label it."));
  EXPECT_TRUE(
    InvalidArgument(
      [&] { LBSProblem::CheckUntypedMaterials({{0, np}, {1, Untyped({{0, 1, 0, 0.125}})}}, map); })
      .ends_with("transfers between photon and neutron groups (from group 1 to group "
                 "0); label it."));
  // A negative entry crosses too.
  EXPECT_FALSE(
    InvalidArgument([&]
                    { LBSProblem::CheckUntypedMaterials({{1, Untyped({{0, 0, 1, -0.25}})}}, map); })
      .empty());

  // The first crossing in (from group, to group) order is named.
  {
    const auto four = Load(
      {1.0, 1.0, 1.0, 1.0}, {{0, 3, 1, 0.1}, {0, 1, 3, 0.1}, {0, 1, 2, 0.1}, {0, 0, 0, 0.5}}, {});
    const auto message =
      InvalidArgument([&] { LBSProblem::CheckUntypedMaterials({{2, four}}, {N, N, P, P}); });
    EXPECT_TRUE(message.ends_with("(from group 1 to group 2); label it.")) << message;
  }

  // Accepted: same-species transfers, a crossing written as an explicit 0.0, a crossing in
  // moment 1 only, a pure absorber, typed materials, and any untyped problem.
  for (const auto& transfers :
       std::vector<std::vector<Transfer>>{{{0, 0, 0, 0.5}, {0, 1, 1, 0.25}},
                                          {{0, 0, 0, 0.5}, {0, 0, 1, 0.0}, {0, 1, 0, -0.0}},
                                          {{0, 0, 0, 0.5}, {1, 0, 1, 0.25}, {1, 1, 0, 0.125}},
                                          {}})
  {
    SCOPED_TRACE(transfers.size());
    EXPECT_NO_THROW(LBSProblem::CheckUntypedMaterials({{0, np}, {1, Untyped(transfers)}}, map));
  }
  EXPECT_NO_THROW(LBSProblem::CheckUntypedMaterials({{0, np}, {1, NP()}}, map));
  EXPECT_NO_THROW(LBSProblem::CheckUntypedMaterials(
    {{0, Untyped({{0, 0, 1, 0.25}})}, {1, Untyped({{0, 1, 0, 0.25}})}}, {U, U}));
  // Moment 0 decides even when moment 1 has no crossing.
  const BlockID2XSMap moment_zero = {{1, Untyped({{0, 0, 1, 0.25}, {1, 0, 0, 0.125}})}};
  EXPECT_THROW(LBSProblem::CheckUntypedMaterials(moment_zero, map), std::invalid_argument);

  // A library whose species are all unknown is untyped: beside the same library labeled, its
  // electron-photon transfers are refused.
  const auto labeled =
    LoadCEPXSAsset("Cu_40ge_40gp_p15_CEPXS_standard.bxslib", false, {"electron", "photon"});
  const auto unknown = LoadCEPXSAsset("Cu_40ge_40gp_p15_CEPXS_standard.bxslib", false, {});
  const BlockID2XSMap cepxs = {{0, labeled}, {1, unknown}};
  const auto message = InvalidArgument(
    [&] { LBSProblem::CheckUntypedMaterials(cepxs, LBSProblem::ResolveParticleTypes(cepxs, 80)); });
  EXPECT_TRUE(message.find("Material on block 1 has no particle types but transfers between") !=
              std::string::npos)
    << message;
}

TEST(ParticleSpeciesMapTest, ProblemBuildsTheMapAndRefusesInvalidMaterials)
{
  const auto np = NP();
  const auto untyped_same = Untyped({{0, 0, 0, 0.5}, {0, 1, 1, 0.25}});
  const auto untyped_crossing = Untyped({{0, 0, 0, 0.5}, {0, 0, 1, 0.25}});

  // The map of the problem merges its materials, whatever block carries the species.
  {
    const auto problem = MakeProblem(untyped_same, np);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{N, P}));
  }
  {
    const auto problem = MakeProblem(np, untyped_same);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{N, P}));
  }
  {
    const auto problem = MakeProblem(untyped_crossing, untyped_crossing);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{U, U}));
  }

  // Refused at construction: an untyped material that transfers across species, and conflicting
  // species.
  {
    const auto message = InvalidArgument([&] { MakeProblem(np, untyped_crossing); });
    EXPECT_TRUE(message.find("Material on block 1 has no particle types but transfers between "
                             "neutron and photon groups (from group 0 to group 1); label it.") !=
                std::string::npos)
      << message;
  }
  {
    const auto pn = Load(kSigmaT2, {{0, 0, 0, 0.5}}, {"photon", "neutron"});
    const auto message = InvalidArgument([&] { MakeProblem(np, pn); });
    EXPECT_TRUE(message.find("Materials assign conflicting particle species to group 0: neutron "
                             "on block 0 and photon on block 1.") != std::string::npos)
      << message;
  }

  // A new map is checked the same way, and a refused map changes nothing.
  {
    const auto problem = MakeProblem(np, untyped_same);
    const auto old_map = problem->GetBlockID2XSMap();
    const auto message =
      InvalidArgument([&] { problem->SetBlockID2XSMap({{0, np}, {1, untyped_crossing}}); });
    EXPECT_TRUE(message.find("Material on block 1 has no particle types") != std::string::npos)
      << message;
    EXPECT_EQ(problem->GetBlockID2XSMap(), old_map);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{N, P}));

    // An accepted map that drops the species leaves the problem untyped.
    problem->SetBlockID2XSMap({{0, untyped_crossing}, {1, untyped_crossing}});
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{U, U}));
  }
}

namespace
{

/// Fission in both groups of a two-group file.
const std::string kFissionBothGroups = "SIGMA_F_BEGIN\n0 0.125\n1 0.0625\nSIGMA_F_END\n"
                                       "NU_BEGIN\n0 2.5\n1 2.5\nNU_END\n"
                                       "CHI_BEGIN\n0 1.0\n1 0.0\nCHI_END\n";

/// Fission in group 0 only, with explicit zeros in group 1.
const std::string kFissionGroupZero = "SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\n"
                                      "NU_BEGIN\n0 2.5\n1 0.0\nNU_END\n"
                                      "CHI_BEGIN\n0 1.0\n1 0.0\nCHI_END\n";

/// Fission in group 1 only, with explicit zeros in group 0.
const std::string kFissionGroupOne = "SIGMA_F_BEGIN\n0 0.0\n1 0.0625\nSIGMA_F_END\n"
                                     "NU_BEGIN\n0 0.0\n1 2.5\nNU_END\n"
                                     "CHI_BEGIN\n0 0.0\n1 1.0\nCHI_END\n";

/**
 * Untyped two-group fission data that are nonzero in group 1 in one quantity of the fission
 * check only, or first in it, as (fission sections, quantity named by the check). The production
 * matrix is [to group][from group]; given, it sets nu_sigma_f to its column sums and no chi.
 */
const std::vector<std::pair<std::string, std::string>> kFissionInGroupOne = {
  {kFissionBothGroups, "sigma_f is nonzero in group 1"},
  {"SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\n"
   "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 0.3125\nGPRIME_G_VAL 0 1 1.5\n"
   "PRODUCTION_MATRIX_END\n",
   "nu_sigma_f is nonzero in group 1"},
  {"SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\nNU_BEGIN\n0 2.5\n1 0.0\nNU_END\n"
   "CHI_BEGIN\n0 0.75\n1 0.25\nCHI_END\n",
   "chi is nonzero in group 1"},
  {"NUM_PRECURSORS 1\n"
   "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.125\nPRECURSOR_DECAY_CONSTANTS_END\n"
   "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 1.0\nPRECURSOR_FRACTIONAL_YIELDS_END\n"
   "SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\n"
   "NU_PROMPT_BEGIN\n0 2.5\n1 0.0\nNU_PROMPT_END\n"
   "NU_DELAYED_BEGIN\n0 0.015625\n1 0.0\nNU_DELAYED_END\n"
   "CHI_PROMPT_BEGIN\n0 1.0\n1 0.0\nCHI_PROMPT_END\n"
   "CHI_DELAYED_BEGIN\nG_PRECURSOR_VAL 0 0 0.75\nG_PRECURSOR_VAL 1 0 0.25\nCHI_DELAYED_END\n",
   "chi_delayed of precursor 0 is nonzero in group 1"},
  {"SIGMA_F_BEGIN\n0 0.125\n1 0.0\nSIGMA_F_END\n"
   "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 0.3125\nGPRIME_G_VAL 1 0 0.0625\n"
   "PRODUCTION_MATRIX_END\n",
   "production matrix entry (1, 0) is nonzero outside the neutron groups"},
};

const std::string kFissionRule = "Fission data must vanish outside the neutron groups.";

} // namespace

TEST(ParticleSpeciesMapTest, RefusesUntypedFissionOutsideNeutronGroups)
{
  const auto np = NP();
  const std::vector<ParticleType> map = {N, P};
  const std::string lead =
    "Material on block 3 has no particle types and takes the species of the problem: ";

  // Each fission quantity in the photon group, with no transfer matrices and with same-species
  // transfers only. An untyped problem accepts the same material.
  for (const auto& [fission, quantity] : kFissionInGroupOne)
  {
    SCOPED_TRACE(fission);
    const auto bare = Load(kSigmaT2, {}, {}, fission);
    ASSERT_TRUE(OnEveryRank(bare->IsFissionable() and bare->GetTransferMatrices(false).empty()));
    const auto scattering = Load(kSigmaT2, {{0, 0, 0, 0.5}, {0, 1, 1, 0.25}}, {}, fission);
    for (const auto& untyped : {bare, scattering})
    {
      const auto message =
        InvalidArgument([&] { LBSProblem::CheckUntypedMaterials({{0, np}, {3, untyped}}, map); });
      EXPECT_TRUE(message.starts_with(lead + quantity)) << message;
      EXPECT_TRUE(message.ends_with(kFissionRule)) << message;
      EXPECT_NO_THROW(LBSProblem::CheckUntypedMaterials({{0, untyped}, {3, untyped}}, {U, U}));
    }
  }

  // The whole message, and the fission data named before a transfer across species.
  {
    const auto fissile = Load(kSigmaT2, {}, {}, kFissionBothGroups);
    EXPECT_EQ(InvalidArgument([&] { LBSProblem::CheckUntypedMaterials({{3, fissile}}, map); }),
              lead + "sigma_f is nonzero in group 1, a photon group. " + kFissionRule);
    EXPECT_EQ(InvalidArgument([&] { LBSProblem::CheckUntypedMaterials({{3, fissile}}, {N, E}); }),
              lead + "sigma_f is nonzero in group 1, an electron group. " + kFissionRule);
    const auto crossing = Load(kSigmaT2, {{0, 0, 0, 0.5}, {0, 0, 1, 0.25}}, {}, kFissionBothGroups);
    EXPECT_EQ(InvalidArgument([&] { LBSProblem::CheckUntypedMaterials({{3, crossing}}, map); }),
              lead + "sigma_f is nonzero in group 1, a photon group. " + kFissionRule);
  }

  // A production entry from a photon group into neutron groups, with a zero column sum.
  {
    const auto untyped =
      Load({1.0, 0.5, 0.25},
           {},
           {},
           "SIGMA_F_BEGIN\n0 0.125\n1 0.0\n2 0.0\nSIGMA_F_END\nPRODUCTION_MATRIX_BEGIN\n"
           "GPRIME_G_VAL 0 0 0.3125\nGPRIME_G_VAL 0 2 0.5\nGPRIME_G_VAL 1 2 -0.5\n"
           "PRODUCTION_MATRIX_END\n");
    ASSERT_TRUE(OnEveryRank(untyped->GetNuSigmaF() == std::vector<double>{0.3125, 0.0, 0.0}));
    EXPECT_EQ(
      InvalidArgument([&] { LBSProblem::CheckUntypedMaterials({{3, untyped}}, {N, N, P}); }),
      lead + "production matrix entry (0, 2) is nonzero outside the neutron groups. " +
        kFissionRule);
    EXPECT_NO_THROW(LBSProblem::CheckUntypedMaterials({{3, untyped}}, {N, N, U}));
  }

  // Accepted: fission in the neutron group only, with and without transfers; fission in a group
  // of unknown species or beyond the map, whose groups are the simulated ones.
  EXPECT_NO_THROW(LBSProblem::CheckUntypedMaterials(
    {{0, np}, {3, Load(kSigmaT2, {}, {}, kFissionGroupZero)}}, map));
  EXPECT_NO_THROW(LBSProblem::CheckUntypedMaterials(
    {{0, np}, {3, Load(kSigmaT2, {{0, 0, 0, 0.5}, {0, 1, 1, 0.25}}, {}, kFissionGroupZero)}}, map));
  for (const auto& fission : {kFissionBothGroups, kFissionGroupOne})
  {
    const auto untyped = Load(kSigmaT2, {}, {}, fission);
    EXPECT_NO_THROW(LBSProblem::CheckUntypedMaterials({{3, untyped}}, {N}));
    EXPECT_NO_THROW(LBSProblem::CheckUntypedMaterials({{3, untyped}}, {N, U}));
  }
}

TEST(ParticleSpeciesMapTest, ProblemRefusesUntypedFissionOutsideNeutronGroups)
{
  const auto np = NP();
  const auto fissile = Load(kSigmaT2, {}, {}, kFissionBothGroups);
  const auto neutron_fission = Load(kSigmaT2, {}, {}, kFissionGroupZero);
  const auto unsimulated_fission = Load(kSigmaT2, {}, {}, kFissionGroupOne);
  const std::string reason = " has no particle types and takes the species of the problem: sigma_f "
                             "is nonzero in group 1, a photon group. " +
                             kFissionRule;

  // Refused at construction, on either block, though the material has no transfer matrices.
  {
    const auto message = InvalidArgument([&] { MakeProblem(np, fissile); });
    EXPECT_TRUE(message.find("Material on block 1" + reason) != std::string::npos) << message;
  }
  {
    const auto message = InvalidArgument([&] { MakeProblem(fissile, np); });
    EXPECT_TRUE(message.find("Material on block 0" + reason) != std::string::npos) << message;
  }

  // Built: fission in the neutron group, an untyped problem, and fission only in a group beyond
  // the simulated ones.
  {
    const auto problem = MakeProblem(np, neutron_fission);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{N, P}));
  }
  {
    const auto problem = MakeProblem(fissile, fissile);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{U, U}));
  }
  {
    const auto problem = MakeProblem(np, unsimulated_fission, 1);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{N}));
  }

  // A new map is checked the same way, and a refused map changes nothing.
  {
    const auto problem = MakeProblem(np, neutron_fission);
    const auto old_map = problem->GetBlockID2XSMap();
    const auto message =
      InvalidArgument([&] { problem->SetBlockID2XSMap({{0, np}, {1, fissile}}); });
    EXPECT_TRUE(message.find("Material on block 1" + reason) != std::string::npos) << message;
    EXPECT_EQ(problem->GetBlockID2XSMap(), old_map);
    EXPECT_EQ(problem->GetParticleTypes(), (std::vector<ParticleType>{N, P}));
  }
}

/// The materials are rank-local objects, so a reload can change the species of a material on one
/// rank only. The check is collective: every rank refuses, with the error of the reloading rank,
/// which names the group and its old and new species, and the balance table is refused on every
/// rank too, so no rank is left waiting in its collectives. Once the reload is undone every rank
/// accepts, and the balance table completes. The reload is made on the first rank and on the last.
TEST(ParticleSpeciesMapTest, ReloadOnOneRankIsRefusedOnEveryRank)
{
  const auto xs = NP();
  const auto problem = MakeProblem(xs, xs);
  ASSERT_TRUE(OnEveryRank(problem->GetParticleTypes() == std::vector<ParticleType>{N, P}));
  const int rank = mpi_comm.rank();
  const int last = mpi_comm.size() - 1;
  // On one rank, the first rank is the last.
  for (const int reloading_rank : last == 0 ? std::vector<int>{0} : std::vector<int>{0, last})
  {
    SCOPED_TRACE("reload on rank " + std::to_string(reloading_rank));
    // Loaded on every rank, which is collective, and swapped in on the reloading rank only.
    const auto reload = Load(kSigmaT2, {{0, 0, 0, 0.5}, {0, 0, 1, 0.25}}, {"neutron", "neutron"});
    const auto restore = NP();
    if (rank == reloading_rank)
      xs->ReplaceContents(std::move(*reload));

    const auto message = InvalidArgument([&] { problem->CheckParticleTypesCurrent(); });
    for (const std::string field : {"group 1", "photon", "neutron"})
      EXPECT_NE(message.find(field), std::string::npos) << field << ": " << message;

    // The balance table is collective: it is called only when every rank refused above, so that
    // a check that refuses on the reloading rank alone fails here instead of hanging.
    int refused = message.empty() ? 0 : 1;
    mpi_comm.all_reduce(refused, mpi::op::min<int>());
    ASSERT_EQ(refused, 1) << "a rank accepted the species map of the reloading rank";
    const auto table_message = InvalidArgument([&] { ComputeBalanceTable(*problem); });
    EXPECT_NE(table_message.find("group 1"), std::string::npos) << table_message;

    if (rank == reloading_rank)
      xs->ReplaceContents(std::move(*restore));
    EXPECT_NO_THROW(problem->CheckParticleTypesCurrent());
    EXPECT_NO_THROW(ComputeBalanceTable(*problem));
  }
}

/// The configuration check resolves the species of the materials on each rank, and the materials
/// are rank-local objects: a reload that makes them conflict on one rank only, the first and then
/// the last, is refused by the check on every rank with the error of that rank, which carries its
/// rank and names the group and the species of each block, the same text on every rank. A conflict
/// on every rank is reported with the error of rank 0. With the materials restored every rank
/// accepts.
TEST(ParticleSpeciesMapTest, ConfigurationCheckRefusesASpeciesConflictOfOneRankOnEveryRank)
{
  const auto left = NP();
  const auto right = NP();
  const auto problem = MakeProblem(left, right);
  ASSERT_TRUE(OnEveryRank(problem->GetParticleTypes() == std::vector<ParticleType>{N, P}));
  const int rank = mpi_comm.rank();
  const int last = mpi_comm.size() - 1;
  // The first rank and the last, which on one rank are the same, and then every rank.
  for (const int reloading_rank : last == 0 ? std::vector<int>{0} : std::vector<int>{0, last, -1})
  {
    SCOPED_TRACE("reload on rank " + std::to_string(reloading_rank));
    // Loaded on every rank, which is collective, and swapped in on the reloading ranks only.
    const auto reload = Load(kSigmaT2, {{0, 0, 0, 0.5}}, {"neutron", "neutron"});
    const auto restore = NP();
    if (reloading_rank < 0 or rank == reloading_rank)
      right->ReplaceContents(std::move(*reload));

    const auto message = ErrorOf([&] { problem->ValidateConfiguration(); });
    EXPECT_TRUE(SameOnEveryRank(message)) << "rank " << rank << ": \"" << message << "\"";
    const auto reporting_rank = std::to_string(std::max(reloading_rank, 0));
    EXPECT_NE(message.find("Rank " + reporting_rank +
                           ": Materials assign conflicting particle species to group 1"),
              std::string::npos)
      << message;
    for (const std::string field : {"photon on block 0", "neutron on block 1"})
      EXPECT_NE(message.find(field), std::string::npos) << field << ": " << message;

    if (reloading_rank < 0 or rank == reloading_rank)
      right->ReplaceContents(std::move(*restore));
    const auto accepted = ErrorOf([&] { problem->ValidateConfiguration(); });
    EXPECT_TRUE(OnEveryRank(accepted.empty())) << "rank " << rank << ": " << accepted;
  }
}

/// Ranks that load different files can resolve different species maps, although the materials of
/// each rank agree with one another. The problem is refused when it is built, on every rank and
/// with the same text, that of the lowest rank whose map is not that of rank 0. The text gives the
/// first group that differs and its species on the two ranks. Without the check the ranks reduce
/// balance tables of different sizes. Maps that are equal on every rank, or that no rank has, are
/// accepted.
TEST(ParticleSpeciesMapTest, RefusesSpeciesThatDifferBetweenRanks)
{
  using Species = std::vector<std::string>;
  const std::vector<Transfer> transfers = {{0, 0, 0, 0.5}, {0, 0, 1, 0.25}};
  const Species np = {"neutron", "photon"};
  const auto build = [&](const Species& species)
  {
    const auto xs = Load(kSigmaT2, transfers, species);
    return MakeProblem(xs, xs);
  };
  const int rank = mpi_comm.rank();
  const int last = mpi_comm.size() - 1;

  // The species of rank 0, of the ranks between, and of the last rank, and the message.
  struct Case
  {
    Species first, middle, last;
    int refused;
    std::string message;
  };
  const std::vector<Case> cases = {
    {np,
     np,
     {"photon", "photon"},
     last,
     "group 0 the species photon on this rank but the species neutron on rank 0."},
    {{"photon", "photon"},
     np,
     np,
     1,
     "group 0 the species neutron on this rank but the species photon on rank 0."},
    {np,
     np,
     {"neutron", "neutron"},
     last,
     "group 1 the species neutron on this rank but the species photon on rank 0."},
    {np, np, {}, last, "group 0 no species on this rank but the species neutron on rank 0."},
    {{}, {}, np, last, "group 0 the species neutron on this rank but no species on rank 0."},
  };
  if (last > 0)
    for (const auto& c : cases)
    {
      SCOPED_TRACE(c.message);
      const auto message =
        InvalidArgument([&] { build(rank == 0 ? c.first : (rank == last ? c.last : c.middle)); });
      EXPECT_NE(message.find("Rank " + std::to_string(c.refused) + ": the materials give " +
                             c.message + " Every rank must load the same cross sections."),
                std::string::npos)
        << message;
      EXPECT_TRUE(SameOnEveryRank(message)) << message;
    }

  for (const auto& species : {np, Species{}})
  {
    const auto problem = build(species);
    EXPECT_EQ(ComputeBalanceTable(*problem).species.size(), species.size());
  }
}

/// A material of fewer groups than the simulation is refused for its group count, and no rank
/// resolves the species then. A reload that gives one rank alone, the first and then the last, such
/// a material is refused by the configuration check on every rank with the error of that rank,
/// which carries its rank and says nothing of the species, the same text on every rank. So no rank
/// goes on alone into the collective after the check. The problem has particle types or none: with
/// them the other ranks have a map that the reloading rank lacks, without them the maps would
/// agree. With the material restored every rank accepts.
TEST(ParticleSpeciesMapTest, ConfigurationCheckRefusesFewerGroupsOfOneRankOnEveryRank)
{
  const int rank = mpi_comm.rank();
  const int last = mpi_comm.size() - 1;
  using Species = std::vector<std::string>;
  for (const bool typed : {true, false})
  {
    const std::vector<Transfer> transfers = {{0, 0, 0, 0.5}, {0, 0, 1, 0.25}};
    const auto load = [&] { return typed ? NP() : Untyped(transfers); };
    const auto left = load();
    const auto right = load();
    const auto problem = MakeProblem(left, right);
    const std::vector<ParticleType> map = typed ? std::vector{N, P} : std::vector{U, U};
    ASSERT_TRUE(OnEveryRank(problem->GetParticleTypes() == map));
    for (const int reloading_rank : last == 0 ? std::vector<int>{0} : std::vector<int>{0, last})
    {
      SCOPED_TRACE(std::string(typed ? "typed" : "untyped") + ", reload on rank " +
                   std::to_string(reloading_rank));
      const auto reload = Load({1.0}, {{0, 0, 0, 0.5}}, typed ? Species{"neutron"} : Species{});
      const auto restore = load();
      if (rank == reloading_rank)
        right->ReplaceContents(std::move(*reload));

      const auto message = ErrorOf([&] { problem->ValidateConfiguration(); });
      EXPECT_TRUE(SameOnEveryRank(message)) << "rank " << rank << ": \"" << message << "\"";
      EXPECT_NE(message.find("Cross-sections for block \"1\" have fewer groups (1) than the "
                             "simulation (2)."),
                std::string::npos)
        << message;
      EXPECT_EQ(message.starts_with("Rank " + std::to_string(reloading_rank) + ": "), last > 0)
        << message;
      EXPECT_EQ(message.find("species"), std::string::npos) << message;

      if (rank == reloading_rank)
        right->ReplaceContents(std::move(*restore));
      const auto accepted = ErrorOf([&] { problem->ValidateConfiguration(); });
      EXPECT_TRUE(OnEveryRank(accepted.empty())) << "rank " << rank << ": " << accepted;
    }
  }
}

/// A reload can give one rank alone, the first and then the last, a library with a group beyond
/// those of the simulation, which keeps the species map. The balance table then holds on every rank
/// the same inactive transfer, that of the cells of the reloading rank: with a flux of 1, the
/// transfers into the omitted group times the volume of these cells. The omitted group is a neutron
/// group in the problem with particle types, so the transfer from the neutron group is the inactive
/// transfer of the neutrons, and that from the photon group stays in the photon absorption. Each
/// lowers the balance only if it is inactive transfer. Without the reduction over the ranks they
/// would reduce tables of different sizes.
TEST(ParticleSpeciesMapTest, OmittedGroupOfOneRankGivesTheSameBalanceTableOnEveryRank)
{
  const int rank = mpi_comm.rank();
  const int last = mpi_comm.size() - 1;
  constexpr double from_neutron = 0.0625, from_photon = 0.125;
  const std::vector<double> sigma_t3 = {1.0, 0.5, 0.25};
  const std::vector<Transfer> transfers = {{0, 0, 0, 0.5}, {0, 0, 1, 0.25}};
  const std::vector<Transfer> transfers3 = {
    {0, 0, 0, 0.5}, {0, 0, 1, 0.25}, {0, 0, 2, from_neutron}, {0, 1, 2, from_photon}};
  for (const bool typed : {true, false})
  {
    using Species = std::vector<std::string>;
    const auto load = [&]
    { return Load(kSigmaT2, transfers, typed ? Species{"neutron", "photon"} : Species{}); };
    const auto xs = load();
    const auto problem = MakeProblem(xs, xs);
    for (double& value : problem->GetPhiNewLocal().Data())
      value = 1.0;
    const auto before = ComputeBalanceTable(*problem);
    EXPECT_FALSE(before.inactive_transfer_rate.has_value());
    const size_t num_species = typed ? 2 : 0;
    ASSERT_TRUE(OnEveryRank(before.species.size() == num_species));

    for (const int reloading_rank : last == 0 ? std::vector<int>{0} : std::vector<int>{0, last})
    {
      SCOPED_TRACE(std::string(typed ? "typed" : "untyped") + ", reload on rank " +
                   std::to_string(reloading_rank));
      const auto reload =
        Load(sigma_t3, transfers3, typed ? Species{"neutron", "photon", "neutron"} : Species{});
      const auto restore = load();
      double volume = 0.0;
      if (rank == reloading_rank)
      {
        xs->ReplaceContents(std::move(*reload));
        for (const auto& cell : problem->GetGrid()->GetLocalCells())
          volume += cell->volume;
      }
      mpi_comm.all_reduce(volume, mpi::op::sum<double>());
      ASSERT_GT(volume, 0.0);

      const auto table = ComputeBalanceTable(*problem);
      ASSERT_TRUE(OnEveryRank(table.inactive_transfer_rate.has_value()));
      EXPECT_NEAR(*table.inactive_transfer_rate, (from_neutron + from_photon) * volume, 1.0e-14);
      const double unabsorbed = typed ? from_neutron : from_neutron + from_photon;
      EXPECT_NEAR(table.balance, before.balance - unabsorbed * volume, 1.0e-14);
      // The same number of iterations on every rank, since the loop makes collective calls.
      ASSERT_TRUE(OnEveryRank(table.species.size() == num_species));
      for (size_t s = 0; s < num_species; ++s)
      {
        const double inactive = s == 0 ? from_neutron * volume : 0.0;
        ASSERT_TRUE(OnEveryRank(table.species[s].inactive_transfer_rate.has_value()));
        EXPECT_NEAR(*table.species[s].inactive_transfer_rate, inactive, 1.0e-14) << s;
        EXPECT_NEAR(table.species[s].balance, before.species[s].balance - inactive, 1.0e-14) << s;
      }

      if (rank == reloading_rank)
        xs->ReplaceContents(std::move(*restore));
      const auto restored = ComputeBalanceTable(*problem);
      EXPECT_TRUE(OnEveryRank(not restored.inactive_transfer_rate.has_value()));
      EXPECT_EQ(restored.balance, before.balance);
    }
  }
}

/// A reload that keeps the species map can leave a material without particle types whose data
/// the configuration check of a new problem refuses: a transfer between groups of different
/// species, or fission in a photon group. CheckParticleTypesCurrent and the balance table refuse
/// it on every rank, with the error of the reloading rank, the first and then the last, which says
/// that the materials changed and names the block and the rule, the same text on every rank. With
/// the material restored every rank accepts. A reload of the same untyped data on every rank is
/// accepted, with the balance table of a fixed positive flux bitwise as before.
TEST(ParticleSpeciesMapTest, UntypedReloadKeepingTheMapIsCheckedAgain)
{
  const std::vector<Transfer> same_species = {{0, 0, 0, 0.5}, {0, 1, 1, 0.25}};
  const auto np = NP();
  const auto untyped = Untyped(same_species);
  const auto problem = MakeProblem(np, untyped);
  ASSERT_TRUE(OnEveryRank(problem->GetParticleTypes() == std::vector<ParticleType>{N, P}));
  const auto phi = problem->GetPhiNewLocal().Data();
  for (size_t i = 0; i < phi.size(); ++i)
    phi[i] = 1.0 + 1.0 / static_cast<double>(i % 7 + 1);
  const auto before = ComputeBalanceTable(*problem);
  const int rank = mpi_comm.rank();
  const int last = mpi_comm.size() - 1;

  const std::vector<std::pair<std::string, std::string>> reloads = {
    {"crossing",
     "has no particle types but transfers between neutron and photon groups (from "
     "group 0 to group 1)"},
    {"fission",
     "has no particle types and takes the species of the problem: sigma_f is nonzero "
     "in group 1, a photon group."}};
  for (const auto& [name, rule] : reloads)
    for (const int reloading_rank : last == 0 ? std::vector<int>{0} : std::vector<int>{0, last})
    {
      SCOPED_TRACE(name + " reload on rank " + std::to_string(reloading_rank));
      // Loaded on every rank, which is collective, and swapped in on the reloading rank only.
      const auto reload = name == "crossing" ? Untyped({{0, 0, 0, 0.5}, {0, 0, 1, 0.25}})
                                             : Load(kSigmaT2, {}, {}, kFissionBothGroups);
      const auto restore = Untyped(same_species);
      if (rank == reloading_rank)
        untyped->ReplaceContents(std::move(*reload));
      // The reload keeps the map, so the check refuses it for the material's data alone.
      ASSERT_TRUE(OnEveryRank(LBSProblem::ResolveParticleTypes(problem->GetBlockID2XSMap(), 2) ==
                              std::vector<ParticleType>{N, P}));

      const auto message = ErrorOf([&] { problem->CheckParticleTypesCurrent(); });
      EXPECT_TRUE(SameOnEveryRank(message)) << "rank " << rank << ": \"" << message << "\"";
      EXPECT_TRUE(message.starts_with("Rank " + std::to_string(reloading_rank) + ": ")) << message;
      for (const auto& field :
           std::vector<std::string>{"the materials changed after the problem was initialized",
                                    "Material on block 1 " + rule})
        EXPECT_NE(message.find(field), std::string::npos) << field << ": " << message;

      const auto table_message = ErrorOf([&] { ComputeBalanceTable(*problem); });
      EXPECT_TRUE(SameOnEveryRank(table_message))
        << "rank " << rank << ": \"" << table_message << "\"";
      EXPECT_NE(table_message.find("Material on block 1 " + rule), std::string::npos)
        << table_message;

      if (rank == reloading_rank)
        untyped->ReplaceContents(std::move(*restore));
      const auto accepted = ErrorOf([&] { problem->CheckParticleTypesCurrent(); });
      EXPECT_TRUE(OnEveryRank(accepted.empty())) << "rank " << rank << ": " << accepted;
    }

  untyped->ReplaceContents(std::move(*Untyped(same_species)));
  const auto accepted = ErrorOf([&] { problem->CheckParticleTypesCurrent(); });
  ASSERT_TRUE(OnEveryRank(accepted.empty())) << "rank " << rank << ": " << accepted;
  const auto after = ComputeBalanceTable(*problem);
  EXPECT_GT(before.absorption_rate, 0.0);
  EXPECT_EQ(after.absorption_rate, before.absorption_rate);
  EXPECT_EQ(after.production_rate, before.production_rate);
  EXPECT_EQ(after.inflow_rate, before.inflow_rate);
  EXPECT_EQ(after.outflow_rate, before.outflow_rate);
  EXPECT_EQ(after.balance, before.balance);
  ASSERT_TRUE(OnEveryRank(after.species.size() == 2U and before.species.size() == 2U));
  for (size_t sp = 0; sp < 2; ++sp)
  {
    EXPECT_EQ(after.species[sp].absorption_rate, before.species[sp].absorption_rate) << sp;
    EXPECT_EQ(after.species[sp].cross_species_transfer_rate,
              before.species[sp].cross_species_transfer_rate)
      << sp;
    EXPECT_EQ(after.species[sp].balance, before.species[sp].balance) << sp;
  }
}

/// The CSDA energy-deposition fields do not depend on the species of the groups, so after the
/// electron groups of a CEPXS library are relabeled positron groups in place they are accepted,
/// created or updated, with bitwise the values before. The three charge-deposition fields take
/// their signs from the species and are refused, created or updated, naming the group and its old
/// and new species. With the electron labels restored they are accepted again, with bitwise the
/// values before. The flux is a fixed positive vector, so that every field has nonzero values.
TEST(ParticleSpeciesMapTest, CSDAEnergyFieldsDoNotDependOnTheSpecies)
{
  const auto load = [](const std::string& species)
  { return LoadCEPXSAsset("Al_40ge_p15_CEPXS_CSDA.bxslib", true, {species}); };
  const auto xs = load("electron");
  const auto problem = MakeProblem(xs, xs, 40, true);
  ASSERT_TRUE(OnEveryRank(problem->GetParticleTypes() == std::vector<ParticleType>(40, E)));
  const auto phi = problem->GetPhiNewLocal().Data();
  for (size_t i = 0; i < phi.size(); ++i)
    phi[i] = 1.0 + 1.0 / static_cast<double>(i % 7 + 1);

  const std::vector<std::string> energy_fields = {
    "csda_energy_deposition", "cepxs_energy_deposition", "energy_deposition"};
  const std::vector<std::string> charge_fields = {
    "csda_charge_deposition", "csda_charge_deposition_term", "csda_charge_deposition_term_cellavg"};
  std::vector<std::shared_ptr<FieldFunctionGridBased>> created;
  std::vector<std::vector<double>> before;
  for (const auto& names : {energy_fields, charge_fields})
    for (const auto& name : names)
    {
      created.push_back(problem->CreateFieldFunction("before_" + name, name));
      before.push_back(created.back()->GetLocalFieldVector());
      double largest = 0.0;
      for (const double v : before.back())
        largest = std::max(largest, std::abs(v));
      int nonzero = largest > 0.0 ? 1 : 0;
      mpi_comm.all_reduce(nonzero, mpi::op::max<int>());
      EXPECT_EQ(nonzero, 1) << name;
    }

  xs->ReplaceContents(std::move(*load("positron")));
  for (size_t f = 0; f < energy_fields.size(); ++f)
  {
    SCOPED_TRACE(energy_fields[f]);
    std::shared_ptr<FieldFunctionGridBased> after;
    const auto created_error =
      ErrorOf([&] { after = problem->CreateFieldFunction("after", energy_fields[f]); });
    ASSERT_TRUE(OnEveryRank(created_error.empty())) << created_error;
    EXPECT_EQ(after->GetLocalFieldVector(), before[f]);
    const auto update_error = ErrorOf([&] { created[f]->Update(); });
    ASSERT_TRUE(OnEveryRank(update_error.empty())) << update_error;
    EXPECT_EQ(created[f]->GetLocalFieldVector(), before[f]);
  }
  for (size_t c = 0; c < charge_fields.size(); ++c)
  {
    SCOPED_TRACE(charge_fields[c]);
    const auto f = energy_fields.size() + c;
    for (const auto& message :
         {InvalidArgument([&] { problem->CreateFieldFunction("after", charge_fields[c]); }),
          InvalidArgument([&] { created[f]->Update(); })})
      for (const std::string field : {"group 0", "electron", "positron"})
        EXPECT_NE(message.find(field), std::string::npos) << field << ": " << message;
  }

  xs->ReplaceContents(std::move(*load("electron")));
  for (size_t f = 0; f < created.size(); ++f)
  {
    SCOPED_TRACE(f);
    const auto update_error = ErrorOf([&] { created[f]->Update(); });
    ASSERT_TRUE(OnEveryRank(update_error.empty())) << update_error;
    EXPECT_EQ(created[f]->GetLocalFieldVector(), before[f]);
  }
}

/// The problem's map is built with its materials, so a problem that was constructed and not built
/// has an empty map. The check refuses it, naming the number of entries and of groups, before it
/// resolves the materials: also where they conflict, which the unbuilt problem has not checked. So
/// does the balance table, which checks first.
TEST(ParticleSpeciesMapTest, RefusesTheMapOfAnUnbuiltProblem)
{
  const auto np = NP();
  const auto pn = Load(kSigmaT2, {{0, 0, 0, 0.5}}, {"photon", "neutron"});
  for (const auto& right : {np, pn})
  {
    SCOPED_TRACE(right == np ? "same species" : "conflicting species");
    const auto problem = SpeciesMapProblem::Construct(ProblemParams(np, right));
    ASSERT_TRUE(OnEveryRank(not problem->IsBuilt() and problem->GetParticleTypes().empty()));
    for (const auto& message : {InvalidArgument([&] { problem->CheckParticleTypesCurrent(); }),
                                InvalidArgument([&] { ComputeBalanceTable(*problem); })})
    {
      EXPECT_NE(message.find(
                  "DiscreteOrdinatesProblem: the particle species map has 0 entries for 2 groups"),
                std::string::npos)
        << message;
      EXPECT_EQ(message.find("conflicting"), std::string::npos) << message;
    }
  }
}

/// A built problem whose map has fewer or more entries than groups, on every rank, is refused
/// with the counts, in a problem of two groups and in one of one group (with two blocks); with one
/// entry per group again it is accepted.
TEST(ParticleSpeciesMapTest, RefusesAMapOfAnotherSize)
{
  const auto xs = NP();
  for (const auto& [num_groups, map, other_maps] : std::vector<
         std::tuple<int, std::vector<ParticleType>, std::vector<std::vector<ParticleType>>>>{
         {2, {N, P}, {{N}, {N, P, P}}}, {1, {N}, {{}, {N, P}}}})
  {
    const auto problem = SpeciesMapProblem::Create(ProblemParams(xs, xs, num_groups));
    ASSERT_TRUE(OnEveryRank(problem->GetParticleTypes() == map));
    for (const auto& other : other_maps)
    {
      SCOPED_TRACE(std::to_string(other.size()) + " entries for " + std::to_string(num_groups) +
                   " groups");
      problem->SetParticleTypes(other);
      const std::string counts = "map has " + std::to_string(other.size()) + " entries for " +
                                 std::to_string(num_groups) + " groups";
      for (const auto& message : {InvalidArgument([&] { problem->CheckParticleTypesCurrent(); }),
                                  InvalidArgument([&] { ComputeBalanceTable(*problem); })})
        EXPECT_NE(message.find(counts), std::string::npos) << message;
    }
    problem->SetParticleTypes(map);
    EXPECT_NO_THROW(problem->CheckParticleTypesCurrent());
    EXPECT_NO_THROW(ComputeBalanceTable(*problem));
  }
}

/// A map emptied on one rank only, the first and then the last, is refused on every rank with
/// the error of that rank, so that the collective after the check completes on every rank. With
/// the map restored every rank accepts, and the balance table completes.
TEST(ParticleSpeciesMapTest, MapOfAnotherSizeOnOneRankIsRefusedOnEveryRank)
{
  const auto xs = NP();
  const auto problem = SpeciesMapProblem::Create(ProblemParams(xs, xs));
  ASSERT_TRUE(OnEveryRank(problem->GetParticleTypes() == std::vector<ParticleType>{N, P}));
  const int rank = mpi_comm.rank();
  const int last = mpi_comm.size() - 1;
  // On one rank, the first rank is the last.
  for (const int changing_rank : last == 0 ? std::vector<int>{0} : std::vector<int>{0, last})
  {
    SCOPED_TRACE("map emptied on rank " + std::to_string(changing_rank));
    if (rank == changing_rank)
      problem->SetParticleTypes({});

    const auto message = InvalidArgument([&] { problem->CheckParticleTypesCurrent(); });
    EXPECT_TRUE(message.starts_with("Rank " + std::to_string(changing_rank) + ": ")) << message;
    EXPECT_NE(message.find("map has 0 entries for 2 groups"), std::string::npos) << message;

    // Collective: it completes only when every rank left the check.
    int refused = message.empty() ? 0 : 1;
    mpi_comm.all_reduce(refused, mpi::op::min<int>());
    ASSERT_EQ(refused, 1) << "a rank accepted the map of the changing rank";

    if (rank == changing_rank)
      problem->SetParticleTypes({N, P});
    EXPECT_NO_THROW(problem->CheckParticleTypesCurrent());
    EXPECT_NO_THROW(ComputeBalanceTable(*problem));
  }
}

namespace
{

/// The CSDA fixture of the regression input csda_annihilation_species.py, loaded from a CEPXS file
/// that each rank writes. Collective, as Load. Five groups, electron 0, positron 1 and 2, photon 3
/// and 4, with the bounds record (2.0, 0.4, 1.0, 0.4, 1.2, 0.3) MeV. sigma_t 1/cm and self-scatter
/// 0.1/cm in every group, stopping power 0.8 MeV/cm in the charged groups, and the P0 transfers
/// 0 -> 3 of 0.1, 3 -> 0 of 0.05, 1 -> 2 of 0.1, 2 -> 4 of 0.05 and 3 -> 4 of 0.1. The positrons
/// leaving the cutoff group 2 emit annihilation photons into photon group 4.
std::shared_ptr<MultiGroupXS>
AnnihilationFixture()
{
  constexpr size_t n = 17;
  std::vector<double> table(n * 5, 0.0);
  for (size_t g = 0; g < 5; ++g)
  {
    table[n * g + 1] = 0.01;
    table[n * g + 2] = 0.1;
    table[n * g + 4] = g < 3 ? 0.8 : 0.0;
    table[n * g + 7] = 1.0;
  }
  const std::vector<std::tuple<size_t, size_t, double>> transfers = {{0, 0, 0.1},
                                                                     {1, 1, 0.1},
                                                                     {2, 2, 0.1},
                                                                     {3, 3, 0.1},
                                                                     {4, 4, 0.1},
                                                                     {0, 3, 0.1},
                                                                     {3, 0, 0.05},
                                                                     {1, 2, 0.1},
                                                                     {2, 4, 0.05},
                                                                     {3, 4, 0.1}};
  for (const auto& [from, to, value] : transfers)
    table[n * to + 12 + to - from] = value; // 12 + (to - from) >= 8

  // A Fortran unformatted record: the payload between two copies of its length in bytes.
  const auto write = [&](std::ostream& out)
  {
    const auto record = [&](const void* data, const std::uint32_t size)
    {
      const void* marker = &size;
      out.write(static_cast<const char*>(marker), sizeof(size));
      out.write(static_cast<const char*>(data), size);
      out.write(static_cast<const char*>(marker), sizeof(size));
    };
    const std::string title = "CSDA ANNIHILATION SPECIES";
    const std::int32_t sizes[8] = {5, 1, static_cast<std::int32_t>(n), 8, 13, 1, 0, 1};
    const double bounds[6] = {2.0, 0.4, 1.0, 0.4, 1.2, 0.3};
    record(title.data(), static_cast<std::uint32_t>(title.size()));
    record(sizes, sizeof(sizes));
    record(bounds, sizeof(bounds));
    record(table.data(), static_cast<std::uint32_t>(table.size() * sizeof(double)));
  };
  std::shared_ptr<MultiGroupXS> xs;
  RunWithCollectiveErrors(
    [&]
    {
      xs = ThroughTemporaryFile(
        "opensn_species_annihilation",
        ".bxslib",
        write,
        [](const std::string& path)
        { return MultiGroupXS::LoadFromCEPXS(path, 0, true, {"electron", "positron", "photon"}); });
    });
  return xs;
}

} // namespace

/// The scaling factor of the balance table multiplies the source, and with it the annihilation
/// photons, which the total counts in production and each species as a cross-species transfer of
/// the photons: at scale 2 the annihilation photon rate and its energy are twice those at scale 1,
/// the absorption and the P0 cross-species transfers are unchanged, and at both scales the energy
/// of the annihilation photons is their rate times 0.75 MeV, the center of the photon group
/// [0.3, 1.2] MeV into which they are born, and the species particle and CSDA energy residuals add
/// up to those of the total. The fixture of AnnihilationFixture on a reflecting 2 cm slab of 32
/// cells with sources (1, 2, 0, 0.5, 0) per cm, groupsets (0, 2) and (3, 4), solved to 1e-13 (the
/// identities hold for any flux).
TEST(ParticleSpeciesBalanceTest, ScalingFactorScalesTheAnnihilationPhotons)
{
  auto grid = BuildLineMesh(2.0, 32, 0.0);
  grid->SetUniformBlockID(0);

  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  for (const auto& [first, last] : std::vector<std::pair<int, int>>{{0, 2}, {3, 4}})
  {
    ParameterBlock groupset(first == 0 ? "0" : "1");
    groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{first, last}));
    groupset.AddParameter(
      "angular_quadrature",
      std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(8, 0)));
    groupset.AddParameter("inner_linear_method", std::string("petsc_gmres"));
    groupset.AddParameter("l_abs_tol", 1.0e-13);
    groupset.AddParameter("l_max_its", 5000);
    groupset.AddParameter("gmres_restart_interval", 300);
    groupsets.AddParameter(groupset);
  }
  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", AnnihilationFixture());
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  xs_map.AddParameter(xs_entry);

  ParameterBlock source_params;
  source_params.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  source_params.AddParameter(
    ParameterBlock("group_strength", std::vector<double>{1.0, 2.0, 0.0, 0.5, 0.0}));
  ParameterBlock sources("volumetric_sources");
  sources.ChangeToArray();
  sources.AddParameter("0", VolumetricSource::Create(source_params));

  ParameterBlock boundary_conditions("boundary_conditions");
  boundary_conditions.ChangeToArray();
  for (const std::string name : {"zmin", "zmax"})
  {
    ParameterBlock boundary(name == "zmin" ? "0" : "1");
    boundary.AddParameter("name", name);
    boundary.AddParameter("type", std::string("reflecting"));
    boundary_conditions.AddParameter(boundary);
  }
  ParameterBlock options("options");
  options.AddParameter("csda_enabled", true);
  options.AddParameter("verbose_inner_iterations", false);
  options.AddParameter("verbose_outer_iterations", false);

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 5);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(sources);
  params.AddParameter(boundary_conditions);
  params.AddParameter(options);
  const auto problem = DiscreteOrdinatesProblem::Create(params);

  ParameterBlock solver_params;
  solver_params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  solver_params.AddParameter("ags_tolerance", 1.0e-12);
  solver_params.AddParameter("max_ags_iterations", 200);
  const auto solver = SteadyStateSourceSolver::Create(solver_params);
  solver->Initialize();
  solver->Execute();

  const auto one = ComputeBalanceTable(*problem, 1.0);
  const auto two = ComputeBalanceTable(*problem, 2.0);
  for (const auto* table : {&one, &two})
  {
    ASSERT_EQ(table->species.size(), 3U);
    EXPECT_EQ(table->species[0].particle_type, E);
    EXPECT_EQ(table->species[1].particle_type, ParticleType::POSITRON);
    EXPECT_EQ(table->species[2].particle_type, P);
    ASSERT_TRUE(table->species[2].annihilation_photon_rate.has_value());
    ASSERT_TRUE(table->species[2].csda_energy_annihilation_photon_rate.has_value());
    ASSERT_TRUE(table->csda_energy_balance.has_value());
  }
  // A missing value reads NaN, which fails every comparison below.
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double annihilation = one.species[2].annihilation_photon_rate.value_or(nan);
  ASSERT_GT(annihilation, 0.0);
  // Doubling is exact in floating point.
  EXPECT_EQ(two.species[2].annihilation_photon_rate.value_or(nan), 2.0 * annihilation);
  EXPECT_EQ(two.species[2].csda_energy_annihilation_photon_rate.value_or(nan),
            2.0 * one.species[2].csda_energy_annihilation_photon_rate.value_or(nan));
  EXPECT_EQ(two.production_rate, 2.0 * one.production_rate);
  EXPECT_EQ(two.absorption_rate, one.absorption_rate);
  for (size_t s = 0; s < 3; ++s)
  {
    SCOPED_TRACE("species " + std::to_string(s));
    EXPECT_EQ(two.species[s].absorption_rate, one.species[s].absorption_rate);
    EXPECT_EQ(two.species[s].production_rate, 2.0 * one.species[s].production_rate);
    // The P0 part of the cross-species transfer does not scale. No transfer enters the positron
    // groups from another species.
    const auto p0 = [s](const BalanceTable& table)
    {
      const auto& species = table.species[s];
      return species.cross_species_transfer_rate - species.annihilation_photon_rate.value_or(0.0);
    };
    EXPECT_EQ(std::abs(p0(one)) > 0.0, s != 1);
    EXPECT_NEAR(p0(two), p0(one), 1.0e-14 * std::abs(p0(one)));
  }

  for (const auto* table : {&one, &two})
  {
    SCOPED_TRACE(table == &one ? "scale 1" : "scale 2");
    // The energy sums the rate of each node times the center, so it equals the center times the
    // rate to within the rounding of the sums, far below 1e-12.
    const double photons = table->species[2].annihilation_photon_rate.value_or(nan);
    const double photon_energy =
      table->species[2].csda_energy_annihilation_photon_rate.value_or(nan);
    EXPECT_LE(std::abs(photon_energy - 0.75 * photons), 1.0e-12 * 0.75 * photons)
      << photon_energy << " vs 0.75 x " << photons;

    const double gain = table->production_rate + table->inflow_rate;
    const double energy_gain = table->csda_energy_production_rate.value_or(nan) +
                               table->csda_energy_inflow_rate.value_or(nan);
    double particle_sum = 0.0;
    double energy_sum = 0.0;
    for (const auto& species : table->species)
    {
      particle_sum += species.balance;
      // The residual is the relative balance times its gain.
      energy_sum += species.csda_energy_balance.value_or(nan) *
                    (species.csda_energy_production_rate.value_or(nan) +
                     species.csda_energy_inflow_rate.value_or(nan) +
                     std::abs(species.csda_energy_cross_species_transfer_rate.value_or(nan)));
    }
    const double energy_total = table->csda_energy_balance.value_or(nan) * energy_gain;
    EXPECT_LE(std::abs(particle_sum - table->balance), 1.0e-12 * gain)
      << particle_sum << " vs " << table->balance;
    EXPECT_LE(std::abs(energy_sum - energy_total), 1.0e-12 * energy_gain)
      << energy_sum << " vs " << energy_total;
  }
}
