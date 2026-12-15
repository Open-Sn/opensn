// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "scoped_xs_file.h"
#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/logical_volume/rpp_logical_volume.h"
#include "framework/gpu/device_binding.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

bool
UseGPU()
{
  bool have_gpu = not GetVisibleGPUIDs().empty();
  mpi_comm.all_reduce(have_gpu, mpi::op::logical_and<bool>());
  return have_gpu;
}

enum class Fission
{
  NONE,
  // chi nu_sigma_f with no precursors: a rank-one production matrix.
  PROMPT,
  // (1/2, 1/4) for each production column.
  PROMPT_OVERFLOW_CHECK,
  PROMPT_UNDERFLOW_CHECK,
  // A precursor family with the prompt spectrum: rank one, delayed part included.
  DELAYED_SAME_SPECTRUM,
  // A precursor family with another spectrum: rank two, the dense path.
  DELAYED_OTHER_SPECTRUM
};

// Cross sections for `groups` groups and Legendre orders 0 and 1, all positive. The transfer
// matrix has downscatter, one band of upscatter, and rows of different lengths, written with
// decreasing source group so that the packed rows must be sorted.
std::shared_ptr<MultiGroupXS>
MakeXS(unsigned int groups, unsigned int material, Fission fission)
{
  std::ostringstream out;
  const bool overflow = fission == Fission::PROMPT_OVERFLOW_CHECK;
  const bool underflow = fission == Fission::PROMPT_UNDERFLOW_CHECK;
  if (underflow)
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
  out << "NUM_GROUPS " << groups << "\nNUM_MOMENTS 2\n";
  if (fission == Fission::DELAYED_SAME_SPECTRUM or fission == Fission::DELAYED_OTHER_SPECTRUM)
    out << "NUM_PRECURSORS 1\n";
  out << "SIGMA_T_BEGIN\n";
  for (unsigned int g = 0; g < groups; ++g)
    out << g << " " << 1.0 + 0.1 * g << "\n";
  out << "SIGMA_T_END\nTRANSFER_MOMENTS_BEGIN\n";
  for (auto from = groups; from != 0;)
  {
    --from;
    for (unsigned int g = 0; g < groups; ++g)
    {
      if (g >= from or g + 1 == from)
        out << "M_GFROM_GTO_VAL 0 " << from << " " << g << " "
            << 0.01 * (1 + (7 * g + 3 * from + material) % 5) << "\n";
      if (g == from or g == from + 1)
        out << "M_GFROM_GTO_VAL 1 " << from << " " << g << " "
            << 0.003 * (1 + (5 * g + from + material) % 3) << "\n";
    }
  }
  out << "TRANSFER_MOMENTS_END\n";
  if (fission != Fission::NONE)
  {
    out << "SIGMA_F_BEGIN\n";
    for (unsigned int g = 0; g < groups; ++g)
      out << g << " "
          << (underflow ? std::ldexp(1.0, g == 0 ? -2 : -101)
                        : (overflow ? 0.25 : 0.05 + 0.01 * ((g + material) % 4)))
          << "\n";
    out << "SIGMA_F_END\n";
    const bool prompt = underflow or fission == Fission::PROMPT or overflow;
    const char* nu = prompt ? "NU" : "NU_PROMPT";
    out << nu << "_BEGIN\n";
    for (unsigned int g = 0; g < groups; ++g)
      out << g << " "
          << (underflow ? std::ldexp(1.0, g == 0 ? 902 : 1) : (overflow ? 3.0 : 2.4 + 0.05 * g))
          << "\n";
    out << nu << "_END\n";
    const char* chi = prompt ? "CHI" : "CHI_PROMPT";
    out << chi << "_BEGIN\n";
    for (unsigned int g = 0; g < groups; ++g)
    {
      const double spectrum = underflow ? static_cast<double>(g == 0) : 1.0 / (1.0 + g);
      out << g << " " << (overflow and g >= 2 ? 0.0 : spectrum) << "\n";
    }
    out << chi << "_END\n";
    if (fission == Fission::DELAYED_SAME_SPECTRUM or fission == Fission::DELAYED_OTHER_SPECTRUM)
    {
      out << "NU_DELAYED_BEGIN\n";
      for (unsigned int g = 0; g < groups; ++g)
        out << g << " " << 0.015 + 0.001 * g << "\n";
      out << "NU_DELAYED_END\n"
          << "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.08\nPRECURSOR_DECAY_CONSTANTS_END\n"
          << "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 1\nPRECURSOR_FRACTIONAL_YIELDS_END\n"
          << "CHI_DELAYED_BEGIN\n";
      for (unsigned int g = 0; g < groups; ++g)
        out << "G_PRECURSOR_VAL " << g << " 0 "
            << (fission == Fission::DELAYED_SAME_SPECTRUM ? 1.0 / (1.0 + g) : 1.0 + g) << "\n";
      out << "CHI_DELAYED_END\n";
    }
  }

  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_device_kernels_r" + std::to_string(mpi_comm.rank()) + "_m" +
                     std::to_string(material) + "_" + std::to_string(now) + ".xs");
  const opensn::test::ScopedXSFile cleanup(path);
  {
    std::ofstream file(path);
    file << out.str();
  }
  return std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
}

// A 3D box of 4 x 4 x 4 hexahedra with four materials in slabs along x, so the tiles of each
// material are partial and differ in size. `groupsets` holds the first and last group of each
// groupset. With `precursors`, every fissile material has a precursor family (the problem requires
// it), one with the prompt spectrum and one with another spectrum. Without, the fissile materials
// have prompt fission only.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(unsigned int groups,
            const std::vector<std::pair<int, int>>& groupsets,
            bool precursors = true,
            Fission prompt_fission = Fission::PROMPT)
{
  auto grid = BuildBoxMesh(1.0, 4, 0.0);
  grid->SetUniformBlockID(0);
  for (unsigned int block = 1; block < 4; ++block)
  {
    ParameterBlock slab;
    slab.AddParameter("xmin", 0.25 * block);
    slab.AddParameter("xmax", 1.0);
    slab.AddParameter("infy", true);
    slab.AddParameter("infz", true);
    grid->SetBlockIDFromLogicalVolume(*RPPLogicalVolume::Create(slab), block, true);
  }
  const std::shared_ptr<AngularQuadrature> quadrature =
    std::make_shared<GLCProductQuadrature3DXYZ>(2, 4, 1);

  ParameterBlock groupset_list("groupsets");
  groupset_list.ChangeToArray();
  for (const auto& [first, last] : groupsets)
  {
    ParameterBlock gs(std::to_string(groupset_list.GetNumParameters()));
    gs.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{first, last}));
    gs.AddParameter("angular_quadrature", quadrature);
    gs.AddParameter("inner_linear_method", std::string("classic_richardson"));
    gs.AddParameter("l_abs_tol", 1.0e-10);
    gs.AddParameter("l_max_its", 10);
    groupset_list.AddParameter(gs);
  }

  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  const auto kinds =
    precursors
      ? std::vector<Fission>{Fission::DELAYED_SAME_SPECTRUM,
                             Fission::DELAYED_OTHER_SPECTRUM,
                             Fission::DELAYED_SAME_SPECTRUM,
                             Fission::NONE}
      : std::vector<Fission>{prompt_fission, Fission::NONE, prompt_fission, prompt_fission};
  for (unsigned int block = 0; block < 4; ++block)
  {
    ParameterBlock entry(std::to_string(block));
    entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{static_cast<int>(block)}));
    entry.AddParameter("xs", MakeXS(groups, block, kinds[block]));
    xs_map.AddParameter(entry);
  }

  ParameterBlock params;
  const bool use_gpu = UseGPU();
  params.AddParameter("use_gpus", use_gpu);
  if (use_gpu)
    params.AddParameter("sweep_type", std::string("CBC"));
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", static_cast<int>(groups));
  params.AddParameter(groupset_list);
  params.AddParameter(xs_map);
  ParameterBlock options("options");
  options.AddParameter("use_source_moments", true);
  options.AddParameter("use_precursors", precursors);
  options.AddParameter("verbose_inner_iterations", false);
  options.AddParameter("verbose_outer_iterations", false);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

auto
AssembleAndDownload(DiscreteOrdinatesProblem& problem,
                    const LBSGroupset& groupset,
                    SourceFlags scope,
                    const SetSourceFunction& source)
{
  const auto NoDestination = [](bool)
  { return DiscreteOrdinatesProblem::DeviceSweepDestination{}; };
  problem.AssembleSourceForSweep(
    groupset, scope, source, false, false, NoDestination, true, std::nullopt);
  problem.CopyDeviceSourceMomentsToHost(groupset);
  return std::as_const(problem.GetQMomentsLocal()).Block(problem.GetFluxBlock(groupset));
}

// A positive value for each flux-moment entry, different for every node, moment and group.
double
FluxValue(std::uint64_t node, std::uint64_t moment, std::uint64_t group)
{
  return 1.0 + 0.5 * static_cast<double>((node * 7 + moment * 3 + group * 11) % 13) +
         0.25 * static_cast<double>(moment == 0);
}

// Compares the automatically selected device source with the host source for each groupset
// and source scope. All data are positive, so a sum of n terms has a relative
// rounding error of at most n u. A row reads at most 2 G transfer and production entries plus the
// fixed source. A factored production matrix adds at most 16 u. With G <= 8 the bound is
// (2 * 8 + 4 + 16) u = 36 u. The test allows 64 u.
void
CheckSourceMatchesHost(unsigned int groups,
                       const std::vector<std::pair<int, int>>& groupsets,
                       bool precursors)
{
  auto problem = MakeProblem(groups, groupsets, precursors);
  const auto& layout = problem->GetFluxMomentLayout();
  const auto nodes = layout.GetNumLocalNodes();
  const auto moments = layout.GetNumMoments();
  auto& phi = problem->GetPhiOldLocal();
  {
    auto values = phi.Data();
    for (std::uint64_t node = 0; node < nodes; ++node)
      for (unsigned int m = 0; m < moments; ++m)
        for (unsigned int g = 0; g < groups; ++g)
          values[layout.MapDOF(node, m, g)] = FluxValue(node, m, g);
  }
  std::vector<double> fixed(layout.GetStorageSize());
  for (std::uint64_t node = 0; node < nodes; ++node)
    for (unsigned int m = 0; m < moments; ++m)
      for (unsigned int g = 0; g < groups; ++g)
        fixed[layout.MapDOF(node, m, g)] = 0.125 * FluxValue(node + 1, m, g);
  problem->SetExtSrcMomentsFrom(fixed);

  const auto source = problem->GetActiveSetSourceFunction();
  const SourceFlags scopes[] = {APPLY_WGS_SCATTER_SOURCES,
                                APPLY_AGS_SCATTER_SOURCES,
                                APPLY_WGS_SCATTER_SOURCES | SUPPRESS_WG_SCATTER,
                                APPLY_WGS_FISSION_SOURCES | APPLY_AGS_FISSION_SOURCES,
                                APPLY_AGS_FISSION_SOURCES,
                                APPLY_FIXED_SOURCES | APPLY_WGS_SCATTER_SOURCES |
                                  APPLY_AGS_SCATTER_SOURCES | APPLY_WGS_FISSION_SOURCES |
                                  APPLY_AGS_FISSION_SOURCES};
  const auto tolerance = 64.0 * std::numeric_limits<double>::epsilon() / 2.0;
  GroupsetBlockedVector reference(layout.GetBlockSizes());
  for (const auto& groupset : problem->GetGroupsets())
    for (std::size_t scope_index = 0; scope_index < std::size(scopes); ++scope_index)
    {
      const auto scope = scopes[scope_index];
      const auto block = problem->GetFluxBlock(groupset);
      reference.Fill(0.0);
      source(groupset, reference.Blocks(), phi.ConstBlocks(), scope);
      const auto actual = AssembleAndDownload(*problem, groupset, scope, source);
      const auto expected = std::as_const(reference).Block(block);
      ASSERT_EQ(actual.size(), expected.size());
      std::size_t outside = 0;
      for (std::size_t i = 0; i < actual.size(); ++i)
        if (not(std::abs(actual[i] - expected[i]) <= tolerance * std::abs(expected[i])))
          ++outside;
      EXPECT_EQ(outside, 0U) << "groupset " << groupset.id << ", scope " << scope_index
                             << ", precursors " << precursors;
    }
}

// The two-group assembly selects rows. Padding the source with zero-flux groups and
// isolating its first destination group makes the tile share many flux columns.
void
CheckFactoredFission(
  unsigned int groups, Fission fission, double first_flux, double second_flux, double first_source)
{
  const std::vector<std::pair<int, int>> groupsets =
    groups == 2 ? std::vector<std::pair<int, int>>{{0, 1}}
                : std::vector<std::pair<int, int>>{{0, 0}, {1, static_cast<int>(groups) - 1}};
  auto problem = MakeProblem(groups, groupsets, false, fission);
  const auto& layout = problem->GetFluxMomentLayout();
  const auto nodes = layout.GetNumLocalNodes();
  auto& phi = problem->GetPhiOldLocal();
  phi.Fill(0.0);
  {
    auto values = phi.Data();
    for (std::uint64_t node = 0; node < nodes; ++node)
    {
      values[layout.MapDOF(node, 0, 0)] = first_flux;
      values[layout.MapDOF(node, 0, 1)] = second_flux;
    }
  }

  const auto source = problem->GetActiveSetSourceFunction();
  const auto& groupset = problem->GetGroupsets().front();
  const auto block = problem->GetFluxBlock(groupset);
  const auto flags = APPLY_WGS_FISSION_SOURCES | APPLY_AGS_FISSION_SOURCES;
  GroupsetBlockedVector reference(layout.GetBlockSizes());
  reference.Fill(0.0);
  source(groupset, reference.Blocks(), phi.ConstBlocks(), flags);
  const auto expected = std::as_const(reference).Block(block);
  bool any_expected = std::ranges::find(expected, first_source) != expected.end();
  mpi_comm.all_reduce(any_expected, mpi::op::logical_or<bool>());
  EXPECT_TRUE(any_expected);

  const auto actual = AssembleAndDownload(*problem, groupset, flags, source);
  ASSERT_EQ(actual.size(), expected.size());
  for (std::size_t i = 0; i < actual.size(); ++i)
    EXPECT_EQ(actual[i], expected[i]) << "groups " << groups << ", entry " << i;
}

} // namespace

TEST(DeviceSourceKernelsTest, MatchesHostSourceAcrossGroupsetShapes)
{
  if (not UseGPU())
    GTEST_SKIP() << "Requires device sweeps";

  struct Shape
  {
    unsigned int groups;
    std::vector<std::pair<int, int>> groupsets;
  };
  // The widths 2 and 3 exercise partial device tiles.
  const Shape shapes[] = {{5, {{0, 1}, {2, 4}}}, {8, {{0, 7}}}, {1, {{0, 0}}}};
  for (const auto& shape : shapes)
    for (const bool precursors : {true, false})
    {
      SCOPED_TRACE(::testing::Message()
                   << "groups " << shape.groups << ", precursors " << precursors);
      CheckSourceMatchesHost(shape.groups, shape.groupsets, precursors);
    }
}

TEST(DeviceSourceKernelsTest, FactoredFissionRecoversFiniteOutput)
{
  if (not UseGPU())
    GTEST_SKIP() << "Requires device sweeps";

  // The shared sum 2x overflows, while the first two source moments x and x/2 are finite.
  const double x = 0.75 * std::numeric_limits<double>::max();
  for (unsigned int groups : {2U, 32U})
    CheckFactoredFission(groups, Fission::PROMPT_OVERFLOW_CHECK, x, x, x);

  // The first row begins [2^900, 2^-100]. The normalized term underflows, but the source is 2^-200.
  for (unsigned int groups : {2U, 32U})
    CheckFactoredFission(
      groups, Fission::PROMPT_UNDERFLOW_CHECK, 0.0, std::ldexp(1.0, -100), std::ldexp(1.0, -200));
}
