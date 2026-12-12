#include "framework/utils/utils.h"
#include "framework/parameters/input_parameters.h"
#include "framework/data_types/allowable_range.h"
#include <gmock/gmock.h>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

InputParameters
GetInputParameters()
{
  InputParameters params;
  params.AddRequiredParameter<std::string>("name", "Name");
  return params;
}

} // namespace

TEST(ParametersTest, AssignAParameter)
{
  ParameterBlock name("name", "this_is_my_name");

  ParameterBlock input("params");
  input.AddParameter(name);

  auto params = GetInputParameters();
  params.AssignParameters(input);

  EXPECT_EQ(params.GetParamValue<std::string>("name"), "this_is_my_name");
}

TEST(ParametersTest, AssignNonexistentParameter)
{
  ParameterBlock non("non-existent", 42.);

  ParameterBlock input("params");
  input.AddParameter(non);

  auto params = GetInputParameters();
  EXPECT_THROW(params.AssignParameters(input), std::invalid_argument);
}

TEST(ParametersTest, AssignIncorrectlyTypedParameter)
{
  ParameterBlock name("name", 42.);

  ParameterBlock input("params");
  input.AddParameter(name);

  auto params = GetInputParameters();
  EXPECT_THROW(params.AssignParameters(input), std::invalid_argument);
}

TEST(ParametersTest, RequiredMissingAndRenamed)
{
  InputParameters params;
  params.SetObjectType("UnitTest");
  params.AddRequiredParameter<int>("count", "Count");

  ParameterBlock input_missing("params");
  EXPECT_THROW(params.AssignParameters(input_missing), std::invalid_argument);

  params.MarkParameterRenamed("count", "Use new_count instead");
  ParameterBlock input_with_old("params");
  input_with_old.AddParameter(ParameterBlock("count", 3));
  EXPECT_THROW(params.AssignParameters(input_with_old), std::invalid_argument);
}

TEST(ParametersTest, DeprecationAndConstraints)
{
  InputParameters params;
  params.SetObjectType("UnitTest");
  params.AddOptionalParameter<int>("mode", 1, "Mode");
  params.AddOptionalParameter<double>("scale", 1.0, "Scale");

  params.MarkParameterDeprecatedError("mode", "Deprecated mode");
  params.ConstrainParameterRange("scale", AllowableRangeLowHighLimit::New(0.0, 2.0));

  ParameterBlock input("params");
  input.AddParameter(ParameterBlock("mode", 2));
  input.AddParameter(ParameterBlock("scale", 3.0));

  EXPECT_THROW(params.AssignParameters(input), std::runtime_error);

  ParameterBlock input_bad_scale("params");
  input_bad_scale.AddParameter(ParameterBlock("scale", 3.0));
  EXPECT_THROW(params.AssignParameters(input_bad_scale), std::invalid_argument);
}

TEST(ParametersTest, ArrayElementsKeepIndexOrder)
{
  // Appended in index order, past "9" where string and numeric order differ.
  ParameterBlock in_order("in_order");
  in_order.ChangeToArray();
  std::vector<int> expected;
  for (int k = 0; k < 25; ++k)
  {
    in_order.AddParameter(std::to_string(k), 100 + k);
    expected.push_back(100 + k);
  }
  EXPECT_EQ(in_order.GetVectorValue<int>(), expected);

  // From a std::vector.
  EXPECT_EQ(ParameterBlock("from_vector", expected).GetVectorValue<int>(), expected);

  // Added out of order: sorted by index.
  ParameterBlock out_of_order("out_of_order");
  out_of_order.ChangeToArray();
  out_of_order.AddParameter("1", 11);
  out_of_order.AddParameter("0", 10);
  out_of_order.AddParameter("2", 12);
  EXPECT_EQ(out_of_order.GetVectorValue<int>(), std::vector<int>({10, 11, 12}));

  // With a gap: the name equal to the size goes before the larger index.
  ParameterBlock with_gap("with_gap");
  with_gap.ChangeToArray();
  with_gap.AddParameter("0", 10);
  with_gap.AddParameter("5", 15);
  with_gap.AddParameter("2", 12);
  EXPECT_EQ(with_gap.GetVectorValue<int>(), std::vector<int>({10, 12, 15}));

  // A duplicate index is rejected.
  EXPECT_THROW(in_order.AddParameter("3", 0), std::invalid_argument);
  EXPECT_THROW(with_gap.AddParameter("5", 0), std::invalid_argument);

  // A block converted to an array is sorted by index, not by name. Here the names sorted as
  // strings would end in "9" (= size - 1), but sorted as indices they end in "10", so adding
  // "10" again takes the checked path and is rejected.
  ParameterBlock converted("converted");
  for (int k = 0; k <= 10; ++k)
    if (k != 7)
      converted.AddParameter(std::to_string(k), 100 + k);
  converted.ChangeToArray();
  EXPECT_EQ(converted.GetVectorValue<int>(),
            std::vector<int>({100, 101, 102, 103, 104, 105, 106, 108, 109, 110}));
  EXPECT_THROW(converted.AddParameter("10", 0), std::invalid_argument);

  // A name that is not an index is rejected, and the block is left unchanged.
  ParameterBlock not_indexed("not_indexed");
  not_indexed.AddParameter("10", 110);
  not_indexed.AddParameter("9", 109);
  not_indexed.AddParameter("x", 0);
  EXPECT_THROW(not_indexed.ChangeToArray(), std::logic_error);
  EXPECT_EQ(not_indexed.GetType(), ParameterBlockType::BLOCK);
  std::vector<std::string> names;
  for (const auto& param : not_indexed.GetParameters())
    names.push_back(param.GetName());
  EXPECT_EQ(names, std::vector<std::string>({"10", "9", "x"}));
}

TEST(ParametersTest, IntegerForFloatParameter)
{
  InputParameters params;
  params.SetObjectType("UnitTest");
  params.AddOptionalParameter<double>("tolerance", 1.0e-6, "Tolerance");
  params.AddOptionalParameter<int>("count", 1, "Count");
  params.ConstrainParameterRange("tolerance", AllowableRangeLowHighLimit::New(0.0, 10.0));

  ParameterBlock input("params");
  input.AddParameter(ParameterBlock("tolerance", 2));
  params.AssignParameters(input);
  EXPECT_EQ(params.GetParamValue<double>("tolerance"), 2.0);

  // The range of the floating point parameter applies to the converted value.
  ParameterBlock out_of_range("params");
  out_of_range.AddParameter(ParameterBlock("tolerance", 20));
  EXPECT_THROW(params.AssignParameters(out_of_range), std::invalid_argument);

  // A floating point value is not converted to an integer.
  ParameterBlock float_for_integer("params");
  float_for_integer.AddParameter(ParameterBlock("count", 2.5));
  EXPECT_THROW(params.AssignParameters(float_for_integer), std::invalid_argument);
}

TEST(ParametersTest, ArrayOfIntegersAndFloats)
{
  ParameterBlock edges("edges");
  edges.ChangeToArray();
  edges.AddParameter("0", 0);
  edges.AddParameter("1", 1.5);
  edges.AddParameter("2", 3);
  EXPECT_EQ(edges.GetVectorValue<double>(), std::vector<double>({0.0, 1.5, 3.0}));
  // An integer array is not read as floating point values with a fractional entry.
  EXPECT_THROW(edges.GetVectorValue<int>(), std::logic_error);

  ParameterBlock with_string("with_string");
  with_string.ChangeToArray();
  with_string.AddParameter("0", 1.0);
  with_string.AddParameter("1", std::string("two"));
  EXPECT_THROW(with_string.GetVectorValue<double>(), std::logic_error);

  ParameterBlock negative("negative");
  negative.ChangeToArray();
  negative.AddParameter("0", 1);
  negative.AddParameter("1", -1);
  EXPECT_THROW(negative.GetVectorValue<unsigned int>(), std::logic_error);
}

TEST(ParametersTest, ArrayEntryOutOfRangeOfType)
{
  ParameterBlock counts("counts");
  counts.ChangeToArray();
  counts.AddParameter("0", 1);
  counts.AddParameter("1", int64_t{4294967297});
  EXPECT_EQ(counts.GetVectorValue<int64_t>(), std::vector<int64_t>({1, 4294967297}));
  EXPECT_THROW(counts.GetVectorValue<int>(), std::out_of_range);
  EXPECT_THROW(counts.GetVectorValue<unsigned int>(), std::out_of_range);

  // A negative entry for an unsigned type is a sign error, not a range error.
  ParameterBlock negative("negative");
  negative.ChangeToArray();
  negative.AddParameter("0", -1);
  try
  {
    negative.GetVectorValue<unsigned int>();
    ADD_FAILURE() << "A negative entry was accepted for an unsigned type.";
  }
  catch (const std::logic_error& exc)
  {
    EXPECT_EQ(dynamic_cast<const std::out_of_range*>(&exc), nullptr)
      << "A negative entry was reported as out of range.";
  }
}

namespace
{

/// Returns the message of the exception that assigning a nonexistent parameter throws.
std::string
NonexistentParameterMessage(InputParameters params)
{
  ParameterBlock input("params");
  input.AddParameter(ParameterBlock("name", std::string("block")));
  input.AddParameter(ParameterBlock("non-existent", 42.));
  try
  {
    params.AssignParameters(input);
  }
  catch (const std::invalid_argument& exc)
  {
    return exc.what();
  }
  ADD_FAILURE() << "Assigning a nonexistent parameter did not throw std::invalid_argument.";
  return "";
}

} // namespace

// An input error names the block that rejected the input, and never a placeholder scope.
TEST(ParametersTest, InputErrorNamesTheBlock)
{
  using ::testing::HasSubstr;
  using ::testing::Not;
  using ::testing::StartsWith;

  const auto unnamed = NonexistentParameterMessage(GetInputParameters());
  EXPECT_THAT(unnamed, StartsWith("Input error:\n"));
  EXPECT_THAT(unnamed, HasSubstr("Invalid param \"non-existent\" supplied."));
  EXPECT_THAT(unnamed, Not(HasSubstr("Unknown Scope")));

  auto scoped = GetInputParameters();
  scoped.SetErrorOriginScope("Test options");
  EXPECT_THAT(NonexistentParameterMessage(scoped), StartsWith("Input error in Test options:\n"));

  // CreateObject sets the scope and the object type to the same name, which is printed once.
  auto created = GetInputParameters();
  created.SetObjectType("test::Object");
  created.SetErrorOriginScope("test::Object");
  EXPECT_THAT(NonexistentParameterMessage(created), StartsWith("Input error in test::Object:\n"));
}

namespace
{

/// Returns the message of the exception of type E that `action` throws.
template <typename E, typename Action>
std::string
ThrownMessage(Action action)
{
  try
  {
    action();
  }
  catch (const E& exc)
  {
    return exc.what();
  }
  ADD_FAILURE() << "The action did not throw the expected exception type.";
  return "";
}

/// A block with the scope "Test block", set before its parameter is added, and the value -1
/// assigned to its integer parameter "count".
InputParameters
ScopedBlockWithCount()
{
  InputParameters params;
  params.SetErrorOriginScope("Test block");
  params.AddRequiredParameter<int>("count", "Count");
  ParameterBlock input("params");
  input.AddParameter(ParameterBlock("count", -1));
  params.AssignParameters(input);
  return params;
}

} // namespace

// The scope of a block reaches parameters added after it is set and values assigned to them.
TEST(ParametersTest, ScopeReachesEveryParameter)
{
  using ::testing::HasSubstr;
  using ::testing::StartsWith;

  const auto params = ScopedBlockWithCount();
  EXPECT_EQ(params.GetParam("count").GetErrorOriginScope(), "Test block");

  const auto message =
    ThrownMessage<std::logic_error>([&] { params.GetParamValue<unsigned int>("count"); });
  EXPECT_THAT(message, StartsWith("Test block: Parameter \"count\": "));
  EXPECT_THAT(message, HasSubstr("-1 is negative"));
}

// A parameter that is changed to optional or required keeps the scope of its block, so reading its
// default reports the scope without an assignment.
TEST(ParametersTest, ChangedParameterKeepsTheScope)
{
  using ::testing::StartsWith;

  InputParameters params;
  params.SetObjectType("test::Object");
  params.AddRequiredParameter<int>("count", "Count");
  params.AddOptionalParameter("limit", 1, "Limit");

  params.ChangeExistingParamToOptional("count", -1);
  EXPECT_EQ(params.GetParam("count").GetErrorOriginScope(), "test::Object");
  EXPECT_THAT(ThrownMessage<std::logic_error>([&] { params.GetParamValue<unsigned int>("count"); }),
              StartsWith("test::Object: Parameter \"count\": "));

  params.ChangeExistingParamToRequired<int>("limit");
  EXPECT_EQ(params.GetParam("limit").GetErrorOriginScope(), "test::Object");
}

// The object type of a block is also its error scope.
TEST(ParametersTest, ObjectTypeIsTheScope)
{
  using ::testing::StartsWith;

  auto params = GetInputParameters();
  params.SetObjectType("test::Object");
  EXPECT_EQ(params.GetErrorOriginScope(), "test::Object");
  EXPECT_THAT(ThrownMessage<std::out_of_range>([&] { params.GetParam("missing"); }),
              StartsWith("test::Object: Parameter \"missing\" is not present."));
}

// Parameter errors describe the parameter and the value, not the C++ function that failed.
TEST(ParametersTest, ErrorsShowNoCppSignatures)
{
  using ::testing::HasSubstr;
  using ::testing::Not;

  const auto params = ScopedBlockWithCount();
  const std::vector<std::string> messages = {
    ThrownMessage<std::out_of_range>([&] { params.GetParam("missing"); }),
    ThrownMessage<std::out_of_range>([&] { params.GetParam(size_t{7}); }),
    ThrownMessage<std::logic_error>([&] { params.GetParamValue<std::string>("count"); }),
    ThrownMessage<std::logic_error>([&] { params.GetParamValue<unsigned int>("count"); }),
    ThrownMessage<std::logic_error>(
      [&] { params.RequireParameterBlockTypeIs("count", ParameterBlockType::ARRAY); }),
  };
  for (const auto& message : messages)
  {
    EXPECT_THAT(message, Not(HasSubstr("opensn::"))) << message;
    EXPECT_THAT(message, Not(HasSubstr("[with"))) << message;
    EXPECT_THAT(message, Not(HasSubstr("[T ="))) << message;
    EXPECT_THAT(message, HasSubstr("Parameter ")) << message;
  }
}
