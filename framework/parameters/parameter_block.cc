// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/parameters/parameter_block.h"
#include <algorithm>
#include <memory>
#include <sstream>
#include <iostream>

namespace opensn
{

std::string
ParameterBlockTypeName(ParameterBlockType type)
{
  switch (type)
  {
    case ParameterBlockType::BOOLEAN:
      return "BOOLEAN";
    case ParameterBlockType::FLOAT:
      return "FLOAT";
    case ParameterBlockType::STRING:
      return "STRING";
    case ParameterBlockType::INTEGER:
      return "INTEGER";
    case ParameterBlockType::ARRAY:
      return "ARRAY";
    case ParameterBlockType::BLOCK:
      return "BLOCK";
    case ParameterBlockType::USER_DATA:
      return "USER_DATA";
    default:
      throw std::logic_error("ParameterBlockTypeName: No name is associated with the type.");
  }
}

void
ParameterBlock::SetBlockName(const std::string& name)
{
  name_ = name;
}

ParameterBlock::ParameterBlock(std::string name)
  : type_(ParameterBlockType::BLOCK), name_(std::move(name)), value_ptr_(nullptr)
{
}

ParameterBlock::ParameterBlock(const ParameterBlock& other)
  : type_(other.type_),
    name_(other.name_),
    parameters_(other.parameters_),
    error_origin_scope_(other.error_origin_scope_)
{
  if (other.value_ptr_)
    value_ptr_ = std::make_unique<Varying>(*other.value_ptr_);
}

ParameterBlock&
ParameterBlock::operator=(const ParameterBlock& other)
{
  if (this != &other)
  {
    type_ = other.type_;
    name_ = other.name_;
    if (other.value_ptr_)
      value_ptr_ = std::make_unique<Varying>(*other.value_ptr_);
    parameters_ = other.parameters_;
    error_origin_scope_ = other.error_origin_scope_;
  }

  return *this;
}

ParameterBlock&
ParameterBlock::operator=(ParameterBlock&& other) noexcept
{
  if (this != &other)
  {
    std::swap(type_, other.type_);
    std::swap(name_, other.name_);
    std::swap(value_ptr_, other.value_ptr_);
    std::swap(parameters_, other.parameters_);
    std::swap(error_origin_scope_, other.error_origin_scope_);
  }

  return *this;
}

// Accessors
ParameterBlockType
ParameterBlock::GetType() const
{
  return type_;
}

bool
ParameterBlock::IsScalar() const
{
  return (type_ >= ParameterBlockType::BOOLEAN and type_ <= ParameterBlockType::INTEGER);
}
std::string
ParameterBlock::GetTypeName() const
{
  return ParameterBlockTypeName(type_);
}
std::string
ParameterBlock::GetName() const
{
  return name_;
}

const Varying&
ParameterBlock::GetValue() const
{
  switch (this->GetType())
  {
    case ParameterBlockType::BOOLEAN:
    case ParameterBlockType::FLOAT:
    case ParameterBlockType::STRING:
    case ParameterBlockType::INTEGER:
    case ParameterBlockType::USER_DATA:
    {
      if (value_ptr_ == nullptr)
        throw std::runtime_error(ErrorPrefix() + "Parameter \"" + GetName() + "\" has no value.");
      return *value_ptr_;
    }
    default:
      throw std::logic_error(ErrorPrefix() + "Parameter \"" + GetName() + "\" has type " +
                             ParameterBlockTypeName(GetType()) + ", which has no value.");
  }
}

size_t
ParameterBlock::GetNumParameters() const
{
  return parameters_.size();
}

const std::vector<ParameterBlock>&
ParameterBlock::GetParameters() const
{
  return parameters_;
}

bool
ParameterBlock::HasValue() const
{
  return value_ptr_ != nullptr;
}

// Mutators

void
ParameterBlock::ChangeToArray()
{
  if (parameters_.empty())
  {
    type_ = ParameterBlockType::ARRAY;
    return;
  }

  const auto& first_param = parameters_.front();
  for (const auto& param : parameters_)
    if (param.GetType() != first_param.GetType())
      throw std::logic_error(ErrorPrefix() + "Block \"" + GetName() +
                             "\" cannot become an array, because its parameters do not all have "
                             "the same type.");

  // An array is sorted by index, which SortParameters reads with std::stoi. Check every name
  // before changing anything, so that a name that is not an index leaves the block unchanged.
  for (const auto& param : parameters_)
  {
    try
    {
      static_cast<void>(std::stoi(param.GetName()));
    }
    catch (const std::exception&)
    {
      throw std::logic_error(ErrorPrefix() + "Block \"" + GetName() +
                             "\" cannot become an array, because parameter name \"" +
                             param.GetName() + "\" is not an integer index.");
    }
  }

  type_ = ParameterBlockType::ARRAY;
  // A block is sorted by name, but an array must be sorted by index ("9" before "10"). The
  // in-order fast path of AddParameter relies on this.
  SortParameters();
}

std::string
ParameterBlock::ErrorPrefix() const
{
  return error_origin_scope_.empty() ? "" : error_origin_scope_ + ": ";
}

std::string
ParameterBlock::MissingParameterStr(const std::string& parameter) const
{
  return "Parameter " + parameter + " is not present" +
         (GetName().empty() ? "" : " in block \"" + GetName() + "\"") + ".";
}

// NOLINTBEGIN(misc-no-recursion)
void
ParameterBlock::SetErrorOriginScope(const std::string& scope)
{
  error_origin_scope_ = scope;
  for (auto& param : parameters_)
    param.SetErrorOriginScope(scope);
}
// NOLINTEND(misc-no-recursion)

void
ParameterBlock::RequireBlockTypeIs(ParameterBlockType type) const
{
  if (GetType() != type)
    throw std::logic_error(ErrorPrefix() + "Parameter \"" + GetName() + "\" must have type " +
                           ParameterBlockTypeName(type) + ", but it has type " +
                           ParameterBlockTypeName(GetType()) + ".");
}

void
ParameterBlock::RequireParameter(const std::string& param_name) const
{
  if (not Has(param_name))
    throw std::logic_error(ErrorPrefix() + "Block \"" + GetName() + "\" requires parameter \"" +
                           param_name + "\".");
}

void
ParameterBlock::AddParameter(ParameterBlock block)
{
  // A parameter reports its errors with the scope of the block that holds it.
  if (not error_origin_scope_.empty())
    block.SetErrorOriginScope(error_origin_scope_);

  // Array elements are normally appended in index order ("0", "1", ...). The array is kept
  // sorted, so when its last name is size - 1, the name size cannot be a duplicate and appending
  // keeps the order. Skipping the duplicate scan and the sort makes building an N-element array
  // O(N) instead of O(N^2 log N).
  const auto num_params = parameters_.size();
  if (type_ == ParameterBlockType::ARRAY and block.GetName() == std::to_string(num_params) and
      (num_params == 0 or parameters_.back().GetName() == std::to_string(num_params - 1)))
  {
    parameters_.push_back(std::move(block));
    return;
  }

  for (const auto& param : parameters_)
    if (param.GetName() == block.GetName())
      throw std::invalid_argument(ErrorPrefix() + "Block \"" + GetName() +
                                  "\" already has parameter \"" + param.GetName() + "\".");
  parameters_.push_back(std::move(block));

  SortParameters();
}

void
ParameterBlock::SortParameters()
{
  struct AlphabeticFunctor
  {
    bool operator()(const ParameterBlock& paramA, const ParameterBlock& paramB)
    {
      return paramA.GetName() < paramB.GetName();
    }
  };

  struct AlphabeticNumericFunctor
  {
    bool operator()(const ParameterBlock& paramA, const ParameterBlock& paramB)
    {
      return std::stoi(paramA.GetName()) < std::stoi(paramB.GetName());
    }
  };

  // The different functor here is necessary when the parameters are guaranteed
  // to have integer names that were converted to strings. It never showed up
  // because we were not testing with enough values. Essentially "11" < "2" in
  // the realm of strings but not in integer world.
  if (this->GetType() != ParameterBlockType::ARRAY)
    std::sort(parameters_.begin(), parameters_.end(), AlphabeticFunctor());
  else
    std::sort(parameters_.begin(), parameters_.end(), AlphabeticNumericFunctor());
}

bool
ParameterBlock::Has(const std::string& param_name) const
{
  return std::any_of(parameters_.begin(),
                     parameters_.end(),
                     [&param_name](const ParameterBlock& param)
                     { return param.name_ == param_name; });
}

ParameterBlock&
ParameterBlock::GetParam(const std::string& param_name)
{
  for (auto& param : parameters_)
    if (param.GetName() == param_name)
      return param;

  throw std::out_of_range(ErrorPrefix() + MissingParameterStr("\"" + param_name + "\""));
}

ParameterBlock&
ParameterBlock::GetParam(size_t index)
{
  try
  {
    return parameters_.at(index);
  }
  catch (const std::out_of_range& oor)
  {
    throw std::out_of_range(ErrorPrefix() +
                            MissingParameterStr("with index " + std::to_string(index)));
  }
}

const ParameterBlock&
ParameterBlock::GetParam(const std::string& param_name) const
{
  for (const auto& param : parameters_)
    if (param.GetName() == param_name)
      return param;

  throw std::out_of_range(ErrorPrefix() + MissingParameterStr("\"" + param_name + "\""));
}

const ParameterBlock&
ParameterBlock::GetParam(size_t index) const
{
  try
  {
    return parameters_.at(index);
  }
  catch (const std::out_of_range& oor)
  {
    throw std::out_of_range(ErrorPrefix() +
                            MissingParameterStr("with index " + std::to_string(index)));
  }
}

//  NOLINTBEGIN(misc-no-recursion)
void
ParameterBlock::RecursiveDumpToString(std::string& outstr, const std::string& offset) const
{
  outstr += offset + this->GetName() + " = \n";
  outstr += offset + "{\n";

  if (HasValue())
    outstr += value_ptr_->PrintStr();

  for (const auto& param : parameters_)
  {

    switch (param.GetType())
    {
      case ParameterBlockType::BOOLEAN:
      {
        outstr += offset + "  " + param.GetName() + " = ";
        const bool value = param.GetValue().GetBoolValue();
        outstr += std::string(value ? "true" : "false") + ",\n";
        break;
      }
      case ParameterBlockType::FLOAT:
      {
        outstr += offset + "  " + param.GetName() + " = ";
        const double value = param.GetValue().GetFloatValue();
        outstr += std::to_string(value) + ",\n";
        break;
      }
      case ParameterBlockType::STRING:
      {
        outstr += offset + "  " + param.GetName() + " = ";
        const auto& value = param.GetValue().GetStringValue();
        outstr += "\"" + value + "\",\n";
        break;
      }
      case ParameterBlockType::INTEGER:
      {
        outstr += offset + "  " + param.GetName() + " = ";
        const int64_t value = param.GetValue().GetIntegerValue();
        outstr += std::to_string(value) + ",\n";
        break;
      }
      case ParameterBlockType::ARRAY:
      case ParameterBlockType::BLOCK:
      {
        param.RecursiveDumpToString(outstr, offset + "  ");
        break;
      }
      default:
        break;
    }
  } // for parameter

  outstr += offset + "}\n";
}
// NOLINTEND(misc-no-recursion)

//  NOLINTBEGIN(misc-no-recursion)
void
ParameterBlock::RecursiveDumpToJSON(std::string& outstr) const
{
  if (HasValue())
  {
    outstr += value_ptr_->PrintStr(false);
    return;
  }

  outstr += (this->GetType() == ParameterBlockType::ARRAY ? "[" : "{");
  for (const auto& param : parameters_)
  {

    switch (param.GetType())
    {
      case ParameterBlockType::BOOLEAN:
      {
        outstr += "\"" + param.GetName() + "\" = ";
        const bool value = param.GetValue().GetBoolValue();
        outstr += std::string(value ? "true" : "false") + ",\n";
        break;
      }
      case ParameterBlockType::FLOAT:
      {
        outstr += "\"" + param.GetName() + "\" = ";
        const double value = param.GetValue().GetFloatValue();
        outstr += std::to_string(value) + ",\n";
        break;
      }
      case ParameterBlockType::STRING:
      {
        outstr += "\"" + param.GetName() + "\" = ";
        const auto& value = param.GetValue().GetStringValue();
        outstr += "\"" + value + "\",\n";
        break;
      }
      case ParameterBlockType::INTEGER:
      {
        outstr += "\"" + param.GetName() + "\" = ";
        const int64_t value = param.GetValue().GetIntegerValue();
        outstr += std::to_string(value) + ",\n";
        break;
      }
      case ParameterBlockType::ARRAY:
      case ParameterBlockType::BLOCK:
      {
        param.RecursiveDumpToJSON(outstr);
        break;
      }
      default:
        break;
    }
  } // for parameter
  outstr += (this->GetType() == ParameterBlockType::ARRAY ? "]" : "}");
}
// NOLINTEND(misc-no-recursion)

} // namespace opensn
