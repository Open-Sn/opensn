// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/gpu/device_memory.h"
#include <array>
#include <cstddef>

#ifdef __OPENSN_WITH_GPU__
#include "external/caribou/caribou/device_memory_usage.hpp"
#endif

namespace opensn
{

#ifdef __OPENSN_WITH_GPU__

namespace
{

// Names in the order of the values of DeviceMemoryCategory
constexpr std::array<const char*, 9> category_names = {"sweep banks",
                                                       "face tables",
                                                       "sources",
                                                       "flux mirrors",
                                                       "comm staging",
                                                       "launch metadata",
                                                       "carriers",
                                                       "outflow",
                                                       "boundaries"};
static_assert(static_cast<std::size_t>(DeviceMemoryCategory::BOUNDARIES) + 1 ==
              category_names.size());
static_assert(category_names.size() < caribou::max_memory_categories);

const std::array<caribou::MemoryCategory, category_names.size()>&
GetCategories()
{
  static const auto categories = []
  {
    std::array<caribou::MemoryCategory, category_names.size()> ids{};
    for (std::size_t i = 0; i < category_names.size(); ++i)
      ids[i] = caribou::register_memory_category(category_names[i]);
    return ids;
  }();
  return categories;
}

} // namespace

void
RegisterDeviceMemoryCategories()
{
  GetCategories();
}

DeviceMemoryScope::DeviceMemoryScope(DeviceMemoryCategory category)
  : previous_(
      caribou::exchange_current_memory_category(GetCategories()[static_cast<std::size_t>(category)])
        .id)
{
}

DeviceMemoryScope::~DeviceMemoryScope()
{
  caribou::exchange_current_memory_category(caribou::MemoryCategory{previous_});
}

#else

void
RegisterDeviceMemoryCategories()
{
}

DeviceMemoryScope::DeviceMemoryScope(DeviceMemoryCategory /*category*/)
{
}

DeviceMemoryScope::~DeviceMemoryScope() = default;

void
LogDeviceMemoryCheck(const std::string& /*point*/, bool /*gpu_in_use*/)
{
}

#endif

} // namespace opensn
