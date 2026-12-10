// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/unknown_manager/unknown_manager.h"
#include "framework/utils/error.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"

namespace opensn
{

std::size_t
UnknownManager::AddUnknown(UnknownType unk_type, unsigned int dimension)
{
  std::size_t last_unknown_end = 0;
  if (not unknowns.empty())
    last_unknown_end = unknowns.back().GetMapEnd() + 1;

  if (unk_type == UnknownType::SCALAR)
  {
    unknowns.emplace_back(UnknownType::SCALAR, 1, last_unknown_end);
    unknowns.back().name = "Unknown_" + std::to_string(unknowns.size() - 1);
  }
  else if (unk_type == UnknownType::VECTOR_2)
  {
    unknowns.emplace_back(UnknownType::VECTOR_2, 2, last_unknown_end);
    unknowns.back().name = "Unknown_" + std::to_string(unknowns.size() - 1);
  }
  else if (unk_type == UnknownType::VECTOR_3)
  {
    unknowns.emplace_back(UnknownType::VECTOR_3, 3, last_unknown_end);
    unknowns.back().name = "Unknown_" + std::to_string(unknowns.size() - 1);
  }
  else if (unk_type == UnknownType::VECTOR_N)
  {
    if (dimension == 0)
    {
      std::ostringstream oss;
      oss << "UnknownManager: An unknown of type VECTOR_N must have a positive dimension.";
      OpenSnRuntimeError(oss.str());
    }

    unknowns.emplace_back(UnknownType::VECTOR_N, dimension, last_unknown_end);
    unknowns.back().name = "Unknown_" + std::to_string(unknowns.size() - 1);
  }
  else
    OpenSnRuntimeError("UnknownManager: The unknown type is not supported.");

  return unknowns.size();
}

std::size_t
UnknownManager::MapUnknown(std::size_t unknown_id, unsigned int component) const
{
  if (unknown_id >= unknowns.size())
  {
    std::ostringstream oss;
    oss << "UnknownManager: Unknown " << unknown_id << " does not exist. The manager has "
        << unknowns.size() << " unknowns.";
    OpenSnRuntimeError(oss.str());
  }
  return unknowns[unknown_id].GetMap(component);
}

std::size_t
UnknownManager::GetTotalUnknownStructureSize() const
{
  if (unknowns.empty())
    return 0;

  return unknowns.back().GetMapEnd() + 1;
}

void
UnknownManager::SetUnknownNumOffBlockConnections(std::size_t unknown_id, int num_conn)
{
  if (unknown_id >= unknowns.size())
  {
    std::ostringstream oss;
    oss << "UnknownManager: Unknown " << unknown_id << " does not exist. The manager has "
        << unknowns.size() << " unknowns.";
    OpenSnRuntimeError(oss.str());
  }

  for (auto& val : unknowns[unknown_id].num_off_block_connections)
    val = num_conn;
}

void
UnknownManager::SetUnknownComponentNumOffBlockConnections(std::size_t unknown_id,
                                                          unsigned int component,
                                                          int num_conn)
{
  if (unknown_id >= unknowns.size())
  {
    std::ostringstream oss;
    oss << "UnknownManager: Unknown " << unknown_id << " does not exist. The manager has "
        << unknowns.size() << " unknowns.";
    OpenSnRuntimeError(oss.str());
  }

  if (component < 0 or component >= unknowns[unknown_id].num_components)
  {
    std::ostringstream oss;
    oss << "UnknownManager: Component " << component << " of unknown " << unknown_id
        << " does not exist. The unknown has " << unknowns[unknown_id].num_components
        << " components.";
    OpenSnRuntimeError(oss.str());
  }

  unknowns[unknown_id].num_off_block_connections[component] = num_conn;
}

void
UnknownManager::SetUnknownName(std::size_t unknown_id, const std::string& unk_name)
{
  if (unknown_id >= unknowns.size())
  {
    std::ostringstream oss;
    oss << "UnknownManager: Unknown " << unknown_id << " does not exist. The manager has "
        << unknowns.size() << " unknowns.";
    OpenSnRuntimeError(oss.str());
  }

  unknowns[unknown_id].name = unk_name;
}

void
UnknownManager::SetUnknownComponentName(std::size_t unknown_id,
                                        unsigned int component,
                                        const std::string& component_name)
{
  if (unknown_id >= unknowns.size())
  {
    std::ostringstream oss;
    oss << "UnknownManager: Unknown " << unknown_id << " does not exist. The manager has "
        << unknowns.size() << " unknowns.";
    OpenSnRuntimeError(oss.str());
  }

  if (component < 0 or component >= unknowns[unknown_id].num_components)
  {
    std::ostringstream oss;
    oss << "UnknownManager: Component " << component << " of unknown " << unknown_id
        << " does not exist. The unknown has " << unknowns[unknown_id].num_components
        << " components.";
    OpenSnRuntimeError(oss.str());
  }

  unknowns[unknown_id].component_names[component] = component_name;
}

} // namespace opensn
