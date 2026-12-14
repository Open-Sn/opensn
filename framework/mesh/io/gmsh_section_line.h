// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <istream>
#include <string>

namespace opensn
{

/// Match section markers on files from either LF or CRLF platforms.
/// Do not trim quoted names or modify the binary records between markers.
inline bool
ReadGmshSectionLine(std::istream& file, std::string& line)
{
  if (not std::getline(file, line))
    return false;
  if (not line.empty() and line.back() == '\r')
    line.pop_back();
  return true;
}

} // namespace opensn
