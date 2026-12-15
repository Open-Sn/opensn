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

/// Read a physical name that Gmsh wrote between double quotes. Gmsh writes the characters as they
/// are, without escapes, so a backslash is part of the name. Spaces are kept.
inline bool
ReadGmshQuotedName(std::istream& in, std::string& name)
{
  char quote = 0;
  if (not(in >> quote) or quote != '"')
    return false;
  // Reaching the end of the input before the closing quote sets eofbit but not failbit.
  return std::getline(in, name, '"') and not in.eof();
}

} // namespace opensn
