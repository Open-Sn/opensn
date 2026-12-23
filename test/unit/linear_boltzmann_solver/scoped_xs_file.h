// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <filesystem>
#include <system_error>
#include <utility>

namespace opensn::test
{

class ScopedXSFile
{
public:
  explicit ScopedXSFile(std::filesystem::path path) : path_(std::move(path)) {}
  ~ScopedXSFile()
  {
    std::error_code error;
    std::filesystem::remove(path_, error);
  }

  ScopedXSFile(const ScopedXSFile&) = delete;
  ScopedXSFile& operator=(const ScopedXSFile&) = delete;

private:
  std::filesystem::path path_;
};

} // namespace opensn::test
