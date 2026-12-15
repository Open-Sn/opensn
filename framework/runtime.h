// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "mpicpp-lite/mpicpp-lite.h"
#include "caliper/cali-manager.h"
#include <utility>
#include <vector>
#include <string>
#include <stdexcept>
#include <memory>
#include <filesystem>

namespace mpi = mpicpp_lite;

namespace opensn
{

static const std::string program = "OpenSn";

class Timer;

extern mpi::Communicator mpi_comm;
extern Timer program_timer;
extern bool use_caliper;
extern std::string cali_config;
extern cali::ConfigManager cali_mgr;
extern std::filesystem::path input_path;
extern unsigned int opensn_num_threads;

/**
 * Parses a value of the ``OPENSN_NUM_THREADS`` environment variable.
 *
 * The value must be a positive decimal integer that fits in ``unsigned int``, with no sign,
 * whitespace, or other characters. A null pointer (the variable is unset) or any other value gives
 * one thread.
 */
unsigned int ParseOpenSnNumThreads(const char* value);

/// Initializes all necessary items
int Initialize();

/// Finalize the run
void Finalize();

/**
 * Returns the version that OpenSn reports: VERSION.txt for a clean checkout of its release tag or
 * a source tree without git metadata, and otherwise VERSION.txt with the commit it was built from,
 * as in 1.2.3+g0123abcde, with .dirty when tracked files had changes. Defined in a source file that
 * the build generates.
 */
std::string GetVersionStr();

} // namespace opensn
