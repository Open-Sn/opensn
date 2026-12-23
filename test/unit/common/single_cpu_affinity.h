// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#ifdef __linux__

#include <sched.h>

namespace opensn
{

/// Restrict the calling thread to one CPU and restore its CPUs on destruction.
class SingleCPUAffinity
{
public:
  SingleCPUAffinity()
  {
    CPU_ZERO(&original_);
    if (sched_getaffinity(0, sizeof(original_), &original_) != 0)
      return;
    for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu)
      if (CPU_ISSET(cpu, &original_))
      {
        cpu_set_t single;
        CPU_ZERO(&single);
        CPU_SET(cpu, &single);
        active_ = sched_setaffinity(0, sizeof(single), &single) == 0;
        return;
      }
  }

  ~SingleCPUAffinity()
  {
    if (active_)
      sched_setaffinity(0, sizeof(original_), &original_);
  }

  SingleCPUAffinity(const SingleCPUAffinity&) = delete;
  SingleCPUAffinity& operator=(const SingleCPUAffinity&) = delete;

  /// Return true if the thread is restricted to one CPU.
  bool IsActive() const { return active_; }

private:
  cpu_set_t original_{};
  bool active_ = false;
};

} // namespace opensn

#endif
