// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_app.h"
#include "python/lib/run_console.h"

int
main(int argc, char** argv)
{
  return opensnpy::RunConsole<opensnpy::PyApp>(argc, argv);
}
