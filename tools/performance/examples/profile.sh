#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2027 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
# OpenSnExamples invokes $OPENSN under mpirun for both test.py and the coupled test.
set -euo pipefail

options=('--caliper=runtime-report(calc.inclusive=true,output=stdout),max_column_width=80')
rank=${OMPI_COMM_WORLD_RANK:-${PMI_RANK:?Missing MPI rank}}
if [[ $rank != 0 ]]; then
    exec "$OPENSN_EXE" "${options[@]}" "$@"
fi

# Rank zero prints the MPI report. Preserve its stdout for the numerical checks.
ranks=${OMPI_COMM_WORLD_SIZE:-${PMI_SIZE:?Missing MPI size}}
if [[ $1 != -i ]]; then
    echo "Expected -i INPUT from the examples runner" >&2
    exit 1
fi
root=$(realpath "$EXAMPLES_ROOT")
input=$(realpath "$2")
if [[ $input != "$root/"* ]]; then
    echo "Input outside the examples checkout: $input" >&2
    exit 1
fi
log="$PROFILE_DIR/${input#"$root/"}.np$ranks.log"
mkdir -p "$(dirname "$log")"
"$OPENSN_EXE" "${options[@]}" "$@" | tee -a "$log"
