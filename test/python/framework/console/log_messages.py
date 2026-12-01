#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
The Python logging functions Log, LogWarning, and LogError (2 ranks).

Each logged line starts with the rank and the elapsed program time, so the rank is word 0 and the
time is word 1. A rank-0 message is printed by rank 0, an all-ranks message also by rank 1, and
every line of a multi-line message carries the prefix. A warning carries its label after the
prefix. An error goes to standard error, which the checks do not read, so the test checks only that
LogError returns. A verbosity above 2 is rejected with ValueError.
"""

if "opensn_console" not in globals():
    from pyopensn.context import Log, LogWarning, LogError

if __name__ == "__main__":
    Log("PY_LOG_ROOT 1")
    Log("PY_LOG_ALL_RANKS 1", all_ranks=True)
    Log("PY_LOG_LINE_A 1\nPY_LOG_LINE_B 1")
    LogWarning("PY_LOG_WARNING 1")
    LogError("PY_LOG_ERROR 1")
    Log("PY_LOG_ERROR_RETURNED 1")

    try:
        Log("PY_LOG_BAD_VERBOSITY", verbosity=3)
        rejected = 0
    except ValueError:
        rejected = 1
    Log(f"PY_LOG_BAD_VERBOSITY_REJECTED {rejected}")
