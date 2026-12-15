# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Shared checks for the transient BDF2 inputs."""


def check_theta_rejected(solver):
    """Require the BDF2 initialization error for an explicit theta."""
    try:
        solver.Initialize()
    except ValueError as error:
        if "`theta` applies only to" not in str(error):
            raise
    else:
        raise RuntimeError("BDF2 accepted theta")
