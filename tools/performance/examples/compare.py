# SPDX-FileCopyrightText: 2027 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Compare the profiled OpenSnExamples runs in the examples workflow."""

import json
import math
import os
from pathlib import Path
import re
import runpy
import socket
from statistics import median
import subprocess
import sys


# A regression must exceed both the relative and absolute noise allowance.
LIMITS = {"seconds": (0.20, 5.0), "peak_host_gb": (0.10, 0.1)}


def expected_runs(examples):
    """Use the same case list as pytest, including separate setup invocations."""
    suite = runpy.run_path(str(examples / "test.py"))
    runs = []
    for case in suite["TEST_CASES"]:
        path, _, ranks, _, _, setup = suite["case_parameters"](case)
        if setup:
            filename, count = setup
            runs.append((Path(path).parent / filename, count))
        runs.append((Path(path), ranks))
    if not runs:
        raise ValueError("No examples selected")
    runs.append((Path("OpenFOAM_Electron_Converter/transport.py"), int(os.environ["OPENSN_RANKS"])))
    return runs


def read_profile(log, ranks):
    """Read Caliper's inclusive OpenSn maximum and OpenSn's sum of rank peak RSS."""
    text = log.read_text(errors="replace")

    def field(pattern):
        values = re.findall(pattern, text, re.MULTILINE)
        if len(values) != 1:
            raise ValueError(f"{log}: expected one match for {pattern}, found {len(values)}")
        return values[0]

    if int(field(r"Running OpenSn with (\d+) processes")) != ranks:
        raise ValueError(f"{log}: expected {ranks} MPI ranks")
    field(r"^Path +Min time/rank +Avg time/rank +Max time/rank +Time %")
    seconds = field(r"^OpenSn +[\d.]+ +[\d.]+ +([\d.]+) +[\d.]+ *$")
    memory = field(r"^Total peak host memory usage: +([\d.eE+-]+) +GB$")
    return {"seconds": float(seconds), "peak_host_gb": float(memory)}


def collect(examples, profiles):
    def revision(ref):
        return subprocess.check_output(
            ["git", "rev-parse", ref], cwd=examples, text=True).strip()

    cases = {}
    for path, ranks in expected_runs(examples):
        key = f"{path}.np{ranks}"
        metrics = read_profile(profiles / f"{key}.log", ranks)
        # A change to an example's mesh, data or scripts starts a new series for that example.
        cases[key] = dict(metrics, tree=revision(f"HEAD:{path.parts[0]}"))
    return {
        "opensn": os.environ["GITHUB_SHA"],
        "examples": revision("HEAD"),
        "run": os.environ["GITHUB_RUN_ID"],
        "environment": {
            "host": socket.gethostname(),
            "modules": os.environ["EXAMPLE_MODULES"],
            "threads": os.environ["OPENSN_NUM_THREADS"],
        },
        "cases": cases,
    }


def validate(report):
    if not report["cases"] or not report["environment"]:
        raise ValueError("Missing profile data")
    for key, case in report["cases"].items():
        for metric in LIMITS:
            value = case[metric]
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"{key}: invalid {metric} in run {report['run']}")


def compare(current, history):
    """Return a Markdown report and whether any metric failed."""
    validate(current)
    for previous in history:
        validate(previous)
    lines = [
        "## OpenSnExamples performance",
        f"OpenSn `{current['opensn']}` · OpenSnExamples `{current['examples']}`",
        f"Host `{current['environment']['host']}` · Prior successful scheduled runs "
        + (", ".join(str(item["run"]) for item in history) or "none"),
        "",
        "| Input and ranks | Samples | Seconds | Median s | Peak host GB | Median GB | Result |",
        "|---|---:|---:|---:|---:|---:|---|",
    ]
    failed = False
    for key, case in current["cases"].items():
        samples = [item["cases"][key] for item in history
                   if item["environment"] == current["environment"]
                   and key in item["cases"] and item["cases"][key]["tree"] == case["tree"]]
        row = [f"`{key}`", str(len(samples))]
        issues = []
        for metric, (relative, absolute) in LIMITS.items():
            value = case[metric]
            row.append(f"{value:.4f}")
            if not samples:
                row.append("—")
                continue
            base = median(sample[metric] for sample in samples)
            row.append(f"{base:.4f}")
            if value > base + max(absolute, relative * base):
                issues.append(f"{metric} +{value / base - 1:.1%}")
        failed |= bool(issues)
        row.append("**" + ", ".join(issues) + "**" if issues else ("pass" if samples else "new"))
        lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines), failed


def main():
    profiles = Path(os.environ["PROFILE_DIR"])
    current = collect(Path(os.environ["EXAMPLES_ROOT"]), profiles)
    validate(current)
    (profiles / "metrics.json").write_text(json.dumps(current, indent=2) + "\n")
    history = [json.loads((directory / "metrics.json").read_text())
               for directory in sorted(Path(sys.argv[1]).iterdir())]
    summary, failed = compare(current, history)
    with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as output:
        print(summary, file=output)
    print(summary)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
