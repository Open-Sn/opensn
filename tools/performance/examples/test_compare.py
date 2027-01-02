# SPDX-FileCopyrightText: 2027 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compare import compare, read_profile


PROFILE = """2027-01-01 00:00:00 Running OpenSn with 2 processes
Path           Min time/rank Avg time/rank Max time/rank Time %
OpenSn         9.000000      10.000000     11.000000     100.000000
  Setup        2.000000      3.000000      4.000000      30.000000

Total peak host memory usage:  1.25 GB
Elapsed execution time:       00:00:11.2
"""


def report(seconds=100, memory=2, host="runner", tree="inputs"):
    return {
        "run": "123", "opensn": "abc", "examples": "def",
        "environment": {"host": host},
        "cases": {"sphere.py.np2": {"seconds": seconds, "peak_host_gb": memory, "tree": tree}},
    }


class ExampleProfiles(unittest.TestCase):
    def test_mpi_metrics(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "example.log"
            path.write_text(PROFILE)
            self.assertEqual(read_profile(path, 2), {"seconds": 11, "peak_host_gb": 1.25})
            with self.assertRaises(ValueError):
                read_profile(path, 1)
            for bad in (PROFILE + PROFILE, PROFILE.split("Total peak")[0],
                        PROFILE.replace("Max time/rank", "Total time")):
                path.write_text(bad)
                with self.assertRaises(ValueError):
                    read_profile(path, 2)

    def test_bootstrap_and_incompatible_profiles(self):
        for history in ([], [report(host="other")], [report(tree="changed")]):
            summary, failed = compare(report(500, 10), history)
            self.assertFalse(failed)
            self.assertIn("new", summary)

    def test_median_and_limits(self):
        history = [report(99), report(), report(300, 6)]
        self.assertFalse(compare(report(120, 2.2), history)[1])
        for current, metric in [(report(121), "seconds"), (report(memory=2.21), "peak_host_gb")]:
            summary, failed = compare(current, history)
            self.assertTrue(failed)
            self.assertIn(metric, summary)

    def test_noise_floor(self):
        self.assertFalse(compare(report(5, 0.25), [report(2, 0.2)])[1])
        self.assertTrue(compare(report(8, 0.31), [report(2, 0.2)])[1])

    def test_invalid_metrics(self):
        for bad in (0, -1, float("inf"), float("nan")):
            with self.assertRaises(ValueError):
                compare(report(seconds=bad), [])
            with self.assertRaises(ValueError):
                compare(report(), [report(memory=bad)])


if __name__ == "__main__":
    unittest.main()
