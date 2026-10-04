#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Reject stale serial references before using them to validate GPU variants."""

import unittest

from benchmark_single_gpu_mpi import validate_reference


class ReferenceTests(unittest.TestCase):
    def setUp(self):
        self.metadata = {"mesh": "large", "steps": 1000, "dt": 2e-6,
                         "substeps": 5, "gpu": "GPU-test", "ionic_library_sha256": "abc",
                         "models": ["TWorldcompactBatched"]}
        self.reference = dict(self.metadata, ranks=[1, 16], run=True)

    def test_same_workload_allows_different_decomposition(self):
        validate_reference(dict(self.metadata, ranks=[24, 48]), self.reference)

    def test_changed_workload_or_library_fails(self):
        for key, value in (("mesh", "small"), ("steps", 500), ("dt", 1e-6),
                           ("substeps", 10), ("gpu", "GPU-other"),
                           ("ionic_library_sha256", "other")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate_reference(self.metadata, dict(self.reference, **{key: value}))

    def test_changed_stimulus_boundary_fails(self):
        with self.assertRaises(ValueError):
            validate_reference(dict(self.metadata, stimulus_upper_bound=0.001500001),
                               self.reference)
        validate_reference(dict(self.metadata, stimulus_upper_bound=0.001500001),
                           dict(self.reference, stimulus_upper_bound=0.001500001))

    def test_missing_model_fails(self):
        with self.assertRaises(ValueError):
            validate_reference(self.metadata, dict(self.reference, models=[]))

    def test_missing_serial_run_fails(self):
        for changes in ({"ranks": [16]}, {"run": False}):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                validate_reference(self.metadata, dict(self.reference, **changes))


if __name__ == "__main__":
    unittest.main()
