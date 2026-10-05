# SPDX-License-Identifier: GPL-3.0-or-later
"""Parity tolerance and evidence-retention checks for reduced-model studies."""
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from benchmark_execution_pipeline import prune_generated, serial_parity


class PipelineTests(unittest.TestCase):
    def state_case(self, root, name, values):
        case = root/name
        time = case/"0.0004"
        time.mkdir(parents=True)
        (time/"BuenoOroviocompactBatchedState").write_bytes(
            struct.pack("<IIIIQQ", 0x43524653, 1, 8, 0, 4, 1)+np.asarray(values, dtype="<f8").tobytes())
        return case

    def test_normalized_voltage_uses_volts_tolerance(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            a = self.state_case(root, "a", [0, 0, 0, 0])
            b = self.state_case(root, "b", [1e-8, 0, 0, 0])
            with self.assertRaises(RuntimeError):
                serial_parity(a, b, "BuenoOroviocompactBatched", 200, 2e-6, 1)

    def test_small_voltage_error_passes_without_relaxing_gates(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            a = self.state_case(root, "a", [0, 0, 0, 0])
            b = self.state_case(root, "b", [5e-10, 0, 0, 0])
            with patch("benchmark_execution_pipeline.bench.parity", return_value={"passed": True}):
                result = serial_parity(a, b, "BuenoOroviocompactBatched", 200, 2e-6, 1)
            self.assertEqual(result["max_state_abs"], 5e-10)
            c = self.state_case(root, "c", [0, 5e-11, 0, 0])
            with self.assertRaises(RuntimeError):
                serial_parity(a, c, "BuenoOroviocompactBatched", 200, 2e-6, 1)

    def test_pruning_keeps_inputs_and_profiles(self):
        with tempfile.TemporaryDirectory() as folder:
            case = Path(folder)/"case"
            mesh = case/"constant/polyMesh"
            mesh.mkdir(parents=True)
            (mesh/"points").write_text("generated mesh")
            (case/"constant/electroProperties").write_text("input")
            profile = case/"0.0004/uniform/profiling"
            profile.parent.mkdir(parents=True)
            profile.write_text("profile evidence")
            (profile.parent.parent/"Vm").write_text("generated field")
            self.assertGreater(prune_generated(case), 0)
            self.assertTrue(profile.exists())
            self.assertTrue((case/"constant/electroProperties").exists())
            self.assertFalse(mesh.exists())
            self.assertFalse((profile.parent.parent/"Vm").exists())


if __name__ == "__main__":
    unittest.main()
