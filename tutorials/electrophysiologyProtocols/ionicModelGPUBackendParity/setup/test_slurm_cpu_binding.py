#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check CPU numbering and the affinity actually inherited by a launched rank."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import slurm_cpu_binding as binding

TOPOLOGY = b'''<topology><object type="Machine">
<object type="Package"><object type="Core"><object type="PU" os_index="2"/>
<object type="PU" os_index="6"/></object><object type="Core">
<object type="PU" os_index="0"/><object type="PU" os_index="4"/></object></object>
<object type="Package"><object type="Core"><object type="PU" os_index="3"/>
<object type="PU" os_index="7"/></object><object type="Core">
<object type="PU" os_index="1"/><object type="PU" os_index="5"/></object></object>
</object></topology>'''


class BindingTests(unittest.TestCase):
    def test_disjoint_ranges(self):
        self.assertEqual(binding.cpu_ids("2-4,8,10-11"), [2, 3, 4, 8, 10, 11])

    def test_invalid_ranges(self):
        for value in ("4-2", "2-4,3", "", "-1", "2-3-4"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                binding.cpu_ids(value)

    def test_nonidentity_topology_with_smt(self):
        self.assertEqual(binding.abstract_to_os(TOPOLOGY), [2, 6, 0, 4, 3, 7, 1, 5])

    def test_unmapped_topology_fails(self):
        with self.assertRaises(ValueError):
            binding.abstract_to_os(b'<topology><object type="PU" os_index="0"/></topology>')

    def test_allocation_uses_daemon_mapping(self):
        with tempfile.TemporaryDirectory() as directory:
            (Path(directory)/"hwloc_topo_whole.xml").write_bytes(TOPOLOGY)
            replies = ["Nodes=testnode CPU_IDs=1,4-5 Mem=0", f"SlurmdSpoolDir = {directory}\n"]
            with patch.dict(os.environ, {"SLURM_JOB_ID": "123", "SLURMD_NODENAME": "testnode",
                                        "SLURM_JOB_NUM_NODES": "1", "SLURM_NTASKS": "3"}), \
                 patch.object(binding.subprocess, "check_output", side_effect=replies), \
                 patch.object(binding.os, "sched_getaffinity", return_value=set(range(8))):
                record = binding.allocation()
            self.assertEqual(record["os_cpu_ids"], [6, 3, 7])

    def test_binding_is_inherited_after_exec(self):
        cpu = min(os.sched_getaffinity(0))
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            allocation = root/"allocation.json"
            allocation.write_text(json.dumps({"os_cpu_ids": [cpu]}))
            env = dict(os.environ, OMPI_COMM_WORLD_RANK="0")
            output = subprocess.check_output(
                [sys.executable, str(Path(binding.__file__).resolve()), "bind",
                 "--allocation", str(allocation), "--records", str(root/"records"), "--",
                 sys.executable, "-c", "import os,json;print(json.dumps(sorted(os.sched_getaffinity(0))))"],
                env=env, text=True)
            self.assertEqual(json.loads(output), [cpu])
            self.assertEqual(json.loads((root/"records/rank-0.json").read_text())["after"], [cpu])


if __name__ == "__main__":
    unittest.main()
