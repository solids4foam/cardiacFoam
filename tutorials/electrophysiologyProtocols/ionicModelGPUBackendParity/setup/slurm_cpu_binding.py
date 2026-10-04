#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Bind benchmark ranks to allocated CPUs even with Slurm TaskPlugin=task/none."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import subprocess
import xml.etree.ElementTree as ET


def cpu_ids(value):
    result = []
    for item in value.split(","):
        bounds = item.split("-")
        if len(bounds) > 2 or not all(part.isdigit() for part in bounds):
            raise ValueError(f"invalid CPU range: {value}")
        first, last = int(bounds[0]), int(bounds[-1])
        if last < first:
            raise ValueError(f"reversed CPU range: {value}")
        result.extend(range(first, last + 1))
    if len(set(result)) != len(result):
        raise ValueError("duplicate allocated CPU IDs")
    return result


def abstract_to_os(xml):
    # Slurm 21.08 xcpuinfo enumerates socket/core/PU, then uses PU.os_index.
    # Read the daemon's topology, rather than assume Linux CPU IDs are logical IDs.
    root = ET.fromstring(xml)
    packages = [obj for obj in root.iter("object")
                if obj.get("type") in ("Package", "Socket")]
    result = []
    for package in packages:
        for core in package.iter("object"):
            if core.get("type") == "Core":
                result.extend(int(pu.attrib["os_index"]) for pu in core.iter("object")
                              if pu.get("type") == "PU")
    all_pus = [int(pu.attrib["os_index"]) for pu in root.iter("object")
               if pu.get("type") == "PU"]
    if not result or len(set(result)) != len(result) or sorted(result) != sorted(all_pus):
        raise ValueError("unsupported Slurm socket/core/PU topology")
    return result


def allocation():
    job = os.environ.get("SLURM_JOB_ID")
    if not job or int(os.environ.get("SLURM_JOB_NUM_NODES", "1")) != 1:
        raise ValueError("CPU binding requires a single-node Slurm allocation")
    details = subprocess.check_output(["scontrol", "show", "job", "-d", job], text=True)
    groups = re.findall(r"Nodes=(\S+)\s+CPU_IDs=([0-9,-]+)", details)
    host = os.environ.get("SLURMD_NODENAME", socket.gethostname())
    if len(groups) != 1 or groups[0][0] != host:
        raise ValueError("cannot identify this node's allocated CPU IDs")
    abstract = cpu_ids(groups[0][1])
    config = subprocess.check_output(["scontrol", "show", "config"], text=True)
    # These settings change socket enumeration; fail instead of guessing.
    if "l3cache_as_socket" in config.lower():
        raise ValueError("l3cache_as_socket topology is unsupported by this benchmark")
    match = re.search(r"(?m)^SlurmdSpoolDir\s*=\s*(\S+)", config)
    if not match:
        raise ValueError("cannot find SlurmdSpoolDir")
    topology = Path(match[1]) / "hwloc_topo_whole.xml"
    xml = topology.read_bytes()
    # NUMA domains inside packages need Slurm's special socket enumeration.
    tree = ET.fromstring(xml)
    nested_numa = any(obj.get("type") in ("NUMANode", "Node")
                      and any(child.get("type") == "Core" for child in obj.iter("object"))
                      for package in tree.iter("object")
                      if package.get("type") in ("Package", "Socket")
                      for obj in package.iter("object"))
    if nested_numa and "ignore_numa" not in config.lower():
        raise ValueError("NUMA-as-socket topology requires an explicit mapping implementation")
    mapping = abstract_to_os(xml)
    if max(abstract) >= len(mapping):
        raise ValueError("allocated CPU ID is outside the daemon's topology")
    cpus = [mapping[index] for index in abstract]
    inherited = sorted(os.sched_getaffinity(0))
    if not set(cpus).issubset(inherited):
        raise ValueError("allocation conflicts with inherited CPU affinity")
    if len(cpus) < int(os.environ.get("SLURM_NTASKS", "1")):
        raise ValueError("allocation has fewer CPUs than requested MPI tasks")
    return {"job_id": job, "host": host, "abstract_cpu_ids": abstract,
            "os_cpu_ids": cpus, "inherited_affinity": inherited,
            "topology_file": str(topology), "topology_sha256": hashlib.sha256(xml).hexdigest()}


def bind_and_exec(record, records, command):
    rank = int(os.environ.get("OMPI_COMM_WORLD_RANK", "0"))
    cpus = record["os_cpu_ids"]
    if rank < 0 or rank >= len(cpus) or len(set(cpus)) != len(cpus):
        raise ValueError("invalid rank CPU assignment")
    before = sorted(os.sched_getaffinity(0))
    if cpus[rank] not in before:
        raise ValueError("rank CPU is outside inherited affinity")
    os.sched_setaffinity(0, {cpus[rank]})
    after = sorted(os.sched_getaffinity(0))
    if after != [cpus[rank]]:
        raise ValueError("rank CPU binding failed")
    records.mkdir(exist_ok=True)
    path = records / f"rank-{rank}.json"
    with path.open("x") as stream:
        json.dump({"rank": rank, "pid": os.getpid(), "cpu": cpus[rank],
                   "before": before, "after": after}, stream, indent=2)
    os.execvp(command[0], command)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    sub.add_parser("cpu-list")
    bind = sub.add_parser("bind")
    bind.add_argument("--allocation", type=Path, required=True)
    bind.add_argument("--records", type=Path, required=True)
    bind.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.mode == "cpu-list":
        print(",".join(map(str, allocation()["os_cpu_ids"])))
    else:
        command = args.command[1:] if args.command[:1] == ["--"] else args.command
        if not command:
            parser.error("provide a command after --")
        bind_and_exec(json.loads(args.allocation.read_text()), args.records, command)


if __name__ == "__main__":
    main()
