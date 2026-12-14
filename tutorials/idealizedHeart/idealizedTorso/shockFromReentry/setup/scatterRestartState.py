#!/usr/bin/env python3
"""Scatter the myocardium's ionic restart state to the processor directories.

The state file <time>/TNNPcompactBatchedState holds one row per cell of the
myocardium cellZone, in ascending cell order. With a myocardium cellZone,
redistributeRestartState skips such files (its README), so this case moves
them itself: each processor gets the rows of its own myocardium cells, in the
order of its cellZone, which decomposePar writes in ascending cell order.

Usage, from the case directory after decomposePar:
    python3 setup/scatterRestartState.py <time> [model]
"""
import re
import struct
import sys
from pathlib import Path

import numpy as np

MAGIC = 0x43524653
VERSION = 1


def read_labels(path):
    """An ascii labelList: cellProcAddressing."""
    text = Path(path).read_text()
    m = re.search(r"\n(\d+)\s*\n?\(", text)
    n = int(m.group(1))
    start = m.end()
    return np.array(text[start:text.index(")", start)].split(), int)[:n]


def zone_cells(path, name):
    """The cell labels of one zone of an ascii cellZones file."""
    text = Path(path).read_text()
    if re.search(r"format\s+binary", text):
        sys.exit(f"{path}: binary cellZones; write the mesh in ascii")
    body = text[text.index("// * *"):]
    i = re.search(r"[\n(]" + re.escape(name) + r"\s*\{", body).end()
    m = re.compile(r"List<label>\s*(\d+)\s*\(").search(body, body.index("cellLabels", i))
    start = m.end()
    return np.array(body[start:body.index(")", start)].split(), int)[: int(m.group(1))]


def read_state(path):
    raw = Path(path).read_bytes()
    magic, version, scalar_size, model_size = struct.unpack("<4I", raw[:16])
    stride, rows = struct.unpack("<2Q", raw[16:32])
    if (magic, version, scalar_size) != (MAGIC, VERSION, 8):
        sys.exit(f"{path}: not a restart state file of this format")
    model = raw[32:32 + model_size]
    data = np.frombuffer(raw[32 + model_size:], "<f8")
    if data.size != stride * rows:
        sys.exit(f"{path}: {data.size} values, header says {rows} x {stride}")
    return model, stride, data.reshape(rows, stride)


def write_state(path, model, stride, rows):
    with open(path, "wb") as fh:
        fh.write(struct.pack("<4I", MAGIC, VERSION, 8, len(model)))
        fh.write(struct.pack("<2Q", stride, len(rows)))
        fh.write(model)
        fh.write(np.ascontiguousarray(rows, "<f8").tobytes())


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    time = sys.argv[1]
    name = (sys.argv[2] if len(sys.argv) == 3 else "TNNPcompactBatched") + "State"
    model, stride, rows = read_state(Path(time) / name)
    serial = zone_cells("constant/polyMesh/cellZones", "myocardium")
    if len(serial) != len(rows) or np.any(np.diff(serial) <= 0):
        sys.exit("the state rows do not match the ascending myocardium zone")
    processors = sorted(Path(".").glob("processor[0-9]*"), key=lambda p: int(p.name[9:]))
    if not processors:
        sys.exit("no processor directories: run decomposePar first")
    total = 0
    for proc in processors:
        local = zone_cells(proc / "constant/polyMesh/cellZones", "myocardium")
        cells = read_labels(proc / "constant/polyMesh/cellProcAddressing")[local]
        index = np.searchsorted(serial, cells)
        if np.any(serial[index] != cells):
            sys.exit(f"{proc}: a myocardium cell is not in the serial zone")
        write_state(proc / time / name, model, stride, rows[index])
        total += len(index)
    if total != len(rows):
        sys.exit(f"scattered {total} rows of {len(rows)}")
    print(f"{name}: {len(rows)} rows scattered to {len(processors)} processors")


if __name__ == "__main__":
    main()
