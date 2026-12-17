"""Generate the optional external-contraction path in the T-World 2025 kernel."""

import argparse
from pathlib import Path
import re


def extend_signature(text, declaration):
    default = " = nullptr" if declaration else ""
    parameters = (
        f",\n    const double* compactOccupancy{default}, const double* bindingRate{default}"
    )
    result, count = re.subn(
        r"(TWorldcomputeVariables\([^)]*StimulusProtocol& stimulus)\)",
        lambda match: match[1] + parameters + ")",
        text,
    )
    if count != 1:
        raise ValueError("Expected one native TWorldcomputeVariables signature")
    return result


def generate(kernel, names):
    """Preserve the native expressions and skip only the embedded contraction block."""
    source = extend_signature(kernel, False)
    header = extend_signature(names, True)
    start = source.index("    /* contraction */", source.index("TWorldcomputeVariables("))
    end = source.index("    /* reversal_potentials */", start)
    block = source[start:end].rstrip().splitlines()
    rate, = [line for line in block if "ALGEBRAIC[AV_d_contraction_Ca_TRPN] =" in line]
    if "STATES[contraction_Ca_TRPN]" not in rate or "ALGEBRAIC[" in rate.split("=")[1]:
        raise ValueError("Check dependencies of the native occupancy rate")
    if len(block) != 18 or sum("RATES[contraction_" in line for line in block) != 6:
        raise ValueError("Verify the six-state contraction block before regeneration")
    if re.search(r"(?:STATES|RATES)\[contraction_", source[end:]):
        raise ValueError("A later expression requires omitted contraction states")
    expression = rate.replace("STATES[contraction_Ca_TRPN]", "occupancy")
    expression = expression.replace(" = ", " = bindingRate ? *bindingRate : ", 1)
    if "bindingRate ?" not in expression:
        raise ValueError("Unrecognised occupancy assignment")
    body = "\n".join("    " + line for line in block if line != rate)
    replacement = """    // Compact cells mount contraction separately. Both layouts feed the
    // same occupancy derivative into the native calcium balance below.
    const double occupancy = compactOccupancy
        ? *compactOccupancy : STATES[contraction_Ca_TRPN];
""" + expression + """
    if (!compactOccupancy)
    {
""" + body + """
    }

"""
    return source[:start] + replacement + source[end:], header


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path, help="directory containing the native header pair")
    parser.add_argument("output", type=Path, help="separate output directory")
    args = parser.parse_args()
    if args.native.resolve() == args.output.resolve():
        parser.error("keep native inputs separate from generated output")
    files = ("TWorld_2025.H", "TWorld_2025Names.H")
    result = generate(*((args.native / name).read_text() for name in files))
    args.output.mkdir(parents=True, exist_ok=True)
    for name, text in zip(files, result):
        (args.output / name).write_text(text)


if __name__ == "__main__":
    main()
