#----------------------------------------------------------------------------#
# License
#     This file is part of cardiacFoam.
#
#     cardiacFoam is free software: you can redistribute it and/or modify it
#     under the terms of the GNU General Public License as published by the
#     Free Software Foundation, either version 3 of the License, or (at your
#     option) any later version.
#
#     cardiacFoam is distributed in the hope that it will be useful, but
#     WITHOUT ANY WARRANTY; without even the implied warranty of
#     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
#     General Public License for more details.
#
#     You should have received a copy of the GNU General Public License
#     along with cardiacFoam.  If not, see <http://www.gnu.org/licenses/>.
#
# Module
#     transformer
#
# Description
#     Transforms generated C source code for OpenFOAM compatibility.
#
# Author
#     Simao Nieto de Castro, UCD.
#----------------------------------------------------------------------------#

import re

# 1 + exp(x) as Myokit writes it: 1, 1.0 or 1.00000
_ONE_PLUS_EXP = re.compile(r"1(?:\.0*)?\s*\+\s*exp\s*\(")

# Characters that end the left operand of a '/' at depth 0
_OPERAND_STOP = set("=,?:;{<>!&|")


def _close_paren(src: str, open_idx: int) -> int:
    """Index of the ')' matching the '(' at open_idx, or -1."""
    depth = 0
    for i in range(open_idx, len(src)):
        if src[i] == "(":
            depth += 1
        elif src[i] == ")":
            depth -= 1
            if depth == 0:
                return i
    return -1


def _numerator_start(src: str, slash: int) -> int:
    """Start of the multiplicative term that ends just before src[slash]."""
    depth = 0
    i = slash - 1
    while i >= 0:
        c = src[i]
        if c in ")]":
            depth += 1
        elif c in "([":
            if depth == 0:
                break
            depth -= 1
        elif depth == 0:
            if c in _OPERAND_STOP:
                break
            if c in "+-":
                # Exponent of a literal such as 1.0e-05: part of the operand
                if i >= 2 and src[i - 1] in "eE" and (src[i - 2].isdigit() or src[i - 2] == "."):
                    i -= 1
                    continue
                # Binary + or -: the operand before it ends the term
                j = i - 1
                while j >= 0 and src[j].isspace():
                    j -= 1
                if j >= 0 and (src[j].isalnum() or src[j] in "_.)]"):
                    break
                # Unary sign: it belongs to the term
            elif src[i:i + 6] == "return" and (i + 6 >= len(src) or not src[i + 6].isalnum()):
                i += 5
                break
        i -= 1
    start = i + 1
    while start < slash and src[start].isspace():
        start += 1
    return start


def _match_denominator(src: str, after_slash: int):
    """
    Parse a sigmoid denominator starting at src[after_slash:]:
    (1 + exp(x)), pow(1 + exp(x), p) or sqrt(1 + exp(x)).
    Returns (kind, x, p, end) or None; end is one past the denominator.
    """
    i = after_slash
    while i < len(src) and src[i].isspace():
        i += 1

    for kind, prefix in (("pow", "pow"), ("sqrt", "sqrt"), ("div", "")):
        if not src.startswith(prefix, i):
            continue
        j = i + len(prefix)
        while j < len(src) and src[j].isspace():
            j += 1
        if j >= len(src) or src[j] != "(":
            continue
        outer_close = _close_paren(src, j)
        if outer_close < 0:
            return None
        inner = _ONE_PLUS_EXP.match(src, j + 1)
        if not inner:
            continue
        exp_open = inner.end() - 1
        exp_close = _close_paren(src, exp_open)
        if exp_close < 0:
            return None
        x = src[exp_open + 1:exp_close].strip()
        rest = src[exp_close + 1:outer_close].strip()
        if kind == "pow":
            if not rest.startswith(","):
                continue
            p = rest[1:].strip()
            if not p:
                continue
            return kind, x, p, outer_close + 1
        if rest:
            continue
        return kind, x, None, outer_close + 1
    return None


def guard_sigmoids(src: str) -> str:
    """
    Rewrite num/(1 + exp(x)), num/pow(1 + exp(x), p) and
    num/sqrt(1 + exp(x)) through the helpers of ionicModel/safeSigmoid.H,
    which return the same value without overflowing when exp(x) would.
    Where exp(x) does not overflow the helpers evaluate the original
    expression, so the results are bit-identical there.
    """
    while True:
        best = None
        for m in re.finditer(r"/", src):
            slash = m.start()
            den = _match_denominator(src, slash + 1)
            if den:
                best = (slash, den)
        if best is None:
            return src

        # Rightmost first: a numerator may hold another sigmoid
        slash, (kind, x, p, end) = best
        start = _numerator_start(src, slash)
        num = src[start:slash].rstrip()
        if not num:
            return src

        if kind == "div":
            call = f"divOnePlusExp({num}, {x})"
        elif kind == "sqrt":
            call = f"divSqrtOnePlusExp({num}, {x})"
        else:
            call = f"divPowOnePlusExp({num}, {x}, {p})"

        src = src[:start] + call + src[end:]


def uses_safe_sigmoids(src: str) -> bool:
    return re.search(r"\b(divOnePlusExp|divSqrtOnePlusExp|divPowOnePlusExp)\s*\(", src) is not None


def transform_sim_c(src: str) -> str:
    """
    Replaces Coccinelle transformations with pure Python regex.
    Goal: Transform Myokit ANSI C export to OpenFOAM-style C++ logic.
    """

    # 1. STATES: NV_Ith_S(y, i) -> STATES[i]
    src = re.sub(r"NV_Ith_S\s*\(\s*y\s*,\s*(\d+|\w+)\s*\)", r"STATES[\1]", src)

    # 2. RATES: NV_Ith_S(ydot, i) -> RATES[i]
    src = re.sub(r"NV_Ith_S\s*\(\s*ydot\s*,\s*(\d+|\w+)\s*\)", r"RATES[\1]", src)

    # 3. CONSTANTS: AC_... -> CONSTANTS[AC_...]
    # We must be careful not to match #defines or declarations
    # Look for AC_ followed by name, not preceded by #define or type
    src = re.sub(r"(?<!#define\s)(?<!const\s)(?<!double\s)\b(AC_[A-Za-z0-9_]+)\b", r"CONSTANTS[\1]", src)

    # 4. ALGEBRAIC: AV_... -> ALGEBRAIC[AV_...]
    src = re.sub(r"(?<!#define\s)(?<!const\s)(?<!double\s)\b(AV_[A-Za-z0-9_]+)\b", r"ALGEBRAIC[\1]", src)

    # 5. Correct index of STATES/RATES if needed (Myokit often uses y[0], y[1] as standard aliases)
    # But in ANSI C export, it usually maintains NV_Ith_S unless flags are set.

    # 6. Overflow-safe sigmoids (ionicModel/safeSigmoid.H): shock-range Vm or
    #    Cai must not overflow exp() in 1/(1 + exp(x)) gate forms
    src = guard_sigmoids(src)

    return src


def run_transformation(file_path, verbose=False):
    if verbose:
        print(f"    Transforming {file_path} (Python-driven rewrite)...")

    with open(file_path, "r") as f:
        src = f.read()

    transformed = transform_sim_c(src)

    with open(file_path, "w") as f:
        f.write(transformed)
