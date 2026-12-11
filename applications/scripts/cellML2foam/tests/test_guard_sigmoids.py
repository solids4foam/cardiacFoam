import sys
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC_DIR))

from transformer import guard_sigmoids, uses_safe_sigmoids


def test_simple_gate():
    src = "AV_m = 1.0 / (1.0 + exp((-56.86 - V) / 9.03));"
    assert guard_sigmoids(src) == "AV_m = divOnePlusExp(1.0, (-56.86 - V) / 9.03);"


def test_numerator_is_the_whole_product():
    src = "y = a + 550.0 / (1.0 + exp(x1)) * 6.0 / (1.0 + exp(x2)) + c;"
    assert (
        guard_sigmoids(src)
        == "y = a + divOnePlusExp(divOnePlusExp(550.0, x1) * 6.0, x2) + c;"
    )


def test_pow_and_sqrt():
    assert (
        guard_sigmoids("h = 1.0 / pow(1.0 + exp(x), 2.0);")
        == "h = divPowOnePlusExp(1.0, x, 2.0);"
    )
    assert (
        guard_sigmoids("s = k / sqrt(1.0 + exp(x));")
        == "s = divSqrtOnePlusExp(k, x);"
    )


def test_ternary_branches_and_exponent_literal():
    src = "b = (V < -40.0 ? 2.5e-05 * exp(V) / (1.0 + exp(z)) : 0.3 / (1.0 + exp(w)));"
    assert (
        guard_sigmoids(src)
        == "b = (V < -40.0 ? divOnePlusExp(2.5e-05 * exp(V), z) : divOnePlusExp(0.3, w));"
    )


def test_other_denominators_are_left_alone():
    src = "r = a / (2.0 + exp(x)) + b / (1.0 + exp(x) * c) + d / exp(x);"
    assert guard_sigmoids(src) == src
    assert not uses_safe_sigmoids(src)
