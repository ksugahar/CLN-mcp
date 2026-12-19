"""Compare the physical round-wire formulas with the stored Wolfram pair."""

import json
import math
from pathlib import Path

import pytest

from cln.analytic import wire_cln_s0_zero, wire_internal_impedance


RECORDS = Path(__file__).resolve().parents[1] / "validation" / "p10_round_wire"


def load(name):
    return json.loads((RECORDS / f"{name}.json").read_text(encoding="utf-8"))


def evaluate(case):
    a, sigma, mu = (case[key] for key in ("radius", "sigma", "mu"))
    s = complex(*case["s"])
    z = wire_internal_impedance(s, a, sigma, mu)
    elements = [wire_cln_s0_zero(j, a, sigma, mu) for j in range(case["n"] + 1)]
    return dict(case, z=[z.real, z.imag], elements=elements)


def test_pair():
    for wolfram, python in zip(load("mathematica"), load("python"), strict=True):
        fields = ("s", "radius", "sigma", "mu", "n")
        assert [python[key] for key in fields] == [wolfram[key] for key in fields]
        computed = evaluate(wolfram)
        for actual in (computed, python):
            assert actual["z"] == pytest.approx(wolfram["z"], rel=1e-12, abs=1e-14)
            assert actual["elements"] == pytest.approx(wolfram["elements"], rel=1e-12)


def test_low_frequency_reference():
    cases = load("mathematica")
    small = []
    for case in cases:
        a, sigma, mu = (case[key] for key in ("radius", "sigma", "mu"))
        s = complex(*case["s"])
        z = s * mu * sigma * a**2
        if 0 < abs(z) <= 5.01e-5:
            small.append(z)
            expected = (1 + z / 8 - z**2 / 192) / (math.pi * sigma * a**2)
            assert wire_internal_impedance(s, a, sigma, mu) == pytest.approx(
                expected, rel=1e-13
            )
    assert len(small) == 2
