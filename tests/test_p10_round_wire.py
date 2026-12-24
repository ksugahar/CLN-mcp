"""Compare the physical round-wire formulas with the stored Wolfram pair."""

import json
import math
from pathlib import Path

import numpy as np
import pytest

from cln.analytic import wire_cln_s0_zero, wire_internal_impedance
from research.cln_lanczos_shift.shift import (
    Gaussian, Q, build_record, conjugate_pair, exact_pencil, ladder_response, wire_elements,
    wire_impedance,
)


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


SHIFT_RECORDS = Path(__file__).resolve().parents[1] / "research" / "cln_lanczos_shift"


def test_shift_record_contract():
    actual = build_record()
    for name in ("python", "mathematica"):
        stored = json.loads((SHIFT_RECORDS / f"{name}.json").read_text(encoding="utf-8"))
        assert actual["exact"] == stored["exact"]
        assert actual["breakdown"] == stored["breakdown"]
        assert actual["conjugate_pair"] == stored["conjugate_pair"]
        for key in ("rs", "ls"):
            assert actual["pair_ladder_100j"][key] == pytest.approx(
                stored["pair_ladder_100j"][key], rel=1e-9
            )
        for candidate, reference in zip(actual["wire"], stored["wire"], strict=True):
            assert np.asarray(candidate["elements"]) == pytest.approx(
                np.asarray(reference["elements"]), rel=1e-11, abs=1e-13
            )
            for key in ("max_error", "realness_defect"):
                assert candidate[key] == pytest.approx(reference[key], rel=1e-9, abs=1e-12)
        assert actual["projection"] == pytest.approx(stored["projection"], rel=1e-9, abs=1e-12)


def test_conjugate_pair_needs_both_parts():
    pair = conjugate_pair()
    assert pair["matched_coefficients"] == [2, 2]
    assert all(Q(value) > 0 for value in pair["rs"] + pair["ls"])
    assert Q(pair["rs"][0]) == Q(1, 19)  # DC limit 1/(u^T u)
    # Replacing the imaginary part by another real vector loses the contact.
    assert conjugate_pair("real_only")["matched_coefficients"] == [0, 0]


def test_shift_wire_closed_form():
    elements = wire_elements(0)
    for n, (r, l) in enumerate(elements):
        assert r == pytest.approx((2 * n + 1) / np.pi, rel=1e-13)
        assert l == pytest.approx(1 / (8 * np.pi * (n + 1)), rel=1e-13)
    for center in (20, 15 + 15j):
        assert ladder_response(center, center, wire_elements(center)) == pytest.approx(
            wire_impedance(center), rel=1e-13
        )


@pytest.mark.parametrize("mutation", ["conjugate", "shift", "index"])
def test_shift_mutated_pencil_fails(mutation):
    with pytest.raises(AssertionError):
        exact_pencil(Gaussian(Q(2), Q(1)), mutation)
