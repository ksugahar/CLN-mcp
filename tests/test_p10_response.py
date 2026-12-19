"""Check the scalar ladder APIs against nodal and closed-form records."""

import json
from pathlib import Path

import pytest

from cln.diffusion import rc_ladder_impedance
from cln.ladder import ladder_impedance


RECORDS = Path(__file__).resolve().parents[1] / "validation" / "p10_response"


def read_record(name):
    return json.loads((RECORDS / f"{name}.json").read_text(encoding="utf-8"))


def evaluate(case):
    r, storage = case["r"], case["storage"]
    s = complex(*case["s"])
    if case["kind"] == "RL":
        return ladder_impedance(
            dict(zip(range(0, 2 * len(r), 2), r)),
            dict(zip(range(1, 2 * len(storage), 2), storage)),
            s,
            s0=case["s0"],
        )
    termination = "capacitance" if len(r) == len(storage) else "resistance"
    return rc_ladder_impedance(r, storage, s, termination=termination)


def closed_form(case):
    r, storage = case["r"], case["storage"]
    s = complex(*case["s"])
    if case["kind"] == "RL":
        q = s - case["s0"]
        a = q * storage[0]
        if len(r) == 1:
            return r[0] + a
        tail = r[1] + (q * storage[1] if len(storage) == 2 else 0)
        return r[0] + a * tail / (a + tail)

    a = 1 / (s * storage[0])
    if len(r) == 1:
        return r[0] * a / (r[0] + a)
    tail = r[1]
    if len(storage) == 2:
        b = 1 / (s * storage[1])
        tail = r[1] * b / (r[1] + b)
    return r[0] * (a + tail) / (r[0] + a + tail)


def python_record():
    cases = read_record("mathematica")
    for case in cases:
        z = evaluate(case)
        case["z"] = [z.real, z.imag]
    return cases


def test_paired_response():
    actual = python_record()
    for computed, stored, wolfram in zip(
        actual, read_record("python"), read_record("mathematica"), strict=True
    ):
        assert {k: v for k, v in stored.items() if k != "z"} == {
            k: v for k, v in wolfram.items() if k != "z"
        }
        assert complex(*computed["z"]) == pytest.approx(
            complex(*wolfram["z"]), rel=1e-12, abs=1e-12
        )
        expected = closed_form(computed)
        for case in (computed, stored, wolfram):
            assert complex(*case["z"]) == pytest.approx(expected, rel=1e-12, abs=1e-12)
