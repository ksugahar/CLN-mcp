"""Check exact boundary and two-port pencil controls."""
import json
from fractions import Fraction
from pathlib import Path

import pytest

from validation.p10_input_ports.response import evaluate, two_port


RECORDS = Path(__file__).resolve().parents[1] / "validation" / "p10_input_ports"


def test_exact_input_port_pair():
    actual = evaluate()
    for name in ("python", "mathematica"):
        assert actual == json.loads((RECORDS / f"{name}.json").read_bytes())
    assert actual["staticEnergy"] == "17/5"
    assert actual["lift"] == ["1", "-1/5", "-2/5"]
    for row in actual["boundary"]:
        admittance, response, impedance = map(Fraction, row["values"])
        s = row["s"]
        numerator = ((6*s + 37)*s + 52)*s + 17
        denominator = ((6*s + 13)*s + 5)*s
        assert admittance == Fraction(numerator, denominator)
        assert admittance * impedance == 1
        assert admittance - response == Fraction(17, 5 * row["s"])


def check_two_port(result):
    assert result == [["1/3", "1/3"], ["1/3", "17/15"]]


def test_two_port_reference_and_mutation():
    check_two_port(two_port())
    with pytest.raises(AssertionError):
        check_two_port(two_port(q=(0, 1)))
