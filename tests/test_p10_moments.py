"""Check measure synthesis and the Gram defect after reorthogonalization."""
from fractions import Fraction
import json
from pathlib import Path

import pytest

from validation.p10_moments.response import evaluate


RECORDS = Path(__file__).resolve().parents[1] / "validation" / "p10_moments"


def test_finite_positive_measure_and_reorthogonalization():
    actual = evaluate()
    python = json.loads((RECORDS / "python.json").read_bytes())
    wolfram = json.loads((RECORDS / "mathematica.json").read_bytes())
    for record in (actual, python):
        for key in ("r", "c"):
            assert record[key] == pytest.approx([float(Fraction(x)) for x in wolfram[key]])
        assert record["at2"] == pytest.approx(float(Fraction(wolfram["at2"])))
    assert actual["ladderAt2"] == pytest.approx(14 / 15)
    assert actual["r"] == pytest.approx([4, 12 / 49])
    assert actual["c"] == pytest.approx([7 / 16, 14 / 3])
    for record in (actual, python, wolfram):
        assert record["twoSweepsDefect"] < 1e-8
        assert record["oneSweepDefect"] > 1e-8
