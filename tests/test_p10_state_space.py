"""Compare state matrices and material metric projection to the exact pair."""
from fractions import Fraction
import json
from pathlib import Path

import pytest

from validation.p10_state_space.response import evaluate


RECORDS = Path(__file__).resolve().parents[1] / "validation" / "p10_state_space"


def test_state_space_pair_and_references():
    records = [json.loads((RECORDS / f"{name}.json").read_bytes())
               for name in ("mathematica", "python")]
    result = evaluate()
    for record in records:
        for kind, section in result.items():
            for field, actual in section.items():
                stored = record[kind][field]
                expected = ([float(Fraction(value)) for value in stored]
                            if isinstance(stored, list) else float(Fraction(stored)))
                assert actual == pytest.approx(expected, rel=1e-13, abs=1e-15)
    assert result["rc"]["at2"] == pytest.approx(3 / 25)
    assert result["rl"]["at2"] == pytest.approx(1 / 8)
    assert result["projection"]["state"] == pytest.approx([-14 / 31, 106 / 31])
    assert result["projection"]["norms"] == pytest.approx([94, 2644 / 31, 270 / 31])
    a, b, c, d = result["rc"]["matrices"]
    assert c * b / (2 + a) + d != pytest.approx(3 / 25)
