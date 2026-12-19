"""Test the small coax reference against paired values and field integrals."""
import json
from pathlib import Path

import pytest

from validation.p10_coax.response import evaluate, static_reference


RECORDS = Path(__file__).resolve().parents[1] / "validation" / "p10_coax"


def test_coax_pair_and_field_reference():
    wolfram, python = [
        json.loads((RECORDS / f"{name}.json").read_bytes())
        for name in ("mathematica", "python")
    ]
    result = evaluate(wolfram["geometry"], wolfram["omega"])
    for actual in (result, python):
        assert actual["geometry"] == wolfram["geometry"]
        assert actual["omega"] == wolfram["omega"]
        for key in ("impedance", "dc", "dcSlope"):
            assert actual[key] == pytest.approx(wolfram[key], rel=1e-13)
    assert (result["dc"], result["dcSlope"]) == pytest.approx(
        static_reference(wolfram["geometry"]), rel=1e-13
    )
    loss, internal, external = wolfram["field"]
    expected = complex(loss, wolfram["omega"] * (internal + external))
    z = complex(*result["impedance"])
    assert z == pytest.approx(expected, rel=1e-13)
    assert z - 2j * wolfram["omega"] * external != pytest.approx(expected, rel=1e-13)
