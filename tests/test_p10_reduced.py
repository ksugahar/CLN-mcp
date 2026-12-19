"""Verify the POD transfer and scalar nonlinear material controls."""
import json
import math
from pathlib import Path

import pytest

from validation.p10_reduced.response import evaluate, transient


ROOT = Path(__file__).resolve().parents[1] / "validation" / "p10_reduced"


def test_energy_pod_and_nonlinear_material_pair():
    actual = evaluate()
    for name in ("mathematica", "python"):
        expected = json.loads((ROOT / f"{name}.json").read_bytes())
        assert actual == pytest.approx(expected, rel=1e-6)
    assert actual["reduced"] == pytest.approx(43/69, rel=1e-13)
    assert actual["omittedSnapshot"] != pytest.approx(43/69)
    assert actual["equilibrium"] == pytest.approx(1, rel=1e-6)
    assert actual["tangent"] == pytest.approx(5, rel=1e-6)
    exact = math.exp(-0.5)/math.sqrt(1+(1-math.exp(-1))/2)
    assert actual["atHalf"] == pytest.approx(exact, rel=1e-11)
    assert transient(4) != pytest.approx(exact)
