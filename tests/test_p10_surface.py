"""Verify circular response and isolated-tile spectral weights."""
import importlib
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

from validation.p10_surface.response import evaluate, heat_content


ROOT = Path(__file__).resolve().parents[1]


def test_surface_and_drum_pair(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "validation" / "surface_hybrid"))
    with mp.workdps(60):
        circle = importlib.import_module("compare_circle")
        actual = evaluate(circle.exact, circle.TAU)
    for filename in ("mathematica.json", "python.json"):
        stored = json.loads((ROOT / "validation" / "p10_surface" / filename).read_bytes())
        for key in actual:
            assert np.asarray(actual[key]) == pytest.approx(np.asarray(stored[key]), rel=1e-12)
    assert actual["tile"][1] == pytest.approx(1024/(9*math.pi**4))
    assert heat_content(actual["disk"][1:]) != pytest.approx(actual["diskHeat"])
