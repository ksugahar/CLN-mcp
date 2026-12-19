"""Cross-check matrix energy and shift moments on an exact pencil."""
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
import pytest

from validation.p10_energy.response import evaluate, validator_impedance_coefficients


RECORDS = Path(__file__).resolve().parents[1] / "validation" / "p10_energy"


def test_energy_and_shifted_pencil_pair():
    result = evaluate()
    python = json.loads((RECORDS / "python.json").read_bytes())
    wolfram = json.loads((RECORDS / "mathematica.json").read_bytes())
    for key in result:
        exact = np.vectorize(lambda item: float(Fraction(item)))(np.array(wolfram[key]))
        assert np.asarray(result[key]) == pytest.approx(exact, rel=1e-12)
        assert np.asarray(python[key]) == pytest.approx(exact, rel=1e-12)
    assert result["at2"] == pytest.approx([43/69, 69/43], rel=1e-12)
    # Normalize the exact rational reciprocal about s0 = 1/2.
    exact_z = [Fraction(21, 22), Fraction(53, 121), Fraction(-8, 1331), Fraction(56, 14641)]
    assert validator_impedance_coefficients() == pytest.approx(
        list(map(float, exact_z)), rel=1e-12
    )
    assert evaluate(shift=0)["rl"][0][0] != pytest.approx(result["rl"][0][0])
