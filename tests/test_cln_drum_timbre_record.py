import copy
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.special import jn_zeros

RECORD = Path(__file__).resolve().parents[1] / "research/cln_drum_timbre/results.json"


def check_spectrum(row, times):
    lam = np.asarray(row["lambda"])
    weights = np.asarray(row["g"])
    if "dofs" in row:
        requested = 160 if row["n"] == 12 else 100
        assert len(lam) == min(requested, row["dofs"] - 2)
    else:
        assert len(lam) >= 30
    assert len(lam) == len(weights)
    assert np.all(lam > 0) and np.all(np.diff(lam) >= 0)
    assert np.all(weights >= 0) and weights.sum() <= row["area"] + 1e-10
    np.testing.assert_allclose(np.exp(-np.outer(times, lam)) @ weights, row["heat"],
                               rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose([weights @ lam**(-k) for k in range(1, 7)],
                               row["spectral_moments"], rtol=1e-10, atol=1e-13)


def test_drum_record():
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    times = record["times"]
    assert len(times) == 25 and np.all(np.diff(times) > 0)
    for domain in record["cases"].values():
        assert set(domain) == {"4-1", "4-2", "8-2", "12-2"}
        for row in domain.values():
            check_spectrum(row, times)
            assert len(row["moments"]) == 6
            assert np.all(np.array(row["moments"]) > 0)
            assert np.all(np.array(row["foster_ladder"]) > 0)
            assert np.all(np.array(row["direct_ladder"]) > 0)
            if "linear_residuals" in row:
                assert max(row["linear_residuals"]) <= 1e-6
                assert row["eigen_residual_max"] <= 1e-6
    roots = jn_zeros(0, 5000)
    disk = record["controls"]["disk"]
    np.testing.assert_allclose(disk["lambda_radial"], roots[:5]**2)
    np.testing.assert_allclose(disk["g_radial"], 4*np.pi/roots[:5]**2)
    np.testing.assert_allclose(disk["moments"],
                               [np.sum(4*np.pi/roots**(2*k+2)) for k in range(1, 7)])
    assert disk["moments"][0] == pytest.approx(np.pi/8, abs=1e-10)


def test_swapped_gww_weights_fail_record_consistency():
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    first = copy.deepcopy(record["cases"]["gww1"]["12-2"])
    first["g"] = record["cases"]["gww2"]["12-2"]["g"]
    with pytest.raises(AssertionError):
        check_spectrum(first, record["times"])
