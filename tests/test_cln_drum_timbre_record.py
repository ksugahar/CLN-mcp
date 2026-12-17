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

def check_transplant_weights(record, tile_index=0):
    first, second = record["gww"]
    np.testing.assert_allclose(first["lambda"], second["lambda"], rtol=0, atol=1e-10)
    assert len(first["lambda"]) == 60
    np.testing.assert_array_equal(first["tile_mode"], second["tile_mode"])
    tile = np.array(first["tile_mode"])
    assert tile.any() and (~tile).any()
    for source, target in ((first, second), (second, first)):
        integrals = np.asarray(source["integrals"])
        weights = np.asarray(target["weights"])
        np.testing.assert_allclose(np.sum(integrals, axis=0)**2, source["weights"],
                                   rtol=0, atol=2e-12)
        np.testing.assert_allclose(8*integrals[tile_index, ~tile]**2, weights[~tile],
                                   rtol=0, atol=2e-12)
        np.testing.assert_allclose(np.array(source["weights"])[tile], weights[tile],
                                   rtol=0, atol=2e-12)


def test_gww_transplantation():
    record = json.loads(RECORD.with_name("transplantation.json").read_text(encoding="utf-8"))
    check_transplant_weights(record)
    assert record["torsion_modulo_65521"] == [3578, 14255]
    original = json.loads(RECORD.read_text(encoding="utf-8"))["cases"]
    for i, drum in enumerate(record["gww"], 1):
        np.testing.assert_allclose(drum["weights"], original[f"gww{i}"]["4-1"]["g"][:60],
                                   rtol=0, atol=2e-12)
    with pytest.raises(AssertionError):
        check_transplant_weights(record, tile_index=1)

    a, b = (np.array(drum["orientation"]) for drum in record["gww"])
    incidence = np.array(record["incidence"])
    np.testing.assert_array_equal(incidence.T @ incidence, 2*np.eye(7)+1)
    np.testing.assert_array_equal(b @ incidence, [3, -1, -1, -1, -1, -1, -1])
    np.testing.assert_array_equal(incidence @ a, [3, -1, -1, -1, -1, -1, -1])
    alpha = 1/np.sqrt(2)
    transform = b[:, None]*(alpha*incidence+(1-3*alpha)/7)*a
    np.testing.assert_allclose(transform.T @ transform, np.eye(7), rtol=0, atol=1e-14)
    np.testing.assert_allclose(transform.sum(axis=0), record["column_sums"], atol=1e-14)
    np.testing.assert_allclose(transform.sum(axis=1), record["row_sums"], atol=1e-14)


def test_bcds_homophonic_points():
    record = json.loads(RECORD.with_name("transplantation.json").read_text(encoding="utf-8"))
    a, b = record["homophonic"]
    lam = np.array(a["lambda"])
    assert len(lam) == 60
    np.testing.assert_allclose(lam, b["lambda"], rtol=0, atol=1e-8)
    cuts = np.r_[0, np.flatnonzero(np.diff(lam)>1e-8)+1]
    assert max(a["weights"]) > 0.01
    np.testing.assert_allclose(np.add.reduceat(a["weights"], cuts),
                               np.add.reduceat(b["weights"], cuts), rtol=0, atol=1e-8)
