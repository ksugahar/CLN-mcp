"""Check the recorded Wolfram results against the Python pencil and GP."""
import json
from fractions import Fraction
from pathlib import Path
import shutil
import subprocess

import pytest

STUDY = Path(__file__).resolve().parents[1] / "research" / "energy_pod_wls"


def load(name):
    return json.loads((STUDY / "data" / (name + ".json")).read_text(encoding="utf-8"))


def assert_match(wolfram, python):
    for wl_row, py_row in zip(wolfram["slab"], python["slab"]["orders"], strict=True):
        assert wl_row["N"] == py_row["N"]
        for group in ("methods", "mutations"):
            assert wl_row[group].keys() == py_row[group].keys()
            for name in py_row[group]:
                for key, expected in py_row[group][name].items():
                    assert wl_row[group][name][key] == pytest.approx(
                        expected, rel=1e-10, abs=2e-12 if key == "orthogonality" else 1e-12
                    )
        for key in ("raw_gram_condition", "omitted_even_moment_defect"):
            assert wl_row[key] == pytest.approx(py_row[key], rel=1e-10)
    for name, expected in python["cylinder"].items():
        assert wolfram["cylinder"][name] == pytest.approx(expected, rel=1e-10, abs=1e-11)


def test_recorded_wolfram_results():
    record = load("wolfram")
    assert_match(record, load("python"))
    mutated = load("wolfram")
    row = mutated["slab"][-1]
    row["methods"]["POD"] = row["mutations"]["double_S"]
    with pytest.raises(AssertionError):
        assert_match(mutated, load("python"))
    for row in record["slab_50"]:
        assert row["methods"]["POD"]["Z_vs_ladder"] < 1e-40
        assert row["methods"]["Arnoldi"]["moment_defect"] < 1e-40
    for case in record["bayesian"].values():
        assert len(case["methods"]) == 8
        for method in case["methods"].values():
            rows = method["rows"]
            assert [r["budget"] for r in rows] == list(range(2, 11))
            assert all(r["error"] >= 0 and r["rank"] > 0 for r in rows)
            assert method["targets"] == [
                next((r["budget"] for r in rows if r["error"] <= target), None)
                for target in (1e-3, 1e-6)
            ]


def assert_interior_acquisition(record):
    for case in record["bayesian"].values():
        for name in ("energy_rbf", "energy_matern", "euclidean_rbf", "euclidean_matern"):
            rows = case["methods"][name]["rows"]
            selected = rows[1]["indices"][-1]
            assert min(abs(selected - i) for i in rows[0]["indices"]) > 1, name


def test_first_acquisition_covers_interior():
    assert_interior_acquisition(load("wolfram"))


def test_python_recomputation(monkeypatch):
    np = pytest.importorskip("numpy")
    scipy = pytest.importorskip("scipy.linalg")
    monkeypatch.syspath_prepend(str(STUDY.parent / "energy_pod_cln_equivalence"))
    from run import compare, energy_pencil

    data = load("pencils")["slab"]
    pencil = tuple(np.vectorize(lambda x: float(Fraction(x)))(data[key])
                   for key in ("K", "M", "b"))
    record = load("wolfram")
    reference = load("python")
    reference["slab"] = compare("slab", pencil, 3)
    assert_match(record, reference)

    operator, port, _ = energy_pencil(pencil)
    values, vectors = scipy.eigh(operator)
    port = vectors.T @ port
    bayesian = record["bayesian"]["slab"]
    grid = np.asarray(bayesian["omega"])
    first = bayesian["methods"]["energy_rbf"]["first_acquisition"]
    indices = np.asarray(first["indices"], dtype=int) - 1
    x = np.log(grid)
    x = (x - x[0]) / (x[-1] - x[0])
    snapshots = port[:, None] / (1 + 1j * values[:, None] * grid[indices])
    modes, _, _ = scipy.svd(np.column_stack((snapshots.real, snapshots.imag)),
                            full_matrices=False)
    coefficients = (modes.T @ snapshots) / np.maximum(1e-15, abs(port @ snapshots))

    def gp(y):
        centered = y - y.mean()
        candidates = []
        for length in 2.0 ** np.arange(-6, 2):
            cov = np.exp(-0.5 * ((x[indices, None] - x[indices]) / length)**2)
            cov += 1e-7 * np.eye(len(indices))
            root = scipy.cholesky(cov, lower=True)
            alpha = scipy.cho_solve((root, True), centered)
            variance = centered @ alpha / len(indices)
            nll = len(indices) * np.log(variance) + 2 * np.log(root.diagonal()).sum()
            candidates.append((nll, length, root, alpha, variance))
        _, length, root, alpha, variance = min(candidates, key=lambda row: row[0])
        cross = np.exp(-0.5 * ((x[indices, None] - x) / length)**2)
        solved = scipy.solve_triangular(root, cross, lower=True)
        return variance * np.maximum(0, 1 - (solved**2).sum(axis=0))

    real_var = np.asarray([gp(y) for y in coefficients.real])
    imag_var = np.asarray([gp(y) for y in coefficients.imag])
    weights = modes.T @ port
    score = np.sqrt(weights**2 @ (real_var + imag_var))
    np.testing.assert_allclose(score, first["scores"], rtol=1e-8, atol=1e-10)
    score[indices] = -np.inf
    tied = np.flatnonzero(score >= score.max() * (1 - 1e-12))
    distance = abs(tied[:, None] - indices).min(axis=1)
    assert tied[distance.argmax()] + 1 == first["selected"]


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="WolframScript unavailable")
def test_live_wolfram(tmp_path):
    output = tmp_path / "wolfram.json"
    subprocess.run(["wolframscript", "-file", str(STUDY / "study.wls"), str(output), "bayesian"],
                   check=True, timeout=120)
    live = json.loads(output.read_text(encoding="utf-8"))
    assert_match(live, load("python"))
    assert_interior_acquisition(live)
