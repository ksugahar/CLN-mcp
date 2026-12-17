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


def assert_acquisition_ranking(rows):
    counts = [row["acquisition_ties"] for row in rows[:-1]]
    assert all(1 <= c["within_1e-12"] <= c["within_1e-6"] <= c["available"]
               for c in counts)
    assert any(c["within_1e-6"] < c["available"] for c in counts[1:])


def assert_all_acquisition_rankings(record):
    for case in record["bayesian"].values():
        for name in ("energy_rbf", "energy_matern", "euclidean_rbf", "euclidean_matern"):
            assert_acquisition_ranking(case["methods"][name]["rows"])


def test_acquisition_ranking_rejects_constant_score():
    record = load("wolfram")
    assert_all_acquisition_rankings(record)
    rows = record["bayesian"]["slab"]["methods"]["energy_rbf"]["rows"]
    for row in rows[:-1]:
        counts = row["acquisition_ties"]
        counts["within_1e-12"] = counts["within_1e-6"] = counts["available"]
    with pytest.raises(AssertionError):
        assert_acquisition_ranking(rows)


def assert_passivity_records(record):
    for case in record["bayesian"].values():
        variants = case["passivity_cases"]
        assert variants["negative_definite"]["shifted_compliance_positive_ladder"]
        assert not variants["negative_indefinite"]["shifted_compliance_positive_ladder"]
        assert not variants["complex_split"]["shifted_compliance_positive_ladder"]
        mutation = variants["complex_transpose"]
        assert not mutation["real_basis"]
        assert mutation["positive_real_certificate"] is None
        assert any(abs(pole[1]) > 1e-4 for pole in mutation["poles"])
        assert mutation["min_eigenvalue_over_norm"] is None
        real = [v for name, v in variants.items() if name != "complex_transpose"]
        real += [row["passivity"] for method in case["methods"].values()
                 for row in method["rows"] if row["passivity"] is not None]
        assert len(real) == 41
        for row in real:
            assert row["real_basis"] and row["poles_real_nonpositive"]
            assert min(row["min_eigenvalue_over_norm"]) > 0
            assert max(row["symmetry"]) < 1e-12
            assert row["min_real_over_max_abs"] >= 0
            certificate = row["positive_real_certificate"]
            assert certificate["positive_real"]
            assert certificate["constant"] >= 0 and certificate["slope"] >= 0
            assert all(p < 0 for p in certificate["poles"])
            assert sorted(certificate["poles"]) == pytest.approx(
                sorted(p[0] for p in row["poles"]), rel=1e-8)
            signs = certificate["residue_signs"]
            if certificate["form"] == "impedance_foster":
                assert all(sign <= 0 for sign in signs)
            else:
                assert all(sign >= 0 for sign in signs)


def test_passivity_records():
    assert_passivity_records(load("wolfram"))


def check_cylinder_passivity(np, scipy, record):
    data = load("pencils")["cylinder"]
    a = 1 / np.asarray(data["stiffness"])
    b = np.asarray(data["port"])
    rate = 1 / a.max()
    shift = -1.5 * rate
    d = 1 + shift * a
    snapshots = np.column_stack([b / d * (a / d)**j for j in range(3)])
    q, _ = scipy.qr(snapshots, mode="economic")
    k = q.T @ q
    m = (q.T * a) @ q
    port = q.T @ b
    poles = -scipy.eigvalsh(k, m)
    omega = np.r_[0., rate * np.geomspace(1e-3, 1e4, 1001)]
    z = np.array([1 - 1j*w*(port @ scipy.solve(k + 1j*w*m, port))/data["volume"]
                  for w in omega])
    row = record["bayesian"]["cylinder"]["passivity_cases"]["negative_indefinite"]
    np.testing.assert_allclose(np.sort(poles), np.sort(np.asarray(row["poles"])[:, 0]),
                               rtol=1e-9)
    assert min(z.real)/max(abs(z)) == pytest.approx(row["min_real_over_max_abs"], abs=1e-11)
    certificate = row["positive_real_certificate"]
    feedthrough = 1 - port @ scipy.solve(m, port) / data["volume"]
    assert certificate["constant"] == pytest.approx(feedthrough, abs=1e-12)
    reconstructed = feedthrough + np.sum(
        np.asarray(certificate["residues"]) /
        (1j*omega[:, None] - np.asarray(certificate["poles"])), axis=1)
    np.testing.assert_allclose(reconstructed, z, rtol=1e-10, atol=1e-12)
    assert scipy.eigvalsh(k + shift*m)[0] < 0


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
    check_cylinder_passivity(np, scipy, record)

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
                   check=True, timeout=240)
    live = json.loads(output.read_text(encoding="utf-8"))
    assert_match(live, load("python"))
    assert_interior_acquisition(live)
    assert_passivity_records(live)
    assert_all_acquisition_rankings(live)


def assert_shifted_equivalence(record):
    assert record["working_digits"] == 50
    for case in ("slab", "cylinder"):
        rows = record[case]["rows"]
        assert [r["shift"] for r in rows] == [[0, 0], [1, 0], [-0.5, 0], [0, 1]]
        assert [r["rank"] for r in rows] == [3, 3, 3, 6]
        for row in rows:
            assert len(row["principal_angles_rad"]) == row["rank"]
            assert max(row["principal_angles_rad"]) < 1e-30
            assert row["transfer_error"] < 1e-30
            assert row["ladder_transfer_error"] < 1e-30
            prefix_errors = row["field_ladder_element_errors"]
            assert len(prefix_errors) == 3 and max(map(max, prefix_errors)) < 1e-30
            if row["shift"][1]:
                defects = row["conjugate_moment_defects"]
                assert len(defects) == 2
                assert all(len(values) == 6 and max(values) < 1e-30 for values in defects)
            else:
                assert row["conjugate_moment_defects"] is None
            assert max(max(pair) for pair in row["ladder_element_errors"]) < 1e-30
            for key in ("pod_moment_defects", "cln_moment_defects"):
                assert len(row[key]) == 6 and max(row[key]) < 1e-30
            mutations = row["mutations"]
            assert mutations["euclidean_full"] < 1e-30
            for key in ("drop_snapshot", "drop_last_mode", "euclidean_truncated"):
                assert mutations[key] > 1e-8
            gaps = [item["max_angle_rad"] for item in row["confluent"]]
            assert 0 < gaps[2] < gaps[1] < gaps[0]
        assert rows[0]["physical_s_substitution_error"] < 1e-30
        assert min(r["physical_s_substitution_error"] for r in rows[1:]) > 1e-4


@pytest.mark.parametrize("row_index, shift", [(1, 1.), (3, 1j)])
def test_shifted_equivalence_python(row_index, shift):
    np = pytest.importorskip("numpy")
    scipy = pytest.importorskip("scipy.linalg")
    record = load("shifted")
    assert_shifted_equivalence(record)
    fixture = load("pencils")["cylinder"]
    mass = 1 / np.asarray(fixture["stiffness"])
    scale = mass.max()
    mass /= scale
    b = np.asarray(fixture["port"])
    d = 1 + shift*mass
    snapshots = np.column_stack([b/d * (mass/d)**j for j in range(3)])
    q, _ = scipy.qr(snapshots, mode="economic")
    # Plain transpose gives the unsplit three-stage model at a complex shift.
    k = q.T @ q
    m = q.T @ (mass[:, None] * q)
    port = q.T @ b
    k0 = k + shift*m
    magnetic = scipy.solve(k0, port)
    electric = np.zeros_like(magnetic)
    ladder = []
    for _ in range(3):
        l = magnetic @ k0 @ magnetic
        electric += magnetic/l
        r = 1/(electric @ m @ electric)
        ladder.append((l, r))
        magnetic -= r*scipy.solve(k0, m @ electric)
    row = record["cylinder"]["rows"][row_index]
    pairs = np.asarray(row["ladder_pod"])[:3]
    np.testing.assert_allclose(ladder, pairs[:, :, 0] + 1j*pairs[:, :, 1], rtol=1e-10)
    point = 17j
    tail = ladder[-1][1]
    for j in (1, 0):
        tail = ladder[j][1] + 1/(1/((point-shift)*ladder[j+1][0]) + 1/tail)
    reduced = port @ scipy.solve(k + point*m, port)
    assert 1/(1/ladder[0][0] + (point-shift)/tail) == pytest.approx(reduced, rel=1e-10)


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="WolframScript unavailable")
def test_live_shifted_equivalence(tmp_path):
    output = tmp_path / "shifted.json"
    subprocess.run(["wolframscript", "-file", str(STUDY / "study.wls"), str(output), "shifted"],
                   check=True, timeout=180)
    assert_shifted_equivalence(json.loads(output.read_text(encoding="utf-8")))
