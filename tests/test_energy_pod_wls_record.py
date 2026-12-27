"""Check the recorded Wolfram results against the Python pencil."""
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


def assert_passivity_records(record):
    assert record["passivity"].keys() == {"slab", "cylinder"}
    for variants in record["passivity"].values():
        assert variants["negative_definite"]["shifted_compliance_positive_ladder"]
        assert not variants["negative_indefinite"]["shifted_compliance_positive_ladder"]
        assert not variants["complex_split"]["shifted_compliance_positive_ladder"]
        mutation = variants["complex_transpose"]
        assert not mutation["real_basis"]
        assert mutation["positive_real_certificate"] is None
        assert any(abs(pole[1]) > 1e-4 for pole in mutation["poles"])
        assert mutation["min_eigenvalue_over_norm"] is None
        real = [v for name, v in variants.items() if name != "complex_transpose"]
        assert len(real) == 5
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


REAL_SHIFTS = {"zero": 0, "positive": 1, "negative_definite": -0.5,
               "negative_indefinite": -1.5, "complex_split": 1j}


def recompute_passivity(np, scipy, a, b, volume):
    """Rebuild the five real projections from the diagonal pencil (I, a)."""
    rate = 1 / a.max()
    omega = np.r_[0., rate * np.geomspace(1e-3, 1e4, 1001)]
    rows = {}
    for name, factor in REAL_SHIFTS.items():
        d = 1 + factor * rate * a
        raw = np.column_stack([b / d * (a / d)**j for j in range(3)])
        raw = raw / np.linalg.norm(raw, axis=0)
        q = scipy.orth(np.hstack([raw.real, raw.imag]) if np.iscomplexobj(raw) else raw,
                       rcond=1e-12)
        m = (q.T * a) @ q
        port = q.T @ b
        inner = scipy.null_space(port[None, :]) if volume == 0 else np.eye(len(port))
        poles = -1 / scipy.eigvalsh(inner.T @ m @ inner)
        g = np.array([port @ scipy.solve(np.eye(len(port)) + 1j*w*m, port) for w in omega])
        z = 1 / g if volume == 0 else 1 - 1j*omega*g/volume
        rows[name] = dict(rank=len(port), poles=np.sort(poles), z=z, omega=omega,
                          mass=scipy.eigvalsh(m)[0] / scipy.eigvalsh(m)[-1],
                          margin=min(z.real) / max(abs(z)))
    return rows


def assert_passivity_values(np, record, expected):
    for case, rows in expected.items():
        for name, row in rows.items():
            stored = record["passivity"][case][name]
            assert stored["rank"] == row["rank"]
            np.testing.assert_allclose(np.sort(np.asarray(stored["poles"])[:, 0]),
                                       row["poles"], rtol=1e-8)
            assert stored["min_eigenvalue_over_norm"] == pytest.approx([1, row["mass"]], rel=1e-8)
            assert stored["min_real_over_max_abs"] == pytest.approx(row["margin"], rel=1e-8)
            part = stored["positive_real_certificate"]
            s = 1j * row["omega"]
            poles = np.asarray(part["poles"])
            weights = np.asarray(part["weights"])
            if part["form"] == "impedance_foster":
                terms = weights * s[:, None] / (s[:, None] - poles)
            else:
                terms = weights / (s[:, None] - poles)
            residues = poles * weights if part["form"] == "impedance_foster" else weights
            assert part["residue_signs"] == np.sign(residues).tolist()
            assert len(poles) == len(weights) > 0
            np.testing.assert_allclose(part["constant"] + part["slope"]*s + terms.sum(axis=1),
                                       row["z"], rtol=1e-8)


def test_passivity_recomputed(monkeypatch):
    np = pytest.importorskip("numpy")
    scipy = pytest.importorskip("scipy.linalg")
    monkeypatch.syspath_prepend(str(STUDY.parent / "energy_pod_cln_equivalence"))
    from run import energy_pencil

    data = load("pencils")
    operator, port, _ = energy_pencil(tuple(
        np.vectorize(lambda x: float(Fraction(x)))(data["slab"][key]) for key in ("K", "M", "b")))
    values, vectors = scipy.eigh(operator)
    cylinder = data["cylinder"]
    expected = {"slab": recompute_passivity(np, scipy, values, vectors.T @ port, 0),
                "cylinder": recompute_passivity(np, scipy, 1/np.asarray(cylinder["stiffness"]),
                                                np.asarray(cylinder["port"]), cylinder["volume"])}
    record = load("wolfram")
    assert_passivity_values(np, record, expected)
    for change in ({"min_real_over_max_abs": 0.5},
                   {"positive_real_certificate": dict(
                       record["passivity"]["slab"]["zero"]["positive_real_certificate"],
                       residue_signs=[])}):
        wrong = load("wolfram")
        wrong["passivity"]["slab"]["zero"].update(change)
        with pytest.raises(AssertionError):
            assert_passivity_values(np, wrong, expected)


def test_readme_table_follows_record():
    record = load("wolfram")["passivity"]
    text = (STUDY / "README.md").read_text(encoding="utf-8")
    for label, pick in (
            ("Largest relative matrix symmetry defect", lambda r: max(max(x["symmetry"]) for x in r)),
            ("Smallest normalized mass eigenvalue",
             lambda r: min(x["min_eigenvalue_over_norm"][1] for x in r)),
            ("Smallest sampled real part divided by peak modulus",
             lambda r: min(x["min_real_over_max_abs"] for x in r))):
        line = next(row for row in text.splitlines() if row.startswith("| " + label))
        shown = [float(cell) for cell in line.split("|")[2:4]]
        assert shown == pytest.approx(
            [pick([record[case][name] for name in REAL_SHIFTS]) for case in ("slab", "cylinder")],
            rel=5e-3)


def test_python_recomputation(monkeypatch):
    np = pytest.importorskip("numpy")
    pytest.importorskip("scipy")
    monkeypatch.syspath_prepend(str(STUDY.parent / "energy_pod_cln_equivalence"))
    from run import compare

    data = load("pencils")["slab"]
    pencil = tuple(np.vectorize(lambda x: float(Fraction(x)))(data[key])
                   for key in ("K", "M", "b"))
    record = load("wolfram")
    reference = load("python")
    reference["slab"] = compare("slab", pencil, 3)
    assert_match(record, reference)


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="WolframScript unavailable")
def test_live_wolfram(tmp_path):
    output = tmp_path / "wolfram.json"
    subprocess.run(["wolframscript", "-file", str(STUDY / "study.wls"), str(output)],
                   check=True, timeout=240)
    live = json.loads(output.read_text(encoding="utf-8"))
    assert_match(live, load("python"))
    assert_passivity_records(live)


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
