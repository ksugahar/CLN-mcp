"""Check the committed Foster reference using a dense Krylov projection."""

import json
from pathlib import Path

import numpy as np


RECORD = Path(__file__).resolve().parents[1] / "research/cln_foster_reference/results.json"


def test_foster_fixture():
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    fixture = record["fixture"]
    nodes, weights = np.asarray(fixture["fixture"]).T
    basis = []
    vector = np.sqrt(weights / weights.sum())
    for _ in nodes:
        basis.append(vector)
        residual = nodes * vector
        for _ in range(2):
            for column in basis:
                residual -= np.dot(column, residual) * column
        if len(basis) < len(nodes):
            vector = residual / np.linalg.norm(residual)

    basis = np.column_stack(basis)
    jacobi = basis.T @ (nodes[:, None] * basis)
    r = 1 / weights.sum()
    rows = []
    for i, diagonal in enumerate(jacobi.diagonal()):
        if i:
            coupling = jacobi[i, i - 1]
            r *= (pivot / coupling) ** 2
            diagonal -= coupling**2 / pivot
        pivot = diagonal
        rows.append([r, r * pivot])
    np.testing.assert_allclose(fixture["exact"], rows, rtol=1e-11, atol=0)
    working_errors = fixture["errors_16_digits"]
    assert np.max(working_errors["rkpw"]) < 1e-14
    assert np.max(working_errors["qd"][-1]) > 1e-8
    for errors in fixture["errors_70_digits"].values():
        assert np.max(errors) < 1e-50


def test_continuum_records():
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    for name in ("slab", "cylinder", "square"):
        cases = record[name]
        assert len(cases) >= 2
        assert cases[0]["previous_relative"] is None
        assert np.all(np.diff([case["cutoff"] for case in cases]) > 0)
        for case in cases:
            elements = np.asarray(case["elements"])
            assert elements.shape == (40, 2)
            assert np.all(np.isfinite(elements) & (elements > 0))
            assert np.asarray(case["arithmetic_relative"]).shape == elements.shape


def test_analytic_closed_forms():
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    stages = np.array([1, 10, 20, 40])
    for name, expected in (
        ("slab", np.column_stack((4 * stages - 3, 1 / (4 * stages - 1)))),
        ("cylinder", np.column_stack((2 * stages - 1, 1 / (8 * stages)))),
    ):
        case = record[name][-1]
        actual = np.asarray(case["elements"])[stages - 1]
        errors = np.abs(actual / expected - 1)
        np.testing.assert_allclose(
            errors, np.asarray(case["closed_form_relative"])[stages - 1],
            rtol=0, atol=5e-15,
        )
        np.testing.assert_allclose(actual, expected, rtol=5e-4, atol=0)


def test_square_memo_intervals():
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    memo_path = RECORD.parents[1] / "cln_reorth_analytic/memo-reference.json"
    memo = json.loads(memo_path.read_text(encoding="utf-8"))
    rows = record["square"][-1]["elements"]
    for name, interval in memo["intervals"].items():
        stage, element = divmod(int(name[1:]), 2)
        assert interval["lower"] <= rows[stage][element] <= interval["upper"], name
        excess = rows[stage][element] / interval["lower"] - 1
        position = (rows[stage][element] - interval["midpoint"]) / interval["half_width"]
        assert -1.001 <= position < -0.2, name
        comparison = record["square_memo_endpoints"][name]
        assert comparison["relative_above_lower"] == excess
        assert comparison["half_width_position"] == position
