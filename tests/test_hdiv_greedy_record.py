"""Check the nonlinear HDiv snapshot comparison record contract."""

import json
from pathlib import Path

RECORD = (Path(__file__).resolve().parents[1] / "research" /
          "energy_pod_nonlinear_mmm" / "greedy_report" / "comparison.json")


def test_hdiv_greedy_record():
    record = json.loads(RECORD.read_text(encoding="utf-8"))
    assert len(bytes.fromhex(record["radia_sha"])) == 20
    for key in ("wheel_sha256", "mesh_sha256"):
        assert len(bytes.fromhex(record[key])) == 32
    assert record["holdout_count"] == 30
    assert record["dofs"] > 0
    budget = record["budget"]
    assert isinstance(budget, int) and 1 <= budget <= 25
    assert set(record["methods"]) == set("ABCD")
    for method, rows in record["methods"].items():
        assert [row["full_solves"] for row in rows] == list(range(1, budget + 1))
        ranks = [row["rank"] for row in rows]
        assert 0 < min(ranks) and ranks == sorted(ranks)
        for row in rows:
            assert "point" not in row and "candidate_index" not in row
            added_per_solve = 3 if method == "D" else 1
            assert row["rank"] <= 1 + added_per_solve * row["full_solves"]
            assert 1 <= row["solver_threads"] <= 8
            assert 0 <= row["riesz_solves"] <= 200
            assert (row["riesz_solves"] > 0) == (method in ("C", "D"))
            for metric in ("total_field", "reaction_field", "m_energy"):
                assert 0 <= row[metric] < float("inf")
            assert row["full_seconds"] > 0
            assert row["sweep_seconds"] >= 0
            assert row["holdout_seconds"] > 0
            assert (row["tangent_seconds"] > 0) == (method == "D")
