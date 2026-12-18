"""Validate the committed ECSW record without assembling an FE model."""
import json
from math import isfinite
from pathlib import Path


def test_esrf_ecsw_record():
    path = (Path(__file__).resolve().parents[1] / "research" /
            "energy_pod_nonlinear_mmm" / "esrf_ecsw.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["schema"] == 1
    holdouts = {str(index) for index in data["holdouts"]}
    baselines = {(row["index"], row["rank"]): row for row in data["baselines"]}
    threshold = data["rank_threshold"]
    qualifying = [
        rank for rank in sorted({rank for _, rank in baselines})
        if all(baselines[i, rank]["converged"] and
               max(baselines[i, rank]["vs_fom"].values()) <= threshold
               for i in data["holdouts"])
    ]
    assert qualifying == data["joint_threshold_ranks"] == []
    assert data["ranks"] == [4, 5]
    assert [group["rank"] for group in data["sweep"]] == data["ranks"]

    for group in data["sweep"]:
        assert len({item["sample_count"] for item in group["sets"]}) >= 2
        for item in group["sets"]:
            assert item["sample_count"] <= group["rank"] * len(data["training"])
            elements, weights = item["elements"], item["weights"]
            assert item["sample_count"] == len(set(elements)) == len(weights)
            assert all(0 <= element < data["elements"] for element in elements)
            assert all(isfinite(weight) and weight > 0 for weight in weights)
            assert all(item["nnls_residual"] <= tolerance for tolerance in item["tolerances"])
            assert set(item["holdouts"]) == holdouts
            for row in item["holdouts"].values():
                if row["converged"]:
                    assert row["failure"] is None
                    assert row["residual"] <= data["newton_tolerance"]
                    assert len(row["tangent_min_eigenvalues"]) == row["iterations"] + 1
                    assert min(row["tangent_min_eigenvalues"]) > 0
                    assert set(row["vs_fom"]) == {"total_field", "reaction_field", "M_energy"}
                    assert set(row["vs_unsampled"]) == set(row["vs_fom"])
                else:
                    assert row["failure"]
