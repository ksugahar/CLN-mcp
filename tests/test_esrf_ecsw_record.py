"""Validate the committed ECSW record without assembling an FE model."""
import json
from math import isclose, isfinite
from pathlib import Path


def test_esrf_ecsw_record():
    path = (Path(__file__).resolve().parents[1] / "research" /
            "energy_pod_nonlinear_mmm" / "esrf_ecsw.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    check_variant(data, len(data["training"]))
    extended = data["extended_training"]
    drives = extended["training_drives"]
    original = [data["drives"][index] for index in data["training"]]
    assert len(set(drives)) == len(drives) == 10
    assert drives[:len(original)] == original
    assert all(abs(drive / data["drives"][index] - 1) > 0.01
               for drive in drives for index in data["holdouts"])
    assert extended["basis_sha256"] == data["basis_sha256"]
    for key in ("runtime", "elements", "dofs", "holdouts", "drives", "ranks", "training",
                "reference_residuals", "newton_tolerance", "rank_threshold", "budget_fractions",
                "tolerances"):
        assert extended[key] == data[key]
    extra_residuals = extended["extra_reference_residuals"]
    assert set(map(float, extra_residuals)) == set(drives) - set(original)
    assert all(0 <= residual <= 1e-6 for residual in extra_residuals.values())
    assert len(data["baselines"]) == len(extended["baselines"])
    for old, new in zip(data["baselines"], extended["baselines"]):
        assert (old["index"], old["rank"]) == (new["index"], new["rank"])
        assert old["vs_fom"].keys() == new["vs_fom"].keys()
        for key, value in old["vs_fom"].items():
            assert isclose(new["vs_fom"][key], value, rel_tol=1e-8, abs_tol=1e-12)
    check_variant(extended, len(drives))


def check_variant(data, training_count):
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
            assert item["sample_count"] <= group["rank"] * training_count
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
