"""Validate the committed ECSW record without assembling an FE model."""
import json
from math import isclose, isfinite
from pathlib import Path


def test_esrf_ecsw_record():
    path = (Path(__file__).resolve().parents[1] / "research" /
            "energy_pod_nonlinear_mmm" / "esrf_ecsw.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["joint_threshold_ranks"] == []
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
    for historical, measured, expected_drives in zip(
            (data, extended), data["rom_training"], (original, drives), strict=True):
        assert measured["drives"] == expected_drives
        assert set(measured["variants"]) == {"rom", "full_plus_rom"}
        expected_matches = []
        for name, groups in measured["variants"].items():
            rows_per_state = 1 if name == "rom" else 2
            check_variant({**historical, **measured, "sweep": groups},
                          rows_per_state * len(expected_drives))
            for full, variant in zip(historical["sweep"], groups, strict=True):
                assert full["rank"] == variant["rank"]
                assert variant["stop_reason"] in {
                    "candidate_budget_exhausted", "no_positive_correlation",
                    "roundoff_residual_after_tolerances",
                }
                assert all(item["refit"] in {"nnls", "bvls"} for item in variant["sets"])
                for i, row in enumerate(full["sets"]):
                    match = min(enumerate(variant["sets"]), key=lambda pair: (
                        abs(pair[1]["sample_count"] - row["sample_count"]),
                        pair[1]["nnls_residual"], pair[0]))
                    expected_matches.append(dict(variant=name, rank=full["rank"],
                                                 full_index=i, variant_index=match[0]))
        assert measured["matched_support"] == expected_matches


    ten_drive_r = data["rom_training"][1]["variants"]["rom"]
    for full, lifted in zip(extended["sweep"], ten_drive_r, strict=True):
        assert full["rank"] == lifted["rank"]
        f, r = full["sets"][-1], lifted["sets"][-1]
        assert r["sample_count"] == f["sample_count"]
        assert max(row["vs_unsampled"]["M_energy"] for row in r["holdouts"].values()) < max(
            row["vs_unsampled"]["M_energy"] for row in f["holdouts"].values()
        )


    levels = data["refined_meshes"]
    historical_labels = {"0.02", "0.025"}
    assert historical_labels <= levels.keys()
    wider_labels = levels.keys() - historical_labels
    assert wider_labels == {"0.006", "0.007"}
    document = path.with_suffix(".md").read_text(encoding="utf-8")
    table = document.split("## Mesh refinement at fixed rank and training drives", 1)[1]
    table = table.split("## ACA tolerance", 1)[0]
    for label in {"0.08", *historical_labels}:
        level = data if label == "0.08" else levels[label]
        assert table.count(f"| {label} | {level['elements']} | {level['dofs']} |") == 4
    wider_table = document.split("## Wider mesh refinement", 1)[1]
    for label in {"0.08", *levels}:
        level = data if label == "0.08" else levels[label]
        assert wider_table.count(f"| {label} | {level['elements']} | {level['dofs']} |") == 4
        if label in wider_labels:
            assert 4 * data["elements"] <= level["elements"]
            assert level["dofs"] <= 215000
    hashes = {data["runtime"]["mesh_sha256"]}
    for label, level in sorted(levels.items(), reverse=True):
        assert level["runtime"]["maxh"] == float(label)
        assert level["elements"] > data["elements"]
        assert level["dofs"] > data["dofs"]
        assert level["runtime"]["mesh_sha256"] not in hashes
        hashes.add(level["runtime"]["mesh_sha256"])
        assert level["training_drives"] == drives
        assert level["holdouts"] == data["holdouts"]
        assert level["ranks"] == data["ranks"]
        assert level["tolerances"] == data["tolerances"]
        assert level["budget_fractions"] == data["budget_fractions"]
        assert level["reference_residuals"].keys() == data["reference_residuals"].keys()
        assert level["extra_reference_residuals"].keys() == extra_residuals.keys()
        for residuals in ("reference_residuals", "extra_reference_residuals"):
            assert all(0 <= value <= 1e-6 for value in level[residuals].values())
        assert set(level["variants"]) == {"full", "rom"}
        for sweep in level["variants"].values():
            check_variant({**level, "sweep": sweep}, len(drives))
            assert all(group["stop_reason"] and all(item["refit"] in {"nnls", "bvls"}
                                                   for item in group["sets"])
                       for group in sweep)


    aca = data["aca_tolerance"]
    runs = aca["runs"]
    assert {run["eps"] for run in runs if run["backend"] == "hmat"} >= {1e-4, 1e-6, 1e-8, 1e-10}
    assert sum(run["backend"] == "exact-dense" or run["eps"] == 1e-12 for run in runs) == 1
    baseline = next(run for run in runs if run["eps"] == aca["eps_baseline"])
    for group in baseline["ranks"]:
        rows = group["online"]["unsampled"].values()
        for key, budget in aca["budget_by_rank"][str(group["rank"])].items():
            assert isclose(budget, aca["pod_error_fraction"] *
                           max(row["vs_fom"][key] for row in rows))
    for run in runs:
        assert run["stored_over_dense"] > 0
        assert [group["rank"] for group in run["ranks"]] == [4, 5]
        accepted = True
        for group in run["ranks"]:
            assert isfinite(group["projected_error"]) and group["projected_error"] >= 0
            eigenvalues = (group["demag_min_eigenvalue"], group["metric_min_eigenvalue"])
            assert all(isfinite(value) for value in eigenvalues)
            assert group["negative_eigenvalue"] is (min(eigenvalues) < 0)
            assert set(group["online"]) == {"unsampled", "ecsw_r"}
            budgets = aca["budget_by_rank"][str(group["rank"])]
            for rows in group["online"].values():
                assert set(rows) == {str(i) for i in data["holdouts"]}
                accepted &= all(row["converged"] and
                                all(row["vs_eps_1e_10"][key] <= bound
                                    for key, bound in budgets.items())
                                for row in rows.values())
        assert run["below_pod_error_budget"] is accepted


def test_cubit_ecsw_levels():
    path = (Path(__file__).resolve().parents[1] / "research" /
            "energy_pod_nonlinear_mmm" / "esrf_ecsw.json")
    data = json.loads(path.read_text(encoding="utf-8"))
    document = path.with_suffix(".md").read_text(encoding="utf-8")
    levels = data["cubit_meshes"]
    assert len(levels) == 2
    assert len({level["runtime"]["mesh_sha256"] for level in levels.values()}) == 2
    for size, level in levels.items():
        assert document.count(f"| {level['elements']:,} | {level['dofs']:,} |") == 4
        runtime = level["runtime"]
        assert runtime["mesher"] == "Cubit"
        assert runtime["size_m"] == float(size)
        quality = runtime["vol_check"]
        assert quality["passed"] is True
        assert quality["tetrahedron_count"] == level["elements"]
        assert quality["minimum_scaled_jacobian"] > 0
        drives = data["extended_training"]["training_drives"]
        assert level["training_drives"] == drives
        assert level["holdouts"] == data["holdouts"]
        residuals = [value for key in ("reference_residuals", "extra_reference_residuals")
                     for value in level[key].values()]
        assert len(residuals) == 13
        assert all(0 <= residual <= 1e-6 for residual in residuals)
        assert set(level["variants"]) == {"full", "rom"}
        for sweep in level["variants"].values():
            check_variant({**level, "sweep": sweep}, len(drives))
            assert all(group["stop_reason"] for group in sweep)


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
    assert qualifying == data["joint_threshold_ranks"]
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
