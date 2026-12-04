"""Exercise the published comparison on a small finite-element pencil."""
import importlib.util
from pathlib import Path

import pytest


def test_slab_energy_pod_matches_ladder():
    pytest.importorskip("scipy")
    pytest.importorskip("ngsolve")
    path = Path(__file__).resolve().parents[1] / "research/energy_pod_cln_equivalence/run.py"
    spec = importlib.util.spec_from_file_location("energy_pod_cln_example", path)
    example = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(example)

    rows = example.compare("slab", example.slab(24), 3)["orders"]
    for row in rows:
        assert row["methods"]["POD"]["Z_vs_ladder"] < 1e-10
        assert row["methods"]["Arnoldi"]["moment_defect"] < 1e-10
        assert row["mutations"]["double_S"]["Z_vs_ladder"] > 1e-3
    for mutation in ("drop_last_POD_mode", "drop_last_snapshot", "Euclidean_truncation"):
        assert rows[-1]["mutations"][mutation]["Z_vs_ladder"] > 1e-3
    assert rows[-1]["mutations"]["multipoint"]["moment_defect"] > 1e-4


def test_surface_snapshot_resolves_deep_skin_band():
    pytest.importorskip("scipy")
    path = (Path(__file__).resolve().parents[1] /
            "research/energy_pod_cln_equivalence/skin_band.py")
    spec = importlib.util.spec_from_file_location("skin_band_example", path)
    example = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(example)

    result = example.demonstrate((1.0,), cells=12, count=31)
    assert result["skin_ratio"][-1] >= 300
    assert len(result["budgets"][0]["shifted"]) >= 7
    surface = next(row for row in result["surface"] if row["total"] == 2)
    assert surface["max_admittance_error"] < result["budgets"][0]["zero"]["max_admittance_error"]
    assert surface["bulk_projection_defect"] < 1e-10
    assert surface["min_admittance_real"] > 0
