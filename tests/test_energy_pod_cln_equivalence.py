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
