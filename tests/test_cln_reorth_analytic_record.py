"""Check the analytic CLN record without FEM or Wolfram runtimes."""
import json
import math
from pathlib import Path

import numpy as np


def read_results():
    path = Path(__file__).resolve().parents[1] / "research" / "cln_reorth_analytic" / "results.json"
    return json.loads(path.read_bytes())


def test_slab_results_schema():
    result = read_results()
    assert len(result["slab"]) >= 3
    for member in result["slab"]:
        assert member["dofs"] == member["cells"] * member["order"]
        assert {"physical", "lanczos", "reorthogonalized"} == member["routes"].keys()
        for route in member["routes"].values():
            assert math.isfinite(route["seconds"]) and route["seconds"] >= 0
            residuals = route["solve_relative_residuals"]
            assert residuals and all(0 <= residual <= 1e-6 for residual in residuals)
            rows = route["stages"]
            assert len(rows) >= 20
            for stage, row in enumerate(rows, 1):
                assert row["stage"] == stage
                assert math.isfinite(row["K_orthogonality_defect"]) and row["K_orthogonality_defect"] >= 0
                for name, analytic in [
                    ("resistance", 4 * stage - 3), ("inductance", 1 / (4 * stage - 1))
                ]:
                    element = row[name]
                    assert math.isfinite(element) and element > 0
                    np.testing.assert_allclose(row[f"{name}_relative_error"], abs(element / analytic - 1))


def test_independent_slab_fe_elements():
    member = next(row for row in read_results()["slab"] if row["order"] == 2 and row["cells"] == 20)
    cells = member["cells"]
    size = 2 * cells + 1
    stiffness = np.zeros((size, size))
    mass = np.zeros_like(stiffness)
    local_k = cells / 3 * np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]])
    local_m = 1 / (30 * cells) * np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]])
    for cell in range(cells):
        ix = slice(2 * cell, 2 * cell + 3)
        stiffness[ix, ix] += local_k
        mass[ix, ix] += local_m
    k, m = stiffness[1:, 1:], mass[1:, 1:]
    q = np.zeros(size - 1)
    q[-1] = 1
    h = np.zeros_like(q)
    rows = member["routes"]["physical"]["stages"]
    for row in rows[:5]:
        increment = np.linalg.solve(k, q)
        r = q @ increment
        h += increment / r
        mh = m @ h
        inductance = h @ mh
        q -= mh / inductance
        np.testing.assert_allclose([row["resistance"], row["inductance"]],
                                   [1 / r, inductance], rtol=1e-8, atol=0)


def test_square_and_cylinder_results_schema():
    result = read_results()
    for case_name, dof_key in (("square", "dofs"), ("scalar_disk", "dofs"), ("at_cylinder", "t_dofs")):
        cases = result[case_name]
        assert len(cases) >= 3
        assert [case[dof_key] for case in cases] == sorted({case[dof_key] for case in cases})
        for member in cases:
            if case_name == "at_cylinder":
                assert 0 <= member["ungauged_t_source_relative_residual"] <= 1e-6
                assert member["a_dofs"] > 0 and member["tetrahedra"] > 0
            else:
                assert member["triangles"] > 0
            assert member["order"] >= 1
            assert member["ngsolve"]
            assert math.isfinite(member["assembly_seconds"])
            for route in member["routes"].values():
                rows = route["stages"]
                assert rows
                assert math.isfinite(route["seconds"]) and route["seconds"] >= 0
                for key, values in route.items():
                    if key.endswith("solve_relative_residuals"):
                        assert values and all(0 <= value <= 1e-6 for value in values)
                for stage, row in enumerate(rows, 1):
                    assert row["stage"] == stage
                    assert math.isfinite(row["K_orthogonality_defect"])
                    assert row["resistance_over_r0"] > 0 and row["inductance_over_mu"] > 0
                    if case_name != "square":
                        expected_r = 2 * stage - 1
                        aspect = member.get("length_over_radius", 1)
                        expected_l = 1 / (8 * np.pi * stage * aspect)
                        np.testing.assert_allclose(
                            row["resistance_relative_error"],
                            abs(row["resistance_over_r0"] / expected_r - 1),
                            atol=2e-15,
                        )
                        np.testing.assert_allclose(
                            row["inductance_relative_error"],
                            abs(row["inductance_over_mu"] / expected_l - 1),
                            atol=2e-15,
                        )
    assert max(result["wolfram_port_check"]["relative_error"].values()) <= 1e-12
