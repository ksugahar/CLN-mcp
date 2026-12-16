"""Check the analytic CLN record without FEM or Wolfram runtimes."""
import json
import math
import runpy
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


def slab_test_pencil():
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
    return member, stiffness[1:, 1:], mass[1:, 1:]


def test_independent_slab_fe_elements():
    member, k, m = slab_test_pencil()
    size = len(k) + 1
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


def test_independent_reorthogonalized_slab_stage():
    member, stiffness, mass = slab_test_pencil()
    factor = np.linalg.cholesky(stiffness)
    left = np.linalg.solve(factor, mass)
    operator = np.linalg.solve(factor, left.T).T
    load = np.zeros(len(stiffness))
    load[-1] = 1
    seed = np.linalg.solve(factor, load)
    basis = [seed / np.linalg.norm(seed)]
    for _ in range(4):
        q = np.column_stack(basis)
        candidate = operator @ basis[-1]
        for _ in range(2):
            candidate -= q @ (q.T @ candidate)
        basis.append(candidate / np.linalg.norm(candidate))
    q = np.column_stack(basis)
    jacobi = np.linalg.cholesky(q.T @ operator @ q)
    stage = 4
    inverse_resistance = (seed @ seed) * np.prod(
        (np.diag(jacobi, -1) / np.diag(jacobi)[:-1])**2
    )
    row = member["routes"]["reorthogonalized"]["stages"][stage]
    np.testing.assert_allclose(
        [row["resistance"], row["inductance"]],
        [1 / inverse_resistance, jacobi[stage, stage]**2 / inverse_resistance],
        rtol=1e-8, atol=0,
    )


def test_symmetry_record():
    result = read_results()
    members = result["square_symmetry"]
    assert {(m["divisions"], m["shape"]) for m in members} == {
        (n, shape) for n in (50, 200, 500) for shape in ("memo", "crossed", "projected")
    }
    actions = {
        "reflect_x", "reflect_y", "swap_xy", "reflect_antidiagonal",
        "rotate_90", "rotate_180", "rotate_270", "projector",
    }
    for member in members:
        for route in ("physical", "reorthogonalized", "arnoldi_two_pass"):
            rows = member["routes"][route]["stages"]
            assert [row["stage"] for row in rows] == list(range(1, 13))
            for row in rows:
                defects = row["sampled_D4_mass_defects"]
                assert defects.keys() == actions
                assert all(math.isfinite(value) and value >= 0 for value in defects.values())
    cylinder = result["at_cylinder_symmetry"]
    for route in ("physical", "reorthogonalized"):
        case = cylinder["tetrahedral"]["routes"][route]
        assert len(case["sampled_current_symmetry"]) == len(case["stages"]) == 9
        sample = case["sampled_current_symmetry"][6]
        assert len(sample["midplane_axial_fourier_magnitudes"]) == len(sample["radii"])
        radial = cylinder["radial_galerkin"][-1]["routes"][route]
        assert [row["stage"] for row in radial["stages"]] == list(range(1, 10))


def compute_square(divisions, crossed):
    from scipy.linalg import cho_factor, cho_solve

    sources = Path(__file__).resolve().parents[1] / "research" / "cln_reorth_analytic"
    ladders = runpy.run_path(str(sources / "analytic.py"))["ladders"]
    square_transforms = runpy.run_path(str(sources / "symmetry.py"))["square_transforms"]
    iy, ix = np.indices((divisions + 1, divisions + 1))
    grid = np.column_stack((2 * ix.ravel(), 2 * iy.ravel()))
    stride = divisions + 1
    a = (iy[:-1, :-1] * stride + ix[:-1, :-1]).ravel()
    b, d = a + 1, a + stride
    c = d + 1
    if crossed:
        center = len(grid) + np.arange(len(a))
        grid = np.vstack((grid, grid[a] + 1))
        triangles = np.vstack([np.column_stack((u, v, center)) for u, v in
                               ((a, b), (b, c), (c, d), (d, a))])
    else:
        triangles = np.vstack((np.column_stack((a, b, c)), np.column_stack((a, c, d))))
    xy = grid[triangles] / (2 * divisions)
    edges = np.roll(xy, -1, axis=1) - np.roll(xy, 1, axis=1)
    area = np.abs(np.linalg.det(xy[:, 1:] - xy[:, :1])) / 2
    local_k = (edges @ edges.transpose(0, 2, 1)) / (4 * area[:, None, None])
    local_m = area[:, None, None] * (1 + np.eye(3)) / 12
    k = np.zeros((len(grid), len(grid)))
    m = np.zeros_like(k)
    slots = (triangles[:, :, None], triangles[:, None, :])
    np.add.at(k, slots, local_k)
    np.add.at(m, slots, local_m)
    interior = ((grid > 0) & (grid < 2 * divisions)).all(axis=1)
    a_factor = cho_factor(k[np.ix_(interior, interior)])
    mass_factor = cho_factor(m)
    coupling = m[interior, :]
    capacity = coupling.T @ cho_solve(a_factor, coupling)
    project = None
    if crossed:
        indices = np.full((2 * divisions + 1, 2 * divisions + 1), -1)
        x, y = grid.T
        indices[x, y] = np.arange(len(grid))
        orbit = np.stack([indices[i, j] for i, j in square_transforms(x, y, 2 * divisions).values()])
        def project(vector):
            return vector[orbit].mean(axis=0)
    r, c, *_ = ladders(
        m, capacity, m.sum(axis=1), lambda rhs: cho_solve(mass_factor, rhs),
        10, "reorthogonalized", project,
    )
    return 1 / r, c

def test_small_square_symmetry_reduces_the_stage_jump():
    sources = Path(__file__).resolve().parents[1] / "research" / "cln_reorth_analytic"
    reference = json.loads((sources / "memo-reference.json").read_bytes())["intervals"]
    expected_r = np.array([1, *(reference[f"R{2*i}"]["midpoint"] for i in range(1, 10))])
    expected_l = np.array([reference[f"L{2*i+1}"]["midpoint"] for i in range(9)])

    def comparison(crossed):
        resistance, inductance = compute_square(32, crossed)
        error = abs(resistance / expected_r - 1)
        error[:9] = np.maximum(error[:9], abs(inductance[:9] / expected_l - 1))
        return np.diff(error)

    as_meshed = comparison(False)
    projected = comparison(True)
    assert np.argmax(as_meshed) == 4  # Increase from stage 5 to stage 6.
    assert as_meshed[4] > max(projected)
