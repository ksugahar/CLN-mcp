import json
from pathlib import Path

import numpy as np
from scipy.optimize import root


RECORD = (
    Path(__file__).resolve().parents[1]
    / "research/energy_pod_nonlinear_inner_product/results.json"
)


def test_record_covers_all_metrics_and_ranks():
    data = json.loads(RECORD.read_text(encoding="utf-8"))
    assert data["schema"] == 2
    assert 15 <= data["snapshot_rank"] <= data["elements"]
    assert set(data["metrics"]) == {
        "euclidean", "k0", "fixed_tangent", "mean_tangent",
        "conductivity_mass", "shifted",
    }
    for metric in data["metrics"].values():
        assert len(metric["all_modes_transient_state_relative"]) == 2
        assert max(metric["all_modes_transient_state_relative"]) < 1e-7
        assert metric["all_modes_static_state_relative"] < 1e-7
        assert [row["rank"] for row in metric["rows"]] == list(range(1, 16))
        for row in metric["rows"]:
            assert row["static_min_hessian_eigenvalue"] > 0
            assert row["static_max_linear_relative_residual"] <= 1e-6
            assert len(row["transient"]) == 2
            for result in row["transient"]:
                assert result["min_hessian_eigenvalue"] > 0
                assert result["max_linear_relative_residual"] <= 1e-6
                assert result["max_balance_residual"] <= 1e-8
                assert result["reference_cycle_loss"] > 0
                for quantity in ("field", "port", "loss"):
                    assert 0 <= result[f"{quantity}_relative"] < np.inf


def test_scipy_recomputes_rank_three_transient_and_nonconvex_control():
    data = json.loads(RECORD.read_text(encoding="utf-8"))
    case = data["cross_check"]
    basis = np.asarray(case["basis"])
    n = data["elements"]
    assert basis.shape == (n, 3)
    d = n * np.diff(np.vstack([np.zeros(3), basis]), axis=0)
    # Assemble the consistent mass by integrating the P1 endpoint pairs.
    left = np.vstack([np.zeros(3), basis[:-1]])
    mass = (2 * (left.T @ left + basis.T @ basis)
            + left.T @ basis + basis.T @ left) / (6 * n)
    shift = data["sigma"] / data["dt"] * mass

    def residual(q, old_q, drive):
        b = d @ q
        magnetic = d.T @ (9 * b - 8 * np.arctan(b)) / n
        return magnetic + shift @ (q - old_q) - drive * basis[-1]

    def hessian(q):
        b = d @ q
        curvature = 1 + 8 * b**2 / (1 + b**2)
        return d.T @ (curvature[:, None] * d) / n + shift

    def storage(q):
        b = d @ q
        return np.mean(4.5 * b**2 - 8 * b * np.arctan(b) + 4 * np.log1p(b**2))

    drives = case["drives"]
    assert len(drives) == len(case["states"]) == len(case["balance_residuals"]) == 6
    assert len(drives) == len(case["mutated_states"]) == len(case["mutated_balance_residuals"])
    old_q = np.zeros(3)
    mutated_old = np.zeros(3)
    gamma = case["mutation_gamma"]
    mutation_matrix = shift - gamma * np.eye(3)
    for index, drive in enumerate(drives):
        result = root(residual, old_q, args=(old_q, drive),
                      jac=lambda q, *_: hessian(q), tol=1e-11)
        assert result.success, result.message
        assert np.linalg.norm(residual(result.x, old_q, drive)) < 1e-10
        q = result.x
        np.testing.assert_allclose(basis @ q, case["states"][index], atol=1e-9, rtol=1e-8)
        delta = q - old_q
        balance = storage(q) - storage(old_q) + delta @ shift @ delta - drive * (basis[-1] @ delta)
        assert balance <= 0
        np.testing.assert_allclose(balance, case["balance_residuals"][index], atol=1e-10)
        old_q = q

        mutated = np.linalg.solve(mutation_matrix, shift @ mutated_old + drive * basis[-1])
        np.testing.assert_allclose(basis @ mutated, case["mutated_states"][index], atol=1e-9)
        delta = mutated - mutated_old
        stored_change = -gamma * (mutated @ mutated - mutated_old @ mutated_old) / 2
        balance = stored_change + delta @ shift @ delta - drive * (basis[-1] @ delta)
        assert balance > 0
        np.testing.assert_allclose(balance, case["mutated_balance_residuals"][index], atol=1e-10)
        mutated_old = mutated
