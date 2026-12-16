"""Check the recorded WL experiment without requiring a Wolfram kernel."""

import json
import math
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np


RECORD_DIR = Path(__file__).resolve().parents[1] / "research" / "cln_reorthogonalization"
RESIDUALS = {
    "dissipation_orthogonality",
    "capacity_orthogonality",
    "field_circuit_storage",
    "collocated_port",
}
STAGES = list(range(5, 41, 5))


def read_record(name):
    return json.loads((RECORD_DIR / name).read_text(encoding="utf-8"))


def check_number(value, minimum=0):
    assert type(value) in (int, float)
    assert math.isfinite(value) and value >= minimum


def check_measurement(row, requested, tolerance):
    n = row["stages"]
    assert type(n) is int and 1 <= n <= requested
    for key in ("close_ritz_pairs_global", "local_ghost_count"):
        assert type(row[key]) is int and 0 <= row[key] < n
    if "failed_stage" in row:
        assert type(row["failed_stage"]) is int and 1 <= row["failed_stage"] <= n
        assert math.isfinite(row["pivot"]) and math.isfinite(row["resistance"])
        assert row["pivot"] <= 0 or row["resistance"] <= 0
        return
    check_number(row["min_element"])
    assert row["min_element"] > 0
    for key in ("max_relative_error", "max_relative_error_vs_fe"):
        check_number(row[key])
    assert row["residuals"].keys() == RESIDUALS
    for value in row["residuals"].values():
        check_number(value)
    assert row["certificate_passed"] is (max(row["residuals"].values()) <= tolerance)


def test_reorthogonalization_record_schema():
    result = read_record("results.json")
    assert result["schema_version"] == result["seed"] == 1
    assert result["audit_tolerance"] == 1e-8
    check_number(result["wolfram_kernel"], minimum=1)
    assert len(result["wolfram_release"]) == 2
    for key in ("wolframscript_version", "numpy_fixture_version"):
        assert isinstance(result[key], str) and result[key]
    check_number(result["scan_seconds"])
    assert result["symbolic"] == [{"stages": n, "passed": True} for n in (3, 4, 5)]
    seed = result["seed1"]
    slab = result["slab"]
    assert seed["dimension"] == 40 and seed["omega_log10_range"] == [-10, 0]
    assert seed["reorthogonalized_working_digits"] == 110
    check_number(seed["machine_reorthogonalized_fit_seconds"])
    machine_rows = seed["machine_reorthogonalized"]
    assert [row["requested_stages"] for row in machine_rows] == STAGES
    for row in machine_rows:
        check_measurement(row, row["requested_stages"], 1e-8)
    assert slab["element_order"] == 2 and slab["cells"] == 80
    assert slab["dimension"] == 160 and slab["omega_log10_range"] == [-4, 4]
    for case in (seed, slab):
        assert case["frequency_count"] == 200
        check_number(case["fe_max_relative_error"])
        assert case["routes"].keys() == case["fit_seconds"].keys() == {
            "physical", "lanczos", "reorthogonalized"
        }
        for route, rows in case["routes"].items():
            check_number(case["fit_seconds"][route])
            assert [row["requested_stages"] for row in rows] == STAGES
            for row in rows:
                requested = row["requested_stages"]
                if route == "physical":
                    check_measurement(row["candidate"], requested, 1e-8)
                    check_measurement(row["retained"], row["candidate"]["stages"], 1e-8)
                    assert row["retained"]["certificate_passed"] is True
                else:
                    check_measurement(row, requested, 1e-8)


def decimal_cholesky(matrix):
    factor = np.full(matrix.shape, Decimal(0), dtype=object)
    for i in range(len(matrix)):
        for j in range(i + 1):
            entry = matrix[i, j] - factor[i, :j] @ factor[j, :j]
            factor[i, j] = entry.sqrt() if i == j else entry / factor[j, j]
    return factor


def lower_solve(lower, rhs):
    solution = np.empty_like(rhs)
    for i in range(len(rhs)):
        solution[i] = (rhs[i] - lower[i, :i] @ solution[:i]) / lower[i, i]
    return solution


def krylov_projection(k, m, b):
    # Decimal scalars keep the 30-stage error above the precision floor on
    # platforms whose NumPy longdouble has the same precision as float64.
    lower = decimal_cholesky(k)
    start = lower_solve(lower, b)
    operator = lower_solve(lower, lower_solve(lower, m).T)
    operator = (operator + operator.T) / 2
    c0 = start @ start
    basis = np.empty_like(k)
    basis[:, 0] = start / c0.sqrt()
    for step in range(1, len(b)):
        retained = basis[:, :step]
        next_vector = operator @ retained[:, -1]
        for _ in range(2):
            next_vector -= retained @ (retained.T @ next_vector)
        basis[:, step] = next_vector / (next_vector @ next_vector).sqrt()

    projected = basis.T @ operator @ basis
    off_diagonal = np.diag(projected, 1)
    tridiagonal = np.diag(np.diag(projected)) + np.diag(off_diagonal, 1)
    tridiagonal += np.diag(off_diagonal, -1)
    # The complete basis gives an independent full-size port reference.
    assert np.max(np.abs(projected - tridiagonal)) < Decimal("1e-29")
    assert np.max(np.abs(basis.T @ basis - np.eye(len(b), dtype=int))) < Decimal("1e-38")
    return tridiagonal, c0


def cauer_transfer(tridiagonal, c0, frequency):
    factor = decimal_cholesky(tridiagonal)
    resistance = np.r_[c0, np.square(np.diag(factor, -1) / np.diag(factor)[:-1])]
    resistance = np.cumprod(resistance)
    capacitance = np.square(np.diag(factor)) / resistance
    real = np.full(frequency.shape, Decimal(0), dtype=object)
    imaginary = real.copy()
    for r, c in zip(resistance[::-1], capacitance[::-1]):
        series_imaginary = imaginary - 1 / (frequency * c)
        series_square = real**2 + series_imaginary**2
        admittance_real = 1 / r + real / series_square
        admittance_imaginary = -series_imaginary / series_square
        admittance_square = admittance_real**2 + admittance_imaginary**2
        real = admittance_real / admittance_square
        imaginary = -admittance_imaginary / admittance_square
    return real, imaginary


def test_seed1_reorthogonalized_30_stage_error():
    fixture = read_record("pencil_seed1.json")
    decimal_array = np.vectorize(Decimal.from_float, otypes=[object])
    with localcontext() as context:
        context.prec = 90
        k, m, b = (decimal_array(fixture[name]) for name in ("K", "M", "b"))
        jacobi, c0 = krylov_projection(k, m, b)
        frequency = decimal_array(np.logspace(-10, 0, 200))
        ref_real, ref_imaginary = cauer_transfer(jacobi, c0, frequency)
        real, imaginary = cauer_transfer(jacobi[:30, :30], c0, frequency)
        numerator = (real - ref_real)**2 + (imaginary - ref_imaginary)**2
        denominator = ref_real**2 + ref_imaginary**2
        error = float(np.max(numerator / denominator).sqrt())

    records = read_record("results.json")["seed1"]["routes"]["reorthogonalized"]
    measured = next(row for row in records if row["requested_stages"] == 30)
    assert measured["stages"] == 30
    np.testing.assert_allclose(error, measured["max_relative_error"], rtol=1e-3, atol=0)


def slab_pencil(cells):
    size = 2 * cells + 1
    k = np.zeros((size, size))
    m = np.zeros_like(k)
    # Integrate the quadratic nodal basis on the unit reference interval.
    points, weights = np.polynomial.legendre.leggauss(3)
    x, weights = (points + 1) / 2, weights / 2
    basis = np.array([(1 - x) * (1 - 2 * x), 4 * x * (1 - x), x * (2 * x - 1)])
    gradient = np.array([4 * x - 3, 4 - 8 * x, 4 * x - 1])
    local_k = (gradient * weights) @ gradient.T * cells
    local_m = (basis * weights) @ basis.T / cells
    for cell in range(cells):
        dofs = slice(2 * cell, 2 * cell + 3)
        k[dofs, dofs] += local_k
        m[dofs, dofs] += local_m
    b = np.zeros(size - 1)
    b[-1] = 1
    return k[1:, 1:], m[1:, 1:], b


def test_slab_fe_impedance_and_recorded_ordering():
    slab = read_record("results.json")["slab"]
    k, m, b = slab_pencil(slab["cells"])
    s = 1j * np.logspace(*slab["omega_log10_range"], slab["frequency_count"])
    analytic = np.sqrt(s) / np.tanh(np.sqrt(s))
    rhs = np.broadcast_to(b, (s.size, b.size))[..., None]
    fe = 1 / (np.linalg.solve(k + s[:, None, None] * m, rhs)[..., 0] @ b)
    error = np.max(np.abs(fe / analytic - 1))
    np.testing.assert_allclose(error, 1.6765e-3, rtol=1e-3, atol=0)
    np.testing.assert_allclose(error, slab["fe_max_relative_error"], rtol=1e-3, atol=0)

    routes = slab["routes"]
    assert all(row["certificate_passed"] for row in routes["reorthogonalized"])
    assert [row["certificate_passed"] for row in routes["lanczos"]] == [True] + [False] * 7


def test_physical_cln_retained_stages():
    from cln import physical_cln

    seed = read_record("pencil_seed1.json")
    pencils = (tuple(np.asarray(seed[key]) for key in ("K", "M", "b")), slab_pencil(80))
    results = read_record("results.json")
    for pencil, case, expected in zip(pencils, ("seed1", "slab"), (5, 4)):
        model = physical_cln(*pencil, nstages=40)
        assert model.R.size == expected
        assert results[case]["routes"]["physical"][-1]["retained"]["stages"] == expected
