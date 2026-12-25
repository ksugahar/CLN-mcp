"""Content contracts for the CLN knowledge base (migrated from radia-mcp).

The former test only checked that every area returned > 200 characters. These
tests pin the topic structure, a few load-bearing facts, the public boundary
and the SIBC terminology contract that came over from radia-mcp.
"""
import importlib
import re
from pathlib import Path
import pytest
from cln_mcp_server import server

DISPATCHED = {
    "input_ports": ("input_ports", "get_input_port_documentation"),
    "advanced": ("cln_advanced_knowledge", "get_cln_advanced_documentation"),
    "specialty": ("cln_specialty_knowledge", "get_cln_specialty_documentation"),
    "multiport": ("cln_multiport_knowledge", "get_cln_multiport_documentation"),
}


def _module(area):
    return importlib.import_module("cln_mcp_server.knowledge." + DISPATCHED[area][0])


@pytest.mark.parametrize("area", list(DISPATCHED))
def test_documented_topics_exist_and_vice_versa(area):
    mod = _module(area)
    doc = getattr(mod, DISPATCHED[area][1]).__doc__
    documented = set(re.findall(r'^\s+"?([a-z0-9_]+)"?\s+-\s', doc, re.M))
    if re.search(r'^\s+"?all"?(\s|$)', doc, re.M):
        documented.add("all")
    assert documented == set(mod._TOPICS), (area, documented ^ set(mod._TOPICS))
    for topic in mod._TOPICS:
        assert len(server.cln_knowledge(area, topic)) > 100, (area, topic)
    with pytest.raises(ValueError, match="Available:"):
        server.cln_knowledge(area, "no_such_topic")


def test_nonlinear_pod_metric_topic_matches_public_record():
    text = server.cln_knowledge("input_ports", "nonlinear_pod_inner_product")
    source = "research/energy_pod_nonlinear_inner_product"
    assert source in text
    assert "pod_passivity" in text

    # Match quantitative literals, excluding digits inside identifiers such as K0.
    quoted = re.findall(r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?(?![\w])", text)
    assert quoted == ["4.73e+03"]
    record = Path(__file__).resolve().parents[1] / source
    readme = (record / "README.md").read_text(encoding="utf-8")
    expected = re.search(r"balance residual of (\S+)\.", readme)
    assert expected is not None
    assert quoted == [expected.group(1)]


def test_hdiv_mmm_pod_scope_identifies_unmeasured_claims():
    text = server.cln_knowledge("input_ports", "hdiv_mmm_pod_scope")
    reasoning, measured = text.split("\nMeasured ESRF ECSW result\n")
    assert "reasoning, not measured" in reasoning.splitlines()[0]
    assert "nonlinear_pod_inner_product" in reasoning
    assert "pod_passivity" in reasoning

    source = "research/energy_pod_nonlinear_mmm/esrf_ecsw"
    assert source in measured
    assert "remain unmeasured" in measured
    number = r"(?<![\w.])\d+(?:,\d{3})*(?:\.\d+)?(?![\w])"
    actual = re.findall(number, measured)
    assert actual == [
        "1,686", "4", "5", "34", "43", "0.765", "0.819", "0.167",
        "0.765", "0.241", "0.819", "0.177", "15,395", "34", "39", "43",
        "48", "85", "97.5", "0.3", "1.1", "2.02", "0.187", "0.402", "8.8", "7.8", "5", "9.13",
    ]
    record = Path(__file__).resolve().parents[1] / source
    published = record.with_suffix(".md").read_text(encoding="utf-8")
    expected = set(re.findall(number, published))
    assert set(actual) - expected == set()


REMOVED_TOPICS = ("high_frequency_code", "nonlinear_code", "fp_cln_code",
                  "termination_code", "hiruma_code", "bem_fem_code")


@pytest.mark.parametrize("area", list(server._MODULES))
def test_no_reference_to_removed_topics(area):
    text = server.cln_knowledge(area).lower()
    for name in REMOVED_TOPICS:
        assert name not in text, (area, name)


@pytest.mark.parametrize("area", list(DISPATCHED))
def test_no_archive_file_index(area):
    """User decision 2026-10-03: the knowledge base does not index the lab archive."""
    assert "key_files" not in _module(area)._TOPICS
    with pytest.raises(ValueError, match="Available:"):
        server.cln_knowledge(area, "key_files")


@pytest.mark.parametrize("area, topic, needles", [
    ("advanced", "fp_cln", ["Two production drivers", "INDEPENDENT of", "Harmonic Balance"]),
    ("advanced", "citations", ["CEFC"]),
    ("specialty", "bem_fem_coupled", ["5-10x", "TSVD"]),
    ("specialty", "hiruma_method", ["Lanczos"]),
    ("multiport", "euclid_tiles", ["16/22", "Foster"]),
    ("multiport", "multi_expansion_theory", ["s_0"]),
    ("input_ports", "lanczos_passivity", ["congruence", "energy inner product", "Implicit versus explicit"]),
    ("input_ports", "truncation_sign", ["alternates in sign", "real positive s"]),
    ("input_ports", "shifted_energy", ["flux port", "1/L_-1", "s0=0"]),
    ("input_ports", "moment_fields", ["Krylov", "ISBN 978-0-19-965541-0"]),
])
def test_load_bearing_facts(area, topic, needles):
    text = server.cln_knowledge(area, topic)
    for needle in needles:
        assert needle in text, (area, topic, needle)


@pytest.mark.parametrize("area", list(server._MODULES))
def test_public_boundary_no_commercial_tools(area):
    text = server.cln_knowledge(area)
    for name in ("COMSOL", "JMAG", "FEMM"):
        assert name.lower() not in text.lower(), (area, name)


# --- migrated from radia-mcp tests/test_cln_sibc_orthogonal_terminology.py and the
# --- terminology part of test_cln_sibc_evrs_esim_knowledge.py (the EVRS/ESIM production
# --- contract itself stayed in Radia's ESIM topic, so it must NOT appear here).
from cln_mcp_server.knowledge.cln_sibc_orthogonal import get_cln_sibc_orthogonal_section


def test_current_basis_terminology_precedes_historical_sections():
    for name in ("overview", "all"):
        text = get_cln_sibc_orthogonal_section(name)
        assert text.startswith("## Current terminology")
        assert text.count("## Current terminology") == 1
        assert "**Modal-bulk SIBC**" in text
        assert "**CLN + SIBC**" in text
        assert "surface_enrichment" in text


def test_evrs_esim_contract_not_in_cln_sibc():
    assert "evrs_esim" not in get_cln_sibc_orthogonal_section("list")
    assert "Production HCurl EVRS" not in get_cln_sibc_orthogonal_section("all")


def test_surface_topic_identifies_its_basis_without_retired_aliases():
    """Guards: neutral method naming. Assumes: CLN bulk differs from modal bulk."""
    text = server.cln_knowledge("basics", "surface_enrichment")
    assert text.startswith("\n# Surface enrichment:")
    assert "bulk CLN Krylov modes" in text
    with pytest.raises(ValueError, match="Unknown topic"):
        server.cln_knowledge("basics", "mixed_galerkin")


def test_truncation_sign_toy_numbers_match_recomputation():
    """Guards: the toy bracket numbers quoted in truncation_sign are recomputed."""
    R = [1.0, 3.0, 5.0, 7.0, 9.0, 11.0]
    L = [0.5, 0.3, 0.2, 0.15, 0.1]

    def ladder(s, n):
        z = None
        for i in reversed(range(n)):
            if i % 2 == 0:
                z = R[i // 2] if z is None else R[i // 2] + z
            else:
                y = 1.0 / (s * L[i // 2])
                z = 1.0 / (y if z is None else y + 1.0 / z)
        return z

    full = ladder(2.0, 11)
    errors = [ladder(2.0, n) - full for n in range(1, 6)]
    expected = [-0.78, 0.22, -0.030, 0.0029, -2.0e-4]
    for got, quoted in zip(errors, expected):
        assert abs(got - quoted) <= 0.02 * abs(quoted), (got, quoted)
        assert (got > 0) == (quoted > 0), (got, quoted)
    text = server.cln_knowledge("input_ports", "truncation_sign")
    assert "-0.78, +0.22, -0.030, +0.0029, -2.0e-4" in text
    assert "R=[1,3,5,7,9,11], L=[0.5,0.3,0.2,0.15,0.1]" in text


def _reduced_transfer(k, m, b, v, w, s):
    """Petrov-Galerkin transfer: trial v, test w, rhs w^T b, output b^T v x_r."""
    import numpy as np
    return (v.T @ b) @ np.linalg.solve(w.T @ (k + s * m) @ v, w.T @ b)


def test_pod_passivity_galerkin_keeps_and_petrov_galerkin_loses():
    """Guards: pod_passivity claims (Galerkin congruence passive, Petrov-Galerkin not).
    Assumes: random SPD pencil, collocated port, sampled j*omega band."""
    import numpy as np
    rng = np.random.default_rng(0)
    n = 20
    a = rng.standard_normal((n, n))
    k = a @ a.T + 0.1 * np.eye(n)
    c = rng.standard_normal((n, n))
    m = c @ c.T + 0.1 * np.eye(n)
    b = rng.standard_normal(n)
    snaps = np.column_stack([np.linalg.solve(k + s * m, b) for s in (0.0, 0.3, 1.0, 3.0, 10.0)])
    chol = np.linalg.cholesky(m)
    q, _ = np.linalg.qr(chol.T @ snaps)
    v = np.linalg.solve(chol.T, q)
    omegas = np.logspace(-3, 3, 400)
    kr, mr = v.T @ k @ v, v.T @ m @ v
    assert np.allclose(kr, kr.T, rtol=0, atol=1e-10 * np.abs(kr).max())
    assert np.linalg.eigvalsh(0.5 * (kr + kr.T)).min() > 0
    assert np.linalg.eigvalsh(0.5 * (mr + mr.T)).min() > 0
    galerkin = min(_reduced_transfer(k, m, b, v, v, 1j * x).real for x in omegas)
    assert galerkin >= 0, galerkin

    # Constructed Petrov-Galerkin counterexample: Z_r(s) = -1/(1+s).
    eye = np.eye(2)
    b2 = np.array([1.0, -1.0])
    v2 = np.array([[1.0], [0.0]])
    w2 = np.array([[1.0], [2.0]])
    for x in (0.0, 0.5, 2.0, 50.0):
        zr = _reduced_transfer(eye, eye, b2, v2, w2, 1j * x)
        assert abs(zr - (-1.0 / (1.0 + 1j * x))) < 1e-14, (x, zr)
        assert zr.real < 0, (x, zr)
        assert _reduced_transfer(eye, eye, b2, v2, v2, 1j * x).real > 0
    text = server.cln_knowledge("input_ports", "pod_passivity")
    assert "Z_r(s) = -1/(1+s)" in text and "W^T b" in text


def _monic_lanczos(apply_a, apply_at, v0, w0, steps):
    """Two-sided monic Lanczos; returns (alpha, beta) with beta_j = w_j^T v_j / w_{j-1}^T v_{j-1}."""
    import numpy as np
    v_prev = w_prev = None
    v, w = v0.copy(), w0.copy()
    alphas, betas = [], []
    d_prev = None
    for _ in range(steps):
        d = w @ v
        alphas.append((w @ apply_a(v)) / d)
        beta = None if d_prev is None else d / d_prev
        if beta is not None:
            betas.append(beta)
        vn = apply_a(v) - alphas[-1] * v - (0 if beta is None else beta * v_prev)
        wn = apply_at(w) - alphas[-1] * w - (0 if beta is None else beta * w_prev)
        v_prev, w_prev, v, w, d_prev = v, w, vn, wn, d
    return np.array(alphas), np.array(betas)


def test_two_sided_lanczos_is_energy_inner_product_only_with_k_left_start():
    """Guards: lanczos_passivity claim that two-sided Lanczos on K^-1 M equals the
    K-inner-product recursion iff the left start is K v0. Assumes: SPD K, M."""
    import numpy as np
    rng = np.random.default_rng(1)
    n = 12
    a = rng.standard_normal((n, n))
    k = a @ a.T + n * np.eye(n)
    c = rng.standard_normal((n, n))
    m = c @ c.T + 0.5 * np.eye(n)
    b = rng.standard_normal(n)
    v0 = np.linalg.solve(k, b)
    apply_a = lambda x: np.linalg.solve(k, m @ x)
    apply_at = lambda x: m @ np.linalg.solve(k, x)
    steps = 4
    # One-sided recursion in the K inner product: w = K v by construction.
    ref_a, ref_b = [], []
    v_prev, v, d_prev = None, v0.copy(), None
    for _ in range(steps):
        d = v @ k @ v
        ref_a.append((v @ m @ v) / d)
        beta = None if d_prev is None else d / d_prev
        if beta is not None:
            ref_b.append(beta)
        vn = apply_a(v) - ref_a[-1] * v - (0 if beta is None else beta * v_prev)
        v_prev, v, d_prev = v, vn, d
    ref_a, ref_b = np.array(ref_a), np.array(ref_b)
    two_a, two_b = _monic_lanczos(apply_a, apply_at, v0, k @ v0, steps)
    assert np.allclose(two_a, ref_a, rtol=1e-9), (two_a, ref_a)
    assert np.allclose(two_b, ref_b, rtol=1e-9), (two_b, ref_b)
    assert (ref_b > 0).all(), ref_b
    eu_a, _ = _monic_lanczos(apply_a, apply_at, v0, v0.copy(), steps)
    assert np.max(np.abs(eu_a - ref_a) / np.abs(ref_a)) > 1e-3, (eu_a, ref_a)
    text = server.cln_knowledge("input_ports", "lanczos_passivity")
    assert "w_0 = K v_0" in text and "ghost" in text


def test_round_off_breaks_two_sided_relation_and_one_sided_keeps_signs_not_orthogonality():
    """Two-sided drift and one-sided positive coefficients despite ghost stages."""
    import math
    import numpy as np

    n, steps = 40, 35
    # K is diagonal SPD and M is a positive diagonal plus z z^T.
    # Dyadic inputs and explicit reductions avoid QR, solves and BLAS reductions.
    k = np.array([2.0 ** (26 * i // (n - 1)) for i in range(n)], dtype=np.float64)
    m = np.array([2.0 ** (i // 2) for i in range(n)], dtype=np.float64)
    z = np.array([((7 * i + 1) % 29 - 14) / 16 for i in range(n)], dtype=np.float64)
    b = np.array([((i + 3) % 29 - 14) / 16 for i in range(n)], dtype=np.float64)

    def dot(x, y):
        return math.fsum(float(a) * float(b) for a, b in zip(x, y))

    def norm(x):
        return math.sqrt(dot(x, x))

    def apply_m(x):
        return m * x + dot(z, x) * z

    def apply_a(x):
        return apply_m(x) / k

    def apply_at(x):
        return apply_m(x / k)

    # Two-sided, left start K v0, normalised each step (w stays parallel to K v in exact arithmetic).
    v = b / k
    w = k * v
    v_prev = w_prev = d_prev = None
    drift = []
    for _ in range(steps):
        kv = k * v
        drift.append(1.0 - abs(dot(w, kv)) / (norm(w) * norm(kv)))
        d = dot(w, v)
        alpha = (dot(w, apply_a(v))) / d
        beta = None if d_prev is None else d / d_prev
        vn = apply_a(v) - alpha * v - (0 if beta is None else beta * v_prev)
        wn = apply_at(w) - alpha * w - (0 if beta is None else beta * w_prev)
        sv, sw = norm(vn), norm(wn)
        v_prev, w_prev, v, w, d_prev = v / sv, w / sw, vn / sv, wn / sw, d / (sv * sw)
    assert max(drift[:4]) < 1e-13, drift[:4]
    assert max(drift) > 1e-9, max(drift)

    # One-sided recursion in the K inner product.
    u = b / k
    u_prev = d_prev = None
    basis, coeffs = [], []
    for _ in range(steps):
        d = dot(u, k * u)
        basis.append(u / np.sqrt(d))
        alpha = (dot(u, apply_m(u))) / d
        beta = None if d_prev is None else d / d_prev
        coeffs.append(alpha)
        if beta is not None:
            coeffs.append(beta)
        un = apply_a(u) - alpha * u - (0 if beta is None else beta * u_prev)
        su = norm(un)
        u_prev, u, d_prev = u / su, un / su, d / su ** 2
    assert min(coeffs) > 0, min(coeffs)
    loss = max(abs(dot(left, k * right) - (i == j))
               for i, left in enumerate(basis) for j, right in enumerate(basis))
    assert loss > 0.5, loss


def test_reorthogonalization_restores_ladder_accuracy():
    """Guards: lanczos_passivity measured numbers (no reorthogonalization stalls,
    full K-reorthogonalization converges, signs positive in both).
    Assumes: seed 1, SPD pencil condition 1e8, n=40, 30 stages, omega 1e-10..1."""
    import numpy as np
    rng = np.random.default_rng(1)
    n, steps = 40, 30
    spectrum = np.diag(np.logspace(0, 8, n))
    q1, _ = np.linalg.qr(rng.standard_normal((n, n)))
    q2, _ = np.linalg.qr(rng.standard_normal((n, n)))
    k = q1 @ spectrum @ q1.T
    k = 0.5 * (k + k.T)
    m = q2 @ spectrum @ q2.T
    m = 0.5 * (m + m.T)
    b = rng.standard_normal(n)
    ss = 1j * np.logspace(-10, 0, 200)
    full = np.array([b @ np.linalg.solve(k + s * m, b) for s in ss])

    def ladder_error(reorthogonalize):
        x = np.linalg.solve(k, b)
        c0 = x @ k @ x
        q, q_prev, beta = x / np.sqrt(c0), np.zeros(n), 0.0
        basis, alphas, betas = [], [], []
        for _ in range(steps):
            basis.append(q)
            w = np.linalg.solve(k, m @ q) - beta * q_prev
            alpha = q @ k @ w
            w = w - alpha * q
            if reorthogonalize:
                for p in basis:
                    w = w - (p @ k @ w) * p
            beta = np.sqrt(w @ k @ w)
            alphas.append(alpha)
            betas.append(beta)
            q_prev, q = q, w / beta
        t = np.diag(alphas) + np.diag(betas[:-1], 1) + np.diag(betas[:-1], -1)
        e1 = np.eye(steps)[:, 0]
        z = np.array([c0 * np.linalg.solve(np.eye(steps) + s * t, e1)[0] for s in ss])
        assert min(alphas) > 0 and min(betas) > 0
        return np.max(np.abs(z - full) / np.abs(full))

    plain, reorth = ladder_error(False), ladder_error(True)
    assert plain > 0.5, plain
    assert reorth < 1e-5, reorth
    text = server.cln_knowledge("input_ports", "lanczos_passivity")
    assert "2.7e-7" in text and "0.84" in text


def test_lanczos_shift_topic():
    topic = server.cln_knowledge("basics", "lanczos_shift")
    for phrase in ("ordinary transposes", "real and imaginary", "ql = sl - s0 l",
                   "spatially proportional", "docs/30_lanczos_shift.ipynb"):
        assert phrase in topic.lower()
    assert topic in server.cln_knowledge("basics", "all")


def test_analytic_mode_ladder_contracts():
    from test_cln_mode_ladders import test_fe_records, test_mcp_topic, test_mode_records, test_mutations

    test_mode_records()
    test_mutations()
    test_fe_records()
    test_mcp_topic()


def test_first_stage_contract():
    from test_cln_first_stage import (
        test_billet_geometry_and_independent_solution, test_cooling_outside_the_body, test_programs_agree, test_radiation_matches_control_volumes,
        test_reduced_billet, test_relation_to_the_cln, test_topic, test_wrong_choices_are_visible)

    test_programs_agree()
    test_wrong_choices_are_visible()
    test_cooling_outside_the_body()
    test_radiation_matches_control_volumes()
    test_billet_geometry_and_independent_solution()
    test_relation_to_the_cln()
    test_reduced_billet()
    test_topic()


def test_wire_bundle_contract():
    from test_cln_wire_bundle import (
        test_bundle_matches_surface_solution, test_elements_and_impedance,
        test_energy_is_positive_with_a_return, test_paper_corrections, test_topic)

    test_elements_and_impedance()
    test_bundle_matches_surface_solution()
    test_energy_is_positive_with_a_return()
    test_paper_corrections()
    test_topic()


def test_sphere_field_contract():
    import importlib.util
    import json
    from pathlib import Path

    import numpy as np
    import pytest
    from scipy.linalg import expm

    from cln_mcp_server import server

    assert "32_sphere_in_uniform_field.ipynb" in str(
        server.cln_knowledge("basics", "sphere_field")
    )
    folder = Path(__file__).resolve().parents[1] / "research/cln_sphere_field"
    spec = importlib.util.spec_from_file_location("sphere_field", folder / "sphere_field.py")
    sphere = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sphere)
    python, wolfram = [
        json.loads((folder / name).read_text(encoding="utf-8"))
        for name in ("python.json", "mathematica.json")
    ]

    # Floating-point roundoff accumulates over the finest integration grids.
    assert python["frequency"].keys() == wolfram["frequency"].keys()
    for key, row in wolfram["frequency"].items():
        np.testing.assert_allclose(python["frequency"][key], row, rtol=1e-9, atol=2e-15)
        material, omega, stages = map(int, key.split("/"))
        u = 1j * omega
        actual = sphere.frequency(u, material, stages) if stages else sphere.exact(u, material)
        np.testing.assert_allclose(actual, np.array(row) @ [1, 1j], rtol=1e-9, atol=2e-15)
    for key in ("roots", "step", "thin_skin", "jump", "period_initial", "integrator_errors", "step_truncation", "periodic_corners"):
        np.testing.assert_allclose(python[key], wolfram[key], rtol=1e-9, atol=2e-15)
    # Regenerate the records, so that a later change of either routine is seen.
    live = sphere.time_record()
    for key, value in live.items():
        if key != "period_energy":
            np.testing.assert_allclose(value, wolfram[key], rtol=1e-9, atol=2e-15)
    np.testing.assert_allclose(sphere.thin_skin(), wolfram["thin_skin"], rtol=1e-9)
    # Below unit permeability the slowest root lies under pi.
    assert sphere.step_reference([.03], .5)[0][0] == pytest.approx(2.9646350077681163)
    work, loss, residual = live["period_energy"]
    np.testing.assert_allclose([work, loss], wolfram["period_energy"][:2], rtol=1e-9)
    assert abs(work - loss) < 1e-24
    assert max(residual, wolfram["period_energy"][2]) < 1e-24
    errors = np.array(python["integrator_errors"])
    np.testing.assert_allclose(np.log2(errors[-2, 1:] / errors[-1, 1:]), [1, 2], atol=.08)
    _, step = sphere.step_reference([.03, .1, .2], 12)
    np.testing.assert_allclose(step[:, 1], [.000977684725706, .108459290407, .194551845639], atol=5e-13)
    z = np.sqrt(60j)
    assert sphere.exact(60j, 1)[2] == pytest.approx(z / np.sinh(z))
    np.testing.assert_allclose(sphere.exact(0, 12), np.array([36, 11, 3]) / 14)

    c, k, d, centre = sphere.system(5, 12)
    expected = np.array(wolfram["frequency"]["12/60/5"]) @ [1, 1j]
    for capacity, drive, weights in (
        (c - 1 / 12, d, centre),
        (c, d * (2 / 3), centre),
        (c, d, centre * [1, -1, 1, 1, 1]),
    ):
        x = np.linalg.solve(60j * capacity + k, 60j * drive)
        with pytest.raises(AssertionError):
            np.testing.assert_allclose([12*x[0], (12*x[0]-1)/2, weights @ x], expected)

    # Composite exponential stepping must agree with the unsplit ramp.
    # Smearing the corner over a single step with its average slope changes it.
    matrix = np.zeros((6, 6))
    matrix[:5, :5] = -np.linalg.solve(c, k)
    matrix[:5, 5] = np.linalg.solve(c, d)
    initial = np.r_[wolfram["period_initial"], 1.]
    flat = matrix.copy()
    flat[:5, 5] = 0
    h = .02 / (.01**2 * (4e-7 * np.pi) * 12 * 1e7) / 4
    matrix[:5, 5] /= h
    reference = expm(h * flat) @ expm(h * matrix) @ initial
    fine = np.linalg.matrix_power(expm(h * flat / 8), 8)
    fine = fine @ np.linalg.matrix_power(expm(h * matrix / 8), 8)
    np.testing.assert_allclose(fine @ initial, reference, atol=2e-14, rtol=0)
    midpoint = (flat + matrix) / 2
    displaced = expm(.9*h*flat) @ expm(.2*h*midpoint) @ expm(.9*h*matrix)
    with pytest.raises(AssertionError):
        np.testing.assert_allclose(displaced @ initial, reference, atol=2e-14, rtol=0)

    # The loss also follows from the exact dipole moment, without the circuit.
    period = 4 * h
    k = np.arange(1, 2001)
    omega = 2 * np.pi * k / period
    slopes = np.array([1, 0, -2, 1]) / h
    changes = slopes - np.roll(slopes, 1)
    drive = -(np.exp(-2j * np.pi * np.outer(k, np.arange(4) / 4)) @ changes) / (period * omega**2)
    dipole = np.array([sphere.exact(1j * w, 12)[1] for w in omega])
    moment_loss = -2 * period * np.sum(omega * dipole.imag * abs(drive)**2)
    moment_loss *= 4 * np.pi * .01**3 * (4e-7 * np.pi)
    # A Fourier series, extrapolated in its cutoff, checks the periodic reference.
    response = np.array([sphere.exact(1j * w, 12)[[0, 2]] for w in omega])
    phases = np.exp(2j * np.pi * np.outer(np.arange(4) / 4, k))
    partial = [.25 * np.array([36, 3]) / 14 + 2 * np.real(
        phases[:, :n] @ (drive[:n, None] * response[:n])) for n in (500, 2000)]
    fourier = partial[1] + (partial[1] - partial[0]) / 7
    np.testing.assert_allclose(live["periodic_corners"][0][:4], fourier, atol=3e-6, rtol=0)
    assert loss == pytest.approx(moment_loss, rel=1e-6)
    assert loss * 3 / 2 != pytest.approx(moment_loss, rel=1e-6)


def test_snapshot_order_contract():
    """Guards: energy product, snapshot equation and phase, scaling and order, ladder numbers.
    Assumes: a linear pencil; the Mathematica record is rerun locally."""
    import importlib.util
    import json
    from fractions import Fraction
    from pathlib import Path

    import numpy as np

    from cln_mcp_server import server

    topic = server.cln_knowledge("basics", "snapshot_order")
    assert "never equal" in topic and "min(g, 2r+1)" in topic and "research/cln_snapshot_order/README.md" in topic
    assert topic in server.cln_knowledge("basics", "all")
    folder = Path(__file__).resolve().parents[1] / "research/cln_snapshot_order"
    spec = importlib.util.spec_from_file_location("snapshot_order", folder / "snapshot_order.py")
    program = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(program)
    actual = json.loads(json.dumps(program.record()))
    stored, wolfram = [json.loads((folder / name).read_text(encoding="utf-8"))
                       for name in ("python.json", "mathematica.json")]

    def same(a, b, key):
        np.testing.assert_allclose(np.array(a, float), np.array(b, float), rtol=1e-12, atol=1e-60, err_msg=key)

    assert actual["ladder_euclid"] == actual["ladder_lanczos"] == wolfram["ladder_hankel"] == stored["ladder_euclid"]
    for reference in (stored, wolfram):
        for key in ("derivatives_in_order", "derivatives_reversed", "mutation_plain_inner_product"):
            same(actual[key], reference[key], key)
        for key in ("mode", "space"):
            same(actual["derivatives_svd"][key], reference["derivatives_svd"][key], key)
        assert reference["band"].keys() == actual["band"].keys()
        for top, row in reference["band"].items():
            for key, value in row.items():
                same(actual["band"][top][key], value, f"{top} {key}")

    # Derivatives in order are exact; near-DC solutions converge with omega^2.
    assert max(map(float, actual["derivatives_in_order"])) < 1e-60
    low, high = [np.array(actual["band"][top]["svd_mode"], float) for top in ("1e-3", "1e-2")]
    np.testing.assert_allclose(high / low, 100, rtol=1e-4)
    np.testing.assert_allclose(low[0], float(actual["band"]["1e-3"]["first_mode_prediction"]), rtol=1e-5)
    assert all(row["lost_energy_minus_tail"] < 1e-50 for row in actual["band"].values())
    # The angles are blind to the sign of the imaginary part; the equation is not.
    assert all(row["snapshot_residual"] < 1e-60 for row in actual["band"].values())
    # Physical anchors of the slab: linear source field, tau = L^2/3, continuum values of c2 and c3.
    vectors, tau = program.exact_vectors(1)
    assert [float(v) for v in vectors[0]] == [j / 8 for j in range(1, 9)] and float(tau) == 1 / 3
    numbers = [float(Fraction(v)) for v in actual["ladder_euclid"][:3]]
    np.testing.assert_allclose(numbers, [1, 1 / 5, 3 / 35], atol=0.01)
    # Greedy vectors and spaces of complete pairs also converge with omega^2; a member of a pair does not.
    for key, part in (("greedy_mode", slice(1, None)), ("equal_length_space", [1, 3])):
        low, high = [np.array(actual["band"][top][key], float)[part] for top in ("1e-3", "1e-2")]
        np.testing.assert_allclose(high / low, 100, rtol=1e-3, err_msg=key)
    # One frequency gives three independent snapshots, so only three modes converge.
    space = program.Space()
    columns = space.band("1e-3")
    few = np.array(program.mode_sines(program.svd([columns[0], *columns[-2:]])[0], space.cln), float)
    assert max(few[:3]) < 1e-6 < 1e-3 < few[3]
    # These other arrangements must stay away from the CLN vectors.
    assert float(actual["mutation_plain_inner_product"][1]) > 0.5
    assert float(actual["band"]["1e-3"]["equal_length_mode"][0]) > 0.1
    assert float(actual["derivatives_reversed"][0]) > 0.1
    assert float(actual["derivatives_svd"]["mode"][0]) > 0.1
