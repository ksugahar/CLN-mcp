"""Recompute the points of the second full review.

Guards: ladder values at a pole of an inner branch, error ids and strict JSON
of the tools, export names, and the surface statements of the CLN knowledge.
Assumes: exact rational arithmetic as the reference; Mathematica is mocked.
"""
import json
import re
from fractions import Fraction as F
from types import SimpleNamespace

import numpy as np
import pytest

from cln import ladder_impedance, rc_ladder_impedance, rl_lti
from cln_mcp_server import diffusion_tools, server


def text(topic):
    return " ".join(server.cln_knowledge("basics", topic).split())


def test_inner_pole_does_not_hide_a_finite_ladder_impedance():
    # q = s - 1: Z = 2 + q(1+2q)/(1+3q+q^2) = 1 at q = -1, where q parallel 1 is open.
    R, L = {0: 2., 2: 1., 4: 1.}, {1: 1., 3: 1.}
    assert ladder_impedance(R, L, 0., s0=1.) == pytest.approx(1.)
    assert ladder_impedance(R, L, np.array([0., 1.]), s0=1.) == pytest.approx([1., 2.])
    assert rl_lti(R, L, s0=1.).response(0) == pytest.approx(1.)
    assert ladder_impedance({0: F(2), 2: F(1), 4: F(1)}, {1: F(1), 3: F(1)}, F(0), s0=F(1)) == 1


def test_inner_pole_does_not_hide_a_finite_rc_impedance():
    # At s = -1/2 the inner branch is open, so only R0 remains.
    assert rc_ladder_impedance([1., 1., 1.], [1., 1.], -.5) == pytest.approx(1.)
    assert rc_ladder_impedance([1., 1., 1.], [1., 1.], np.array([-.5, 0.])) == pytest.approx([1., 1.])


def test_a_pole_of_the_ladder_itself_is_still_reported():
    with pytest.raises(ZeroDivisionError):
        ladder_impedance({0: 2., 2: 1.}, {1: 1.}, -1.)
    with pytest.raises(ZeroDivisionError):
        rc_ladder_impedance([1.], [1.], -1., termination="capacitance")


@pytest.mark.parametrize("scale", [1e-150, 1., 1e150])
def test_long_ladders_neither_overflow_nor_lose_digits(scale):
    n = 40
    r, x = [F(i+1, 3) for i in range(n+1)], [F(2, i+1) for i in range(n)]
    exact = r[-1]
    for i in range(n-1, -1, -1):
        exact = r[i] + 1/(1/x[i] + 1/exact)
    R = {2*i: float(v)*scale for i, v in enumerate(r)}
    L = {2*i+1: float(v)*scale for i, v in enumerate(x)}
    assert ladder_impedance(R, L, 1.)/scale == pytest.approx(float(exact), rel=1e-13)


def test_mathematica_failures_have_the_announced_error_id(monkeypatch):
    monkeypatch.setattr(diffusion_tools.shutil, "which", lambda _: None)
    with pytest.raises(FileNotFoundError, match="^cln.backend_failed: "):
        server.cln_diffusion_derive("slab", 2)
    monkeypatch.setattr(diffusion_tools.shutil, "which", lambda _: "mocked")
    monkeypatch.setattr(diffusion_tools.subprocess, "run",
                        lambda *a, **k: SimpleNamespace(returncode=1, stdout="", stderr="no licence"))
    with pytest.raises(diffusion_tools.subprocess.CalledProcessError, match="(?s)^cln.backend_failed: .*no licence"):
        server.cln_diffusion_derive("slab", 2)


def test_tiles_reject_values_that_overflow():
    with pytest.raises(OverflowError, match="^cln.computation_failed: "):
        server.cln_tiles([1.5e308, 1.5e308], [1.5e308], s=1.)
    assert json.loads(server.cln_tiles([1., 1.], [1.], s=1.))["impedance"] == pytest.approx(1.5)


def test_export_name_does_not_shadow_a_function_it_calls():
    code = json.loads(server.cln_export_lti([1., 1.], [1.], kind="rl", name="ok"))["files"]["ok.m"]
    code = "\n".join(line for line in code.splitlines() if not line.startswith("%"))
    called = set(re.findall(r"\b([a-z]\w*)\(", code)) - {"ok"}
    assert {"ss", "pole", "isstable"} <= called
    for name in called | {"zeros", "SS"}:
        with pytest.raises(ValueError, match="generated MATLAB file calls"):
            server.cln_export_lti([1., 1.], [1.], kind="rl", name=name)


def test_surface_block_is_not_the_port_admittance():
    served = text("surface_enrichment")
    assert "S alone is not the port quantity" in served and "1/(1+s) + 1/(2+s)" in served
    assert "g = b_s - K_sb K_bb^-1 b_b" in served
    assert "b^T K^-1 b = b_b^T K_bb^-1 b_b + g^T S^-1 g" in served
    rng = np.random.default_rng(3)
    a = rng.normal(size=(5, 5)) + 1j*rng.normal(size=(5, 5))
    K, b = a + a.T + 12*np.eye(5), rng.normal(size=5)
    kbb, kbs, kss = K[:3, :3], K[:3, 3:], K[3:, 3:]
    g = b[3:] - kbs.T @ np.linalg.solve(kbb, b[:3])
    S = kss - kbs.T @ np.linalg.solve(kbb, kbs)
    parts = b[:3] @ np.linalg.solve(kbb, b[:3]) + g @ np.linalg.solve(S, g)
    assert parts == pytest.approx(b @ np.linalg.solve(K, b))


def test_fractional_integrals_are_only_approximated_by_an_rc_ladder():
    served = text("surface_enrichment")
    assert "can only approximate them over a finite band" in served
    assert "realisable as a finite RC ladder" not in served
    assert (1j**-1.5).real < 0
