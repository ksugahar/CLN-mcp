"""Recompute the formulas printed in the knowledge base.

Guards: ladder elements, circuit topology, signs and units in the served text.
Assumes: mpmath Bessel functions and small dense matrices as the references.
Formulas are read from the text, so a changed formula changes the calculation.
"""
import re
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

from cln_mcp_server import server

SIGMA, MU, SIZE = 5.8e7, 4e-7 * np.pi, 1e-3
ROOT = Path(__file__).resolve().parents[1]


def printed(area, topic, pattern):
    """Return the one right-hand side that the text gives for a formula."""
    found = set(re.findall(pattern, server.cln_knowledge(area, topic)))
    assert len(found) == 1, (area, topic, pattern, found)
    return found.pop()


def value(formula, **names):
    """Evaluate a printed formula with implied products."""
    for old, new in (("π", " pi "), ("·", "*"), ("²", "**2"), ("μ_0", " mu "), ("σ", " sigma ")):
        formula = formula.replace(old, new)
    formula = re.sub(r"(\d)\s*([a-zA-Z(])", r"\1*\2", formula)
    formula = re.sub(r"([a-zA-Z)])\s+(?=[a-zA-Z(\d])", r"\1*", formula.strip())
    return eval(formula, {"__builtins__": {}}, {"pi": np.pi, "sigma": SIGMA, "mu": MU, **names})


def ladder(s, resistances, inductances):
    """Series resistors and shunt inductors, ending on an inductor."""
    z = 0
    for r, l in zip(reversed(resistances), reversed(inductances)):
        z = r + (1 / (1 / (s * l) + 1 / z) if z else s * l)
    return complex(z)


FREQUENCIES = [0.0, 1e2, 1e4, 1e5]


@pytest.mark.parametrize("frequency", FREQUENCIES[1:])
def test_round_wire_elements(frequency):
    resistance = printed("3d", "overview", r"R_theory\[n\] = (.+)")
    inductance = printed("3d", "overview", r"L_theory\[n\] = (.+)")
    names = {"r": SIZE, "h": 0.01}
    s = 2j * np.pi * frequency
    got = ladder(s, [value(resistance, n=n, **names) for n in range(30)],
                 [value(inductance, n=n, **names) for n in range(30)])
    k = mp.sqrt(s * MU * SIGMA)
    exact = complex(k * mp.besseli(0, k * SIZE) / (2 * mp.pi * SIZE * SIGMA * mp.besseli(1, k * SIZE)))
    # With unit axial field the elements belong to the length h in the denominator.
    assert got * 0.01 == pytest.approx(exact, rel=1e-10)


@pytest.mark.parametrize("topic", ["termination_theory", "nagamine_error_theory"])
@pytest.mark.parametrize("frequency", FREQUENCIES[1:])
def test_sheet_elements(topic, frequency):
    resistance = printed("specialty", topic, r"R_\{2n\} = (\(4n\+1\)[^,\n]*?\))(?= and|,)")
    inductance = printed("specialty", topic, r"L_\{2n\+1\} = (mu d ?/ ?\(4.*?\)\))")
    s = 2j * np.pi * frequency
    got = ladder(s, [value(resistance, n=n, d=SIZE) for n in range(30)],
                 [value(inductance, n=n, d=SIZE) for n in range(30)])
    z = np.sqrt(s * SIGMA * MU) * SIZE / 2
    assert "Z(s) = z coth(z) / (sigma d)" in server.cln_knowledge("specialty", "termination_theory")
    assert got == pytest.approx(z / np.tanh(z) / (SIGMA * SIZE), rel=1e-10)


@pytest.mark.parametrize("area, topic, admittance", [
    ("basics", "recursion", False), ("3d", "formulas", True),
    ("specialty", "termination_theory", False), ("specialty", "hiruma_method", True)])
def test_continued_fraction_has_shunt_inductors(area, topic, admittance):
    """The whole printed right-hand side reproduces a two-stage circuit."""
    fraction = printed(area, topic, r"= ([^=\n]*R_0 \+ 1/\(1/[^=\n]*\.\.\.\)+)").replace(" + ...", "")
    for number in ("0.5", "0.2"):
        fraction = re.sub(r"s·?\s?L_\d", "s*" + number, fraction, count=1)
    fraction = re.sub(r"R_[12]", "3.0", fraction).replace("R_0", "2.0")
    got = eval(fraction, {"__builtins__": {}}, {"s": 3j})
    exact = ladder(3j, [2.0, 3.0], [0.5, 0.2])
    assert got == pytest.approx(1 / exact if admittance else exact, rel=1e-14)


def pencil(size=6):
    rng = np.random.default_rng(3)
    a, b = rng.normal(size=(2, size, size))
    return a @ a.T + size * np.eye(size), b @ b.T + size * np.eye(size), rng.normal(size=size)


def test_matrix_recursion():
    """Run the printed statements and compare the ladder with a direct solve."""
    text = server.cln_knowledge("specialty", "hiruma_method")
    block = re.search(r"   e = G\^\{-1\} b,  h = 0\n.*?L_\{2n\+1\}\n\n", text, re.S).group(0)
    lines = [line.strip() for line in block.splitlines()[2:] if line.strip()]
    swaps = (("R_{2n}", "R"), ("L_{2n+1}", "L"), ("G^{-1} C h", "inv(G) @ C @ h"),
             ("e^T G e", "e @ G @ e"), ("h^T C h", "h @ C @ h"), ("R e", "R * e"))
    for old, new in swaps:
        lines = [line.replace(old, new) for line in lines]
    G, C, b = pencil()
    state = {"G": G, "C": C, "inv": np.linalg.inv, "e": np.linalg.solve(G, b), "h": 0 * b}
    elements = []
    for _ in range(len(b)):
        for line in lines:
            exec(line, {"__builtins__": {}}, state)
        elements.append((state["R"], state["L"]))
    for s in (0.3, 2j, 5 + 7j):
        exact = b @ np.linalg.solve(G + s * C, b)
        assert 1 / ladder(s, *zip(*elements)) == pytest.approx(exact, rel=1e-9)


def test_impedance_and_susceptibility_functions():
    """Evaluate both printed generating functions and their printed relations."""
    text = server.cln_knowledge("3d", "formulas")
    K, M, b = pencil()
    names = {"K": K, "M": M, "b": b, "u": np.linalg.solve(M, b), "I": np.eye(len(b)),
             "s": 0.7 + 2j, "inv": np.linalg.inv}

    def matrix(pattern):
        formula = re.search(pattern, text).group(1)
        for old, new in (("ᵀMu", " @ M @ u"), ("s·K⁻¹M", "s * (inv(K) @ M)"), ("·(", " @ inv("),
                         (")⁻¹·", ") @ "), ("ᵀ @", " @"), ("ᵀ·", " @ "), ("sM", "s * M"),
                         ("·", " * ")):
            formula = formula.replace(old, new)
        return eval(formula, {"__builtins__": {}}, names)

    names["f_H"] = matrix(r"f_H\(s\) = (bᵀ\S.*)")
    names["f_K"] = matrix(r"f_K\(s\) = (uᵀ·M\S.*⁻¹·u)")
    assert names["f_K"] == pytest.approx(
        matrix(r"f_K\(s\) = (uᵀMu .*f_H)\(s\)"), rel=1e-12)
    # Mode by mode the scalar relation has the same sign.
    sign = {"-": -1, "": 1}[re.search(r"g\(s\) = (-?)\s?s · f\(s\) \+ Σ_k g_k²", text).group(1)]
    s, tau, g2 = names["s"], np.array([0.4, 0.1]), np.array([2.0, 3.0])
    f = np.sum(g2 * tau / (1 + s * tau))
    assert np.sum(g2 / (1 + s * tau)) == pytest.approx(sign * s * f + g2.sum(), rel=1e-12)


def test_dipole_coupling_sign_and_size():
    """Compare the printed couplings with the field of the induced dipole."""
    text = server.cln_knowledge("bem", "3d")
    overview = server.cln_knowledge("bem", "overview")
    volume, distance, applied = 1e-8, 0.015, np.array([0, 1.0, 0])

    def number(pattern, source=overview):
        formula = re.search(pattern, source).group(1).replace("|r_i - r_j|", "D")
        return value(formula.replace("D_ij", "D").replace("^", "**"), D=distance)

    def field(e):   # moment is -V B0 / mu0
        e, moment = np.array(e, float), -volume * applied / MU
        return (MU / (4 * np.pi * distance**3) * (3 * (moment @ e) * e - moment))[1] / volume

    beside, in_line = field((1, 0, 0)), field((0, 1, 0))
    assert number(r"3D coupling:\s+G_ij = (.+)") == pytest.approx(beside, rel=1e-12)
    assert number(r"G_ij = (1 / \(4 pi \|r_i - r_j\|\^3\))", text) == pytest.approx(beside, rel=1e-12)
    assert number(r"and is (\S+\(4 pi D_ij\^3\)) in 3D") == pytest.approx(in_line, rel=1e-12)
    # 2D: outside a cylinder that excludes the flux, B_y = B0 (1 +- a^2/r^2).
    assert number(r"2D coupling:\s+G_ij = (.+)") == pytest.approx(1 / distance**2, rel=1e-12)
    assert number(r"changes sign in 2D \((\S+)\)") == pytest.approx(-1 / distance**2, rel=1e-12)
    size = float(re.search(r"V / \(4 pi D\^3\) = (\S+)", text).group(1))
    assert size == pytest.approx(volume * beside, rel=0.02)


def test_flux_excluding_sphere_polarizability():
    """Zero normal B on the sphere fixes the moment, m = -alpha B0 / mu0."""
    radius = 0.01
    volume = 4 / 3 * np.pi * radius**3
    formula = printed("bem", "3d", r"sphere has alpha = (\d V / \d)")
    moment = -value(formula, V=volume) / MU     # for B0 = 1
    assert 1 + MU * 2 * moment / (4 * np.pi * radius**3) == pytest.approx(0, abs=1e-12)


def test_flux_ladder_of_a_plate():
    text = server.cln_knowledge("multiport", "euclid_tiles")
    l_c = value(re.search(r"with L_c = (.+?),", text).group(1), d=SIZE)
    r_c = value(re.search(r"R_c = (\S+ d\))", text).group(1), d=SIZE)
    terms = re.search(r"(L_c, 3R_c, \S+, \S+, \S+, \S+, L_c/\d+)", text).group(1).split(", ")
    elements = [value(term.replace("R_c", " Rc").replace("L_c", "Lc"), Lc=l_c, Rc=r_c) for term in terms]
    s = 2j * np.pi * 5e3
    tail = 1 / (s * elements[-1])
    for index in range(len(elements) - 2, -1, -1):   # even: shunt inductor, odd: series resistor
        tail = 1 / (elements[index] + 1 / tail) if index % 2 else 1 / (s * elements[index]) + tail
    z = np.sqrt(s * SIGMA * MU) * SIZE / 2
    assert 1 / tail == pytest.approx(s * MU * SIZE * np.tanh(z) / z, rel=1e-9)


def test_shifted_ladder_at_the_expansion_point():
    """Run the printed reconstruction code near s0 and with s0 = 0."""
    text = server.cln_knowledge("multiport", "multi_expansion_code")
    code = re.search(r"    Z = 0;  n = N\n.*?(?=    # Z is the port)", text, re.S).group(0)
    code = "\n".join(line[4:] for line in code.splitlines()).replace("N is odd", "N % 2")
    Ls, Rs = {1: 0.5, 3: 0.2}, {2: 3.0, 4: 7.0}

    def impedance(s, s0, stages=4):
        state = {"s": s, "s0": s0, "N": stages, "Ls": Ls, "Rs": Rs}
        exec(code, {"__builtins__": {}}, state)
        return complex(state["Z"])

    assert "Z(s_0) = s_0 L_1 is exact" in text
    s0 = 2.0
    for stages in (3, 4):
        assert impedance(s0 * (1 + 1e-9), s0, stages) == pytest.approx(s0 * Ls[1], rel=1e-7)
    s = 0.8 + 3j
    corrected = [s / (s - s0) * r for r in Rs.values()]
    inner = corrected[0] + 1 / (1 / (s * Ls[3]) + 1 / corrected[1])
    assert impedance(s, s0) == pytest.approx(1 / (1 / (s * Ls[1]) + 1 / inner), rel=1e-12)


@pytest.mark.parametrize("m", [1, 2])
def test_open_boundary_wire_mode(m):
    """The printed amplitude makes A and (1/mu) dA/dr continuous at r = a."""
    text = server.cln_knowledge("specialty", "bem_fem_coupled")
    formula = re.search(r"C_m = (\(2 m.*?\)\)\s+/ \(.*?\(2 mu\)\))", text, re.S).group(1)
    for old, new in (("J_{m-1}(k a)", "J(m-1)"), ("J_{m+1}(k a)", "J(m+1)"), ("J_m(k a)", "J(m)"),
                     ("\n", " "), ("mu_0 a", "mu0*a"), ("2 m A_inc", "2*m"), ("2 mu", "2*mu"),
                     ("m J(m)", "m*J(m)"), ("k (", "k*(")):
        formula = formula.replace(old, new)
    a, mu = SIZE, 50 * MU
    k = mp.sqrt(-2j * mp.pi * 1e3 * mu * SIGMA)
    c = eval(formula, {"__builtins__": {}},
             {"J": lambda n: mp.besselj(n, k * a), "m": m, "a": a, "k": k, "mu": mu, "mu0": MU})
    inside = c * mp.besselj(m, k * a)
    slope = c * mp.diff(lambda r: mp.besselj(m, k * r), a)
    outside_slope = m / a * (1 - (inside - 1))   # incident r^m and scattered r^-m
    assert complex(slope / mu) == pytest.approx(complex(outside_slope / MU), rel=1e-8)


def test_fixed_point_projection_uses_the_resistance():
    """j_2n has norm 1/R_2n, so the projection coefficient carries R_2n."""
    factor = printed("advanced", "fp_cln", r"zeta\^\(k\)_\{2n\} = (.*?)\s*\*? integral")
    rng = np.random.default_rng(5)
    basis = np.linalg.qr(rng.normal(size=(8, 3)))[0] * np.array([2.0, 0.5, 3.0])
    resistance = 1 / np.sum(basis**2, axis=0)
    expected = np.array([0.3, -1.2, 0.7])
    scale = eval(factor.replace("R_{2n}", "R"), {"__builtins__": {}}, {"R": resistance})
    assert scale * (basis.T @ (basis @ expected)) == pytest.approx(expected, rel=1e-12)


def test_foster_time_constant_comes_from_the_whole_ladder():
    text = server.cln_knowledge("3d", "formulas")
    found = re.search(r"R = \((.+?)\), L = \((.+?)\) has the slowest time constant ([\d.]+),\n"
                      r"while the largest stage ratio is ([\d.]+)\.\n", text)
    r, l = ([float(x) for x in group.split(",")] for group in found.groups()[:2])
    slowest = -1 / complex(mp.findroot(lambda s: r[0] + 1 / (1 / (s * l[0]) + 1 / (r[1] + s * l[1])), -2.2)).real
    assert float(found.group(3)) == pytest.approx(slowest, abs=6e-4)
    assert float(found.group(4)) == pytest.approx(max(a / b for a, b in zip(l, r)), abs=1e-9)
    assert slowest > 1.5 * float(found.group(4))
    cuboid = MU * SIGMA * (5e-3 * 2e-3) ** 2 / (np.pi**2 * (5e-3**2 + 2e-3**2))
    assert float(re.search(r"\(a²\+b²\)\) = ([\d.]+) μs", text).group(1)) == pytest.approx(cuboid * 1e6, rel=1e-3)


@pytest.mark.parametrize("mode", ["E", "H"])
def test_terminators_follow_the_shunt_topology(mode):
    formula = printed("specialty", "termination_theory", r"Z_term\^%s\(s\) = (.+?)(?:  |\n)" % mode)
    for old, new in (("s L_{2N+1}", "s*L"), ("R_{2N+2}", "R"), ("R_{2N}", "R")):
        formula = formula.replace(old, new)
    s, r, l = 2 + 3j, 5.0, 0.7
    got = eval(formula, {"__builtins__": {}}, {"s": s, "R": r, "L": l})
    assert got == pytest.approx(r + s * l if mode == "E" else s * l * r / (s * l + r), rel=1e-13)


def test_termination_parity_limits():
    """A last R gives a finite limit, a last L grows as s L, both give R_0 at DC."""
    text = server.cln_knowledge("multiport", "all")
    for claim in ("so Z(0) = R_0 for any number of stages", "last element R  -> Z tends to a finite value",
                  "last element L  -> Z grows as s L"):
        assert claim in text
    last_l = lambda s: ladder(s, [2.0, 3.0], [0.5, 0.2])
    last_r = lambda s: 2.0 + 1 / (1 / (s * 0.5) + 1 / 3.0)
    for z in (last_l, last_r):
        assert z(1e-12) == pytest.approx(2.0, rel=1e-9)
    assert last_r(1e12) == pytest.approx(5.0, rel=1e-9)
    assert last_l(2e12) / last_l(1e12) == pytest.approx(2.0, rel=1e-9)


def test_quoted_repository_files_exist():
    """Every repository path in the served text can be opened."""
    for area in server._MODULES:
        text = server.cln_knowledge(area)
        for name in re.findall(
                r"(?<![\w/.])((?:mathematica|research|docs|validation|src)/[\w./-]*\w(?:/|\.\w+))", text):
            assert (ROOT / name).exists(), (area, name)
