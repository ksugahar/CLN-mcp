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


def printed_code(text, start):
    """Return the indented block that begins with `start`, ready to execute."""
    assert text.count(start) == 1, start
    lines = text[text.index(start):].splitlines()
    block = []
    for line in lines:
        if not line.startswith("    ") or line.startswith("    #"):
            break
        block.append(line[4:])
    return "\n".join(block)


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
    text = server.cln_knowledge("specialty", "termination_theory")
    exact, argument = re.search(r"Z\(s\) = (z coth\(z\) / \(sigma d\)),\s+z = sqrt\(s sigma mu\) (d / \d)", text).groups()
    z = np.sqrt(s * SIGMA * MU) * value(argument, d=SIZE)
    assert got == pytest.approx(value(exact.replace("coth(z)", "coth"), z=z, d=SIZE, coth=1 / np.tanh(z)), rel=1e-10)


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
    code = printed_code(text, "    if s == 0:\n        Z = 0 ")
    Ls, Rs = {1: 0.5, 3: 0.2}, {2: 3.0, 4: 7.0}

    def impedance(s, s0, stages=4):
        state = {"s": s, "s0": s0, "N": stages, "Ls": Ls, "Rs": Rs}
        exec(code, {"__builtins__": {}}, state)
        return complex(state["Z"])

    assert "Z(s_0) = s_0 L_1 is exact" in text
    s0 = 2.0
    assert impedance(0, s0) == 0
    for stages in (1, 2, 3, 4):
        assert impedance(s0, s0, stages) == pytest.approx(s0 * Ls[1], rel=1e-14)
        assert impedance(s0 * (1 + 1e-9), s0, stages) == pytest.approx(s0 * Ls[1], rel=1e-7)
    s = 0.8 + 3j
    odd = s / (s - s0) * Rs[2] + s * Ls[3]
    assert impedance(s, s0, 3) == pytest.approx(1 / (1 / (s * Ls[1]) + 1 / odd), rel=1e-12)
    # Error of the two-element admittance without the factor, as printed in the lessons.
    lessons = server.cln_knowledge("multiport", "all")
    printed_error = re.search(r"admittance is wrong by\s+(s_0/\(s R_2\))", lessons).group(1)
    printed_error = eval(printed_error.replace("s_0", "s0").replace("s R_2", "s*R"), {"__builtins__": {}}, {"s0": s0, "s": s, "R": Rs[2]})
    assert 1 / Rs[2] + 1 / (s * Ls[1]) - 1 / impedance(s, s0, 2) == pytest.approx(printed_error, rel=1e-12)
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


def test_basic_field_recursion_on_a_sheet():
    """Run the printed field steps for E_z(x), H_y(x) in a sheet |x| < 1, sigma = mu = 1."""
    text = server.cln_knowledge("basics", "recursion")
    assert "curl E_0 = 0,  div(σ E_0) = 0,  unit voltage at the port,  H_{−1} = 0\n" in text
    r_rule = re.search(r"R_n = (1 / )∫_\{Ω_c\} σ E_n · E_n dx\n", text).group(1)
    h_rule = re.search(r"curl\(H_n − H_\{n−1\}\) = (.+?)\s+\(magnetic step\)", text).group(1)
    l_rule = re.search(r"L_n = ∫_Ω μ H_n · (H_n) dx\n", text).group(1)
    e_rule = re.search(r"curl\(E_\{n\+1\} − E_n\) = (.+?)\s+\(electric step\)", text).group(1)
    assert (r_rule, l_rule) == ("1 / ", "H_n")
    poly = np.polynomial.Polynomial
    norm = lambda f: (f * f).integ()(1) - (f * f).integ()(-1)

    def rule(formula, **names):
        for old, new in (("−", "-"), ("R_n σ E_n", "R * E"), ("μ H_n / L_n", "H / L")):
            formula = formula.replace(old, new)
        return eval(formula, {"__builtins__": {}}, names)

    e, h, resistances, inductances = poly([1.0]), poly([0.0]), [], []
    for _ in range(4):
        resistances.append(1 / norm(e))
        h = h + rule(h_rule, R=resistances[-1], E=e).integ()       # (curl H)_z = dH_y/dx
        inductances.append(norm(h))
        step = -rule(e_rule, H=h, L=inductances[-1]).integ()       # (curl E)_y = -dE_z/dx
        e = e + step - step(1)                                     # no port voltage in the step
    assert resistances == pytest.approx([(4 * n + 1) / 2 for n in range(4)], rel=1e-9)
    assert inductances == pytest.approx([2 / (4 * (4 * n + 3)) for n in range(4)], rel=1e-9)


def test_convergence_examples():
    text = server.cln_knowledge("basics", "recursion")
    printed_z = [complex(x) for x in re.search(r"Z = ((?:[\d.]+\+[\d.]+j(?:, )?)+)", text).group(1).split(", ")]
    got = [ladder(1j, [1.0] * n, [1.0] * n) for n in range(1, 6)]
    assert printed_z == pytest.approx(got, abs=6e-5)
    assert np.any(np.diff([z.real for z in got]) > 0) and np.any(np.diff([z.real for z in got]) < 0)
    rows = re.findall(r"^\s+(\d+)\s+(\S+)\s{2,}(< 1e-12|\S+)\s{2,}(< 1e-12|\S+)$", text, re.M)
    assert [row[0] for row in rows] == ["1", "3", "10"]
    for size, *errors in rows:
        s = 2j * int(size) ** 2                                    # sigma = mu = a = 1
        k = mp.sqrt(s)
        exact = complex(k * mp.besseli(0, k) / (2 * mp.pi * mp.besseli(1, k)))
        for pairs, error in zip((2, 5, 10), errors):
            z = ladder(s, [(2 * n + 1) / np.pi for n in range(pairs)],
                       [1 / (8 * np.pi * (n + 1)) for n in range(pairs)])
            relative = abs(z / exact - 1)
            assert relative < 1e-12 if error.startswith("<") else relative == pytest.approx(float(error), rel=0.03)


@pytest.mark.parametrize("last", range(6))
def test_multiport_reconstruction_code(last):
    """Run the printed code for both parities, for N = 0 and at DC."""
    code = printed_code(server.cln_knowledge("multiport", "multiport_code"),
                        "    if s == 0:\n        Z = 1 / lambda[0]").replace("lambda[", "lam[")
    r, l = [2.0, 3.0, 7.0], [0.5, 0.2, 0.9]
    lam = [x for pair in zip([1 / x for x in r], l) for x in pair]
    s = 0.8 + 3j
    exact = 0
    for n in range(last, -1, -1):
        if n % 2:
            exact = 1 / (1 / (s * lam[n]) + (1 / exact if exact else 0))
        else:
            exact = 1 / lam[n] + exact
    for frequency, expected in ((s, exact), (0, r[0])):
        state = {"s": frequency, "N": last, "lam": lam}
        exec(code, {"__builtins__": {}}, state)
        assert state["Z"] == pytest.approx(expected, rel=1e-13)


def test_two_port_transfer_and_loss():
    """Column ladders of a two-port pencil with the printed index convention."""
    text = server.cln_knowledge("multiport", "multiport_theory")
    rows = re.findall(r"Y_(\d)(\d) = sum_n G_(\d)(\d)_2n \* v_2n / V_(\d)\s+\(in CLN_(\d), V_(\d) = 0\)", text)
    assert {row[:2] for row in rows} == {("1", "2"), ("2", "1")}
    G, C, b = pencil()
    # A non-reciprocal readout tells Y_12 from Y_21.
    drive = np.column_stack([b, np.roll(b, 1) + 1])
    readout = np.column_stack([np.roll(b, 2), b[::-1]])
    s = 0.4 + 1j
    exact = readout.T @ np.linalg.solve(G + s * C, drive)
    for i, j, gi, gj, driven, ladder_port, shorted in rows:
        assert (gi, gj) == (i, j) and driven == ladder_port == j and shorted == i
        port = int(ladder_port) - 1
        e, h, modes, r, l = np.linalg.solve(G, drive[:, port]), 0, [], [], []
        for _ in range(len(G)):
            modes.append(e)
            r.append(1 / (e @ G @ e))
            h = h + r[-1] * e
            l.append(h @ C @ h)
            e = e - np.linalg.solve(G, C @ h) / l[-1]
        # Resistor voltages of the ladder at 1 V.
        voltages, v = [], 1.0
        for n in range(len(r)):
            z = ladder(s, r[n:], l[n:])
            voltages.append(r[n] * v / z)
            v = v - voltages[-1]
        got = sum((readout[:, int(gi) - 1] @ e_n) * v_n for e_n, v_n in zip(modes, voltages))
        assert got == pytest.approx(exact[int(i) - 1, int(j) - 1], rel=1e-8)
    a, b_, c, d, total, resistors = map(float, re.search(
        r"Y = \[\[(\d), (\d)\], \[(\d), (\d)\]\] S\s+with 1 V rms on both ports takes (\d) W, and the "
        r"resistors of the two ladders\s+take (\d) W", text).groups())
    assert (total, resistors) == (a + b_ + c + d, a + d)


def test_displacement_current_ladder():
    """The printed parallel capacitor gives the round-wire Helmholtz impedance."""
    text = server.cln_knowledge("advanced", "high_frequency")
    capacitor = re.search(r"R_n in parallel with C_n = (.+)", text).group(1)
    formula, square = re.search(r"Z\(s\) = (k I_0.+?),\s+k\^2 = (.+?)\.", text).groups()
    a, sigma, mu, eps, s = 1e-3, 3.0, MU, 7e-10, 2j * np.pi * 1e9
    resistances = [(2 * n + 1) / (np.pi * sigma * a**2) for n in range(30)]
    c = [eval(capacitor.replace("sigma R_n", "sigma*R"), {"__builtins__": {}},
              {"epsilon": eps, "sigma": sigma, "R": r}) for r in resistances]
    got = ladder(s, [1 / (1 / r + s * x) for r, x in zip(resistances, c)],
                 [mu / (8 * np.pi * (n + 1)) for n in range(30)])
    names = {"s": s, "mu": mu, "sigma": sigma, "epsilon": eps, "a": a, "pi": np.pi}
    k = np.sqrt(eval(square.replace("s mu (", "s*mu*(").replace("s epsilon", "s*epsilon"), {"__builtins__": {}}, names))
    for old, new in (("k I_0(k a)", "k*I0"), ("2 pi a (", "2*pi*a*("), ("s epsilon) I_1(k a)", "s*epsilon)*I1")):
        formula = formula.replace(old, new)
    exact = eval(formula, {"__builtins__": {}},
                 {**names, "k": k, "I0": complex(mp.besseli(0, k * a)), "I1": complex(mp.besseli(1, k * a))})
    assert got == pytest.approx(exact, rel=1e-10)
    # Surface field over the integral of the total current, without the printed formula.
    total = sigma + s * eps
    wave = mp.sqrt(s * mu * total)
    current = mp.quad(lambda r: 2 * mp.pi * r * total * mp.besseli(0, wave * r), [0, a])
    assert got == pytest.approx(complex(mp.besseli(0, wave * a) / current), rel=1e-10)
    ratio, sign = re.search(r"Taylor expansion of (\(a k J_0\(k r\)\) / \(2 J_1\(k a\)\)).*?k\^2 = (-?)s mu \(sigma \+ s epsilon\)", text, re.S).groups()
    kj = mp.sqrt({"-": -1, "": 1}[sign] * s * mu * total)
    ratio = ratio.replace("a k J_0(k r)", "ka*J0").replace("2 J_1(k a)", "2*J1")
    ratio = eval(ratio, {"__builtins__": {}}, {"ka": kj * a, "J0": mp.besselj(0, kj * a), "J1": mp.besselj(1, kj * a)})
    assert got == pytest.approx(complex(ratio) / (np.pi * a**2 * total), rel=1e-10)
    # The effect is not negligible here, so the capacitors are tested.
    assert abs(ladder(s, resistances, [mu / (8 * np.pi * (n + 1)) for n in range(30)]) / exact - 1) > 1


def test_saturation_curve_and_its_inverse():
    text = server.cln_knowledge("advanced", "nonlinear")
    inverse, curve = re.search(r"H = (\d? ?atanh\(B/\d\)/mu), synthetic BH curve\s+B = (\d tanh\(mu H / \d\))", text).groups()
    b = value(curve.replace("tanh(", "tanh@(").replace("tanh@", "*tanh").replace(" *", "*").replace("mu H", "mu*H"),
              tanh=np.tanh, mu=0.7, H=1.3)
    h = value(inverse.replace("atanh", "*atanh").replace(" *", "*").lstrip("*"), atanh=np.arctanh, mu=0.7, B=b)
    assert h == pytest.approx(1.3, rel=1e-12)


def test_sphere_kernel_is_the_ring_potential():
    """The printed kernel and prefactor give A_phi of a circular current."""
    text = server.cln_knowledge("sphere_dd")
    prefactor = re.search(r"K_ij = (mu_0/\d) \*", text).group(1).replace("mu_0", "mu0")
    kernel, m_rule = re.search(r"where G\(r,z; r',z'\) = (.+?)\s+with m = (.+?), k = sqrt\(m\)", text, re.S).groups()
    assert "* (2 pi r_qi) * jac_qi * jac_qj" in text
    r, z, q, w = 0.7, 0.2, 1.1, -0.3
    names = {"r": r, "rp": q, "z": z, "zp": w, "pi": np.pi, "sqrt": np.sqrt, "mu0": MU}

    def evaluate(formula):
        for old, new in (("r'", "rp"), ("z'", "zp"), ("^", "**"), ("[", "("), ("]", ")"), ("4 r rp", "4*r*rp"), ("(1/pi) sqrt(rp/r)", "(1/pi)*sqrt(rp/r)*"),
                         ("K(m)", "*K"), ("E(m)", "*E"), (") *", ")*")):
            formula = formula.replace(old, new)
        return eval(re.sub(r"\s+", " ", formula), {"__builtins__": {}}, names)

    m = names["m"] = evaluate(m_rule)
    names.update(k=np.sqrt(m), K=float(mp.ellipk(m)), E=float(mp.ellipe(m)))
    got = eval(prefactor, {"__builtins__": {}}, names) * evaluate(kernel)
    # A_phi per ampere: mu0/(4 pi) * integral of q cos(t) / distance.
    exact = MU / (4 * np.pi) * float(mp.quad(
        lambda t: q * mp.cos(t) / mp.sqrt(r**2 + q**2 - 2 * r * q * mp.cos(t) + (z - w) ** 2), [0, mp.pi, 2 * mp.pi]))
    assert got == pytest.approx(exact, rel=1e-10)


def test_bessel_transfers_of_the_wire():
    s, a = 2j * np.pi * 3e3, 2e-3
    z = s * MU * SIGMA * a**2
    i0, i1 = (complex(mp.besseli(n, mp.sqrt(z))) for n in (0, 1))
    formula = re.search(r"Z/R_dc = (sqrt\(z\)[^\"\n]+?\)\))(?=\"|\n|$)", server.cln_knowledge("input_ports", "wire")).group(1)
    got = eval(formula.replace("I0(sqrt(z))", "i0").replace("I1(sqrt(z))", "i1"),
               {"__builtins__": {}}, {"sqrt": np.sqrt, "z": z, "i0": i0, "i1": i1})
    elements = [(2 * n + 1) for n in range(30)], [z / s / (8 * (n + 1)) for n in range(30)]
    assert got == pytest.approx(ladder(s, *elements), rel=1e-10)
    text = server.cln_knowledge("bem", "2d")
    alpha = re.search(r"alpha\(s\) = a\^2 \[(1 - .+?)\]", text).group(1)
    for old, new in (("2 I_1(gamma a)", "2*i1"), ("gamma a I_0(gamma a)", "ga*i0")):
        alpha = alpha.replace(old, new)
    ga = np.sqrt(z)
    got = eval(alpha, {"__builtins__": {}}, {"i0": i0, "i1": i1, "ga": ga})
    # The scattered field of the wire: A = (r + c/r) cos(theta) outside, J_1 mode inside.
    slope = complex(mp.diff(lambda x: mp.besseli(1, x), ga)) * ga / i1
    assert got == pytest.approx(-(1 - slope) / (1 + slope), rel=1e-9)


def served_converter():
    text = server.cln_knowledge("3d", "formulas")
    code = re.search(r"```python\n(import mpmath as mp\n.*?def hankel_pade_cauer.*?)```", text, re.S).group(1)
    state = {}
    exec(code, state)
    return state["kameari_cauer_from_bem"]


def test_served_converter():
    """Run the served Python code on spectra with known ladders."""
    convert = served_converter()
    pairs = convert([1.0, 1.0], [0.1, 0.3], 4)     # binary floats: two poles, two pairs
    assert [(p["R_2k"], p["L_2k+1"]) for p in pairs] == [
        pytest.approx((0.5, 0.1), rel=1e-12), pytest.approx((2.0, 0.3), rel=1e-12)]
    assert [p["tau_pair_us"] for p in pairs] == pytest.approx([2e5, 1.5e5], rel=1e-12)
    # Scaling the weights and the time does not change the number of pairs.
    small = convert([1e-40, 1e-40], [1e-30, 3e-30], 4)
    assert len(small) == 2 and small[0]["R_2k"] == pytest.approx(5e39, rel=1e-12)
    assert len(convert([1.0, 2.0, 0.0], [0.2, 0.2, 0.7], 4)) == 1      # equal poles merge
    spectrum = [0.7, 1.3, 0.2, 2.0], [0.9, 0.4, 0.15, 0.05]
    for s in (1e-6, 3.0, 2j):
        exact = sum(x / (1 + s * t) for x, t in zip(*spectrum))
        ladder_pairs = convert(*spectrum)
        assert len(ladder_pairs) == 4
        assert 1 / ladder(s, [p["R_2k"] for p in ladder_pairs],
                          [p["L_2k+1"] for p in ladder_pairs]) == pytest.approx(exact, rel=1e-10)
    # Binary input is taken exactly: no rounding before the powers and sums.
    close = [1.0] * 6, [0.1 * n for n in range(5, 11)]
    exact = convert([mp.mpf(x) for x in close[0]], [mp.mpf(x) for x in close[1]])
    for got, expected in zip(convert(*close), exact, strict=True):
        assert got["R_2k"] == pytest.approx(expected["R_2k"], rel=1e-14)
    for weights, times in (([1.0], [1.0, 2.0]), ([1.0], [0.0]), ([-1.0], [1.0]),
                           ([float("nan")], [1.0]), ([], [])):
        with pytest.raises(ValueError):
            convert(weights, times)
    for pairs_wanted in (0, -1, 2.0):
        with pytest.raises(ValueError):
            convert([1.0], [1.0], pairs_wanted)
    for weights, times in (([1e-310], [1.0]), ([1e308], [1e-20]), ([1.0], [1e308])):
        with pytest.raises(OverflowError):
            convert(weights, times)
    with pytest.raises(ArithmeticError):           # too few digits must not pass silently
        convert([1.0] * 30, [1 + 1e-3 * n for n in range(30)], 12, dps=30)


def test_sphere_amplitude_relation():
    """g^2 = a tau turns the susceptibility amplitudes into the printed first rungs."""
    text = server.cln_knowledge("3d", "formulas")
    assert "g_k² = const · a_k · τ_k" in text
    wrong, right = map(float, re.search(r"first rung would be ([\d.]+) μs, not ([\d.]+) μs", text).groups())
    n = np.arange(1, 4001.0)
    tau = MU * SIGMA * 0.01**2 / (np.pi * n) ** 2 * 1e6
    amplitudes = set(re.findall(r"a_n = (\d+)/\(n²π²\)", text))
    assert len(amplitudes) == 1
    a = float(amplitudes.pop()) / (n * np.pi) ** 2
    assert a.sum() == pytest.approx(1, abs=1e-3)
    assert np.sum(a * tau**2) / np.sum(a * tau) == pytest.approx(right, abs=0.06)
    assert np.sum(a * tau) / np.sum(a) == pytest.approx(wrong, rel=1e-3)


def test_disk_differences_match_the_table():
    text = server.cln_knowledge("3d", "formulas")

    def row(name):
        return np.array([float(x) for x in re.search(name + r"\s*:\s*(?:τ_pair = )?\[([^\]]+)\]", text).group(1).split(",")])

    axisym = row("NGSolve axisym Kameari accumulation")
    solid = abs(row(r"NGSolve 3D Kameari \+ snapshot") / axisym - 1) * 100
    bem = abs(row("BEM Kameari") / axisym - 1) * 100
    hiruma = abs(row(r"cylinder BEM-Foster \([^)]*\)") / axisym - 1) * 100
    low, high, sixth = map(float, re.search(
        r"agree to ([\d.]+)-(\d+) % for the first five\s+pairs and differ by (\d+) % at the sixth", text).groups())
    assert (low, high, sixth) == (pytest.approx(solid[:5].min(), abs=0.005), round(solid[:5].max()), round(solid[5]))
    low, high = map(float, re.search(r"axisym\s+Kameari by (\d+)-(\d+) %", text).groups())
    assert (low, high) == (round(hiruma.min()), round(hiruma.max()))
    convention = re.search(r"changes the rungs by ([-+\d., and\n]+) %", text).group(1)
    assert [float(x) for x in re.findall(r"[-+][\d.]+", convention)] == pytest.approx(
        (row("BEM Hiruma") / row("BEM Kameari") - 1) * 100, abs=0.051)
    first, rest = re.search(r"Kameari to ([\d.]+) % at the first pair\. The\s+gap grows to ([\d., and]+) %", text).groups()
    quoted = [float(first)] + [float(x) for x in re.findall(r"[\d.]+", rest)]
    assert quoted == pytest.approx(bem, abs=0.5) and quoted[:4] == pytest.approx(bem[:4], abs=0.051)


def test_complex_basis_of_a_one_port():
    """A Hermitian congruence keeps a one-port real for real s, a two-port need not be."""
    text = server.cln_knowledge("input_ports", "pod_passivity")
    assert "sum of |c_k|^2/(kappa_k + s mu_k), real for real" in text
    rng = np.random.default_rng(8)
    K, M, b = pencil()
    V = rng.normal(size=(6, 3)) + 1j * rng.normal(size=(6, 3))
    B = np.column_stack([b, np.roll(b, 1)])
    Kr, Mr, Br = (V.conj().T @ X for X in (K @ V, M @ V, B))
    Z = Br.conj().T @ np.linalg.solve(Kr + 0.7 * Mr, Br)
    assert abs(Z[0, 0].imag) < 1e-12 * abs(Z[0, 0])
    assert abs(Z[0, 1].imag) > 1e-3 * abs(Z[0, 1])


def test_real_part_of_a_complex_shift():
    text = server.cln_knowledge("multiport", "multi_expansion_theory")
    error = float(re.search(r"changes 1/\(1 \+ j\) into 1/2, a relative error of ([\d.]+)\.", text).group(1))
    assert error == pytest.approx(abs(0.5 / (1 / (1 + 1j)) - 1), abs=0.005)


def test_fixed_point_iteration_solves_the_nonlinear_law():
    """Static scalar model of the printed split: nu B_new = J - (H(B) - nu B)."""
    text = server.cln_knowledge("advanced", "fp_cln")
    split = re.search(r"curl\( nu\^FP curl A\^\(k\+1\) \) \+ sigma dA\^\(k\+1\)/dt\n"
                      r"\s+= J_s\n\s+(- curl\( H\(B\^\(k\)\) - nu\^FP B\^\(k\) \))", text).group(1)
    source = re.search(r"curl(\[H\(B\^\(k\)\) - nu\^FP B\^\(k\)\]) dV", text).group(1)
    ladder_step = re.search(r"\(R \+ d/dt L\) \* i\^\(k\+1\) = (v - zeta\^\(k\))\n", text).group(1)
    swap = lambda f: f.replace("curl", "").replace("H(B^(k))", "H(B)").replace("nu^FP B^(k)", "nu*B").replace(
        "[", "(").replace("]", ")").replace("zeta^(k)", "zeta")
    law, nu, drive = (lambda b: b + 0.3 * b**3), 2.0, 1.7
    direct = projected = 0.0
    for _ in range(200):
        direct = (drive + eval(swap(split), {"__builtins__": {}}, {"H": law, "B": direct, "nu": nu})) / nu
        zeta = eval(swap(source), {"__builtins__": {}}, {"H": law, "B": projected, "nu": nu})
        projected = eval(swap(ladder_step), {"__builtins__": {}}, {"v": drive, "zeta": zeta}) / nu
    assert law(direct) == pytest.approx(drive, rel=1e-12)
    assert law(projected) == pytest.approx(drive, rel=1e-12)


def test_force_at_a_reference_current():
    text = server.cln_knowledge("advanced", "electrodynamic_circuit")
    formula = re.search(r"ForceI = (Force \* \(I_ref / sum h\))", text).group(1).replace("sum h", "total")
    per_mode, currents, reference = np.array([2.0, -0.5]), np.array([0.3, 0.1]) * (1 - 2j), 5.0
    got = eval(formula, {"__builtins__": {}}, {"Force": per_mode @ currents, "I_ref": reference, "total": currents.sum()})
    scaled = currents * reference / currents.sum()       # same shape, total current I_ref
    assert got == pytest.approx(per_mode @ scaled, rel=1e-13)


def test_sphere_table():
    """Recompute the analytical column and the gap column of the sphere table."""
    text = server.cln_knowledge("sphere_dd")
    rows = re.findall(r"^\|\s+(\d)\s+\| \S+\s+\| ([\d.]+)\s+\| ([\d.]+)\s+\| \+([\d.]+)%", text, re.M)
    assert len(rows) == 6
    n = range(1, 400)
    first = MU * SIGMA * 0.01**2 / np.pi**2
    exact = [p["tau_pair_us"] for p in served_converter()([k**-4 for k in n], [first / k**2 for k in n], 6)]
    for (index, computed, reference, gap), value_us in zip(rows, exact, strict=True):
        assert float(reference) == pytest.approx(value_us, abs=0.006), index
        assert float(gap) == pytest.approx((float(computed) / value_us - 1) * 100, abs=0.6), index


@pytest.mark.parametrize("s", [0.3, 2.0, 40.0])
def test_bounds_on_the_real_axis(s):
    text = server.cln_knowledge("basics", "recursion")
    assert "ends on a resistor gives a lower bound" in text and "ends on an inductor gives an upper bound" in text
    r, l = [1.0, 3.0, 5.0, 7.0], [0.5, 0.3, 0.2, 0.15]
    exact = ladder(s, r, l).real
    for pairs in (1, 2, 3):
        upper = ladder(s, r[:pairs], l[:pairs]).real
        z = r[pairs - 1]                               # the same ladder without its last inductor
        for n in range(pairs - 2, -1, -1):
            z = r[n] + 1 / (1 / (s * l[n]) + 1 / z)
        assert z < exact < upper


def test_voltage_drive_gives_the_dc_resistance_for_any_length():
    """Uniform wire: the served drive and the served per-length form must share the length."""
    assert "volume integrals divided by the axial length h" in server.cln_algorithm()
    factor = re.search(r"<drive, N> = -(.*?) ?int_lateral \(E_t x N\) \. n dS",
                       server.cln_boundary_conditions()).group(1) or "1"
    a, sigma = 0.01, 1e6
    for h in (0.01, 0.05):
        # N = (-y, x, 0)/2 has curl N = e_z; on the surface (e_z x N) . n = -a/2.
        drive = eval(factor, {"__builtins__": {}}, {"h": h}) * (a / 2) * (2 * np.pi * a * h)
        area = np.pi * a**2
        current_density = drive / (area * h / h / sigma)
        resistance = 1 / (current_density**2 / sigma * area)
        assert resistance == pytest.approx(1 / (sigma * area), rel=1e-12)


def test_schur_term_limits():
    """The sqrt(s) term restores the surface limit only over a strictly proper base."""
    text = server.cln_knowledge("bem", "overview")
    term = re.search(r"Y_CLN_N\(s\) \+ K_SIBC\^\(cyl\) (sqrt\(s\) / \(s \+ d\))", text).group(1)
    low = re.search(r"\(K_SIBC/d\) sqrt\(s\) for d > 0", text)
    assert low and "strictly proper" in text

    def value(s, d):
        return eval(term, {"__builtins__": {}}, {"sqrt": np.sqrt, "s": s, "d": d})

    # Normalized wire: Y = 2 I1(x)/(x I0(x)), x = sqrt(s), tends to 2/sqrt(s).
    s, k = 1e12, 2.0
    exact = float(2 * mp.besseli(1, mp.sqrt(s)) / (mp.sqrt(s) * mp.besseli(0, mp.sqrt(s))))
    for d in (0.5, 8.0):
        assert (1 / (1 + s / 8) + k * value(s, d)) / exact == pytest.approx(1, rel=1e-5)
        assert (0.1 + k * value(s, d)) / exact > 1e4
        assert k * value(1e-10, d) == pytest.approx(k / d * 1e-5, rel=1e-8)
