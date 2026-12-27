"""Independent records and analytic invariants for the six mode ladders."""

import json
from pathlib import Path
import sys

import mpmath as mp
import pytest

RESEARCH = Path(__file__).resolve().parents[1] / "research" / "cln_mode_ladders"
sys.path.insert(0, str(RESEARCH))

from fem_split import record
from ladders import MODES, energy_fields, exact_fields, fraction, impedance, kappas, ladder
from ladders import reconstructed_fields, shifted_elements, shifted_ladder


def compare(left, right, rtol=2e-12):
    if isinstance(left, dict):
        assert left.keys() == right.keys()
        for key in left:
            compare(left[key], right[key], rtol)
    elif isinstance(left, list):
        assert len(left) == len(right)
        for a, b in zip(left, right):
            compare(a, b, rtol)
    elif isinstance(left, float):
        assert left == pytest.approx(right, abs=2e-12, rel=rtol)
    else:
        assert left == right


def load(name):
    return json.loads((RESEARCH / name).read_text(encoding="utf-8"))


def check_bound(signs, alternates):
    assert all(a*b < 0 if alternates else a*b > 0 for a, b in zip(signs, signs[1:]))


def test_mode_records():
    python = load("python.json")
    compare(python, load("mathematica.json"))
    with mp.workdps(75):
        for case in python:
            mode, n = case["mode"], case["n"]
            z = impedance(mode, 50j, n)
            assert abs((ladder(mode, 50j, 26, n)-z)/z) < mp.mpf("1e-24")
            for k, (kind, _, _, energy) in zip(kappas(mode, 8, n), energy_fields(mode, 8, n)):
                assert energy == (k if kind == "R" else 1/type(energy)(k))
            for x in (mp.mpf(".2"), mp.mpf(".6"), mp.mpf(1)):
                a = reconstructed_fields(mode, mp.mpf(12), 14, x, n)
                b = exact_fields(mode, mp.mpf(12), x, n)
                assert max(abs(v-w) for v,w in zip(a,b)) < mp.mpf("1e-8")
            errors = case["bounds"]
            expected = 1 if mode.endswith(" E") else -1
            assert all(err*expected*(-1)**i > 0 for i, err in enumerate(errors))
            for form in ("2", "q", "v"):
                co = shifted_elements(mode, 10, 9, form, n)
                for u in (3, 40):
                    point = mp.mpf(u)
                    errors = [shifted_ladder(point, 10, co[:k], form)-impedance(mode, point,n)
                              for k in range(1,10)]
                    check_bound(errors, (u < 10) == (form == "v"))


def test_mutations():
    with mp.workdps(60):
        _, _, reduced_radial, energy = energy_fields("sphere Hnm", 1, 2)[0]
        radial_norm = sum(a*b/(i+j+3) for i,a in reduced_radial.items()
                          for j,b in reduced_radial.items())
        angular = 2*3
        unweighted_energy = energy + (angular**2-angular)*radial_norm
        assert unweighted_energy != energy
        s = mp.mpc(0, 50)
        co = kappas("cylinder Hn", 24, 2)
        z = impedance("cylinder Hn", s, 2)
        assert abs(s/fraction([4, *co[1:]], s)/z-1) > mp.mpf(".01")
        assert abs(fraction(co, s)/z-1) > mp.mpf(".01")
        signs = [ladder("slab E", 200, k)-impedance("slab E", 200) for k in range(2,6)]
        with pytest.raises(AssertionError):
            check_bound([-signs[0], *signs[1:]], True)
        u = mp.mpf(10)/9
        c = shifted_elements("slab E", 1, 2, "v")
        errors = [shifted_ladder(u, 1, c[:k], "v")-impedance("slab E",u) for k in (1,2)]
        check_bound(errors, False)
        with pytest.raises(AssertionError):
            check_bound(errors, True)


def test_fe_records():
    python = load("fem_python.json")
    compare(python, load("fem_mathematica.json"), rtol=1e-8)
    coarse = record(10, False)
    # Extracted high-order elements amplify platform roundoff.
    compare(coarse, python[0], rtol=1e-8)
    assert 62000 < coarse["crossings_per_second"][0] < 65000
    assert all(not case["crossings"] for case in python if case["corrected"])
    for zh, z, cuts in coarse["values"]:
        assert cuts[0][0] >= -1e-12 and cuts[1][0] <= 1e-12
        for truncated, spatial, total in cuts:
            assert truncated + spatial == pytest.approx(total, abs=1e-14)
    with pytest.raises(AssertionError):
        compare(record(10, True)["moments"], coarse["moments"])


def test_mcp_topic():
    from cln_mcp_server import server
    answer = server.cln_knowledge("basics", "mode_ladders")
    for expected in ("sphere Hnm", "below it", "31_mode_ladders.ipynb"):
        assert expected in str(answer)


def test_shifted_fields():
    from stages import pairs, record as stage_record, slab_fe

    with mp.workdps(80):
        data = stage_record()
        stored = json.loads(json.dumps(data, default=float))
        compare(stored, load("stages_python.json"), 1e-15)
        compare(stored, load("stages_mathematica.json"), 1e-15)
        tol = mp.mpf("1e-43")
        for kind, form in [(1, "q"), (2, "2")]:
            for odd, parity in enumerate("EH"):
                mode = "slab " + parity
                expected = shifted_elements(mode, 4, 6, form)
                rows = list(pairs(kind, odd))
                for method in ("f", "g"):
                    for row, alt in zip(rows, pairs(kind, odd, method)):
                        for y, z in zip(row[:3], alt[:3]):
                            assert mp.norm(y-z) < tol
                        assert max(abs(y-z) for y, z in zip(row[3:], alt[3:])) < tol
                for i, (f, g, h, a, c) in enumerate(rows):
                    assert abs(a-expected[2*i]) < tol
                    assert abs(c-expected[2*i+1]) < tol
                    assert abs(mp.fsum(f)-1) < tol and abs(mp.fsum(h)-1) < tol
                    assert (f if odd ^ (kind == 1) else g)[0] == 0
                    df, dg = f, g
                    source = mp.matrix(len(f), 1)
                    if i:
                        p, q, previous, _, scale = rows[i-1]
                        df, dg = f-p, g-q
                        source = scale*previous
                        assert mp.norm(h-previous-a*g) < tol
                    for k in range(len(f)-1):
                        assert abs((k+1)*df[k+1]-4*dg[k]-source[k]) < tol
                        assert abs((k+1)*dg[k+1]-df[k]) < tol
                z = impedance(mode, 4)
                assert abs(rows[0][3]-(4/z if kind == 1 else z)) < tol
                r, l, m = data["tiles"+parity+str(kind)]

                def port(u):
                    return shifted_ladder(u, 4, expected, form)

                assert abs(r+l-port(mp.mpf(8))) < tol
                assert abs(m-8*mp.diff(port, 8)) < tol
                assert abs(m-l) > mp.mpf(".5")
        r, l, m = data["ordinary"]
        assert abs(r+l-ladder("slab E", mp.mpf(8), 6)) < tol
        assert abs(l-m) < tol
        assert abs(m-8*mp.diff(lambda u: ladder("slab E", u, 6), 8)) < tol
        # Unit-current continuum fields, independent power integrals.
        z = mp.sqrt(8)
        pe = mp.quad(lambda x: (z*mp.cosh(z*x)/mp.sinh(z))**2, [0, 1])
        pm = 8*mp.quad(lambda x: (mp.sinh(z*x)/mp.sinh(z))**2, [0, 1])
        assert abs(pe+pm-impedance("slab E", 8)) < tol
        assert abs(pm-8*mp.diff(lambda u: impedance("slab E", u), 8)) < tol
        for u, zh, first, second in data["fe"]:
            exact = impedance("slab E", u)
            assert zh < slab_fe(u, 8)[0] < exact
            if u == 4:
                assert first == second == zh
            elif u > 4:
                assert first < zh < second
            else:
                assert zh < second < first
            assert abs((second-zh)+(zh-exact)-(second-exact)) < tol
        root = data["crossing"]
        assert 3 < root < 4
        assert abs(impedance("slab E", root)-slab_fe(4)[0]) < tol


def test_physical_example():
    """The README table equals the published demo values in ohm."""
    text = (RESEARCH / "README.md").read_text(encoding="utf8")
    a, sigma, mu, s0 = mp.mpf("0.01"), mp.mpf(10)**6, 4*mp.pi*mp.mpf(10)**-7, 2*mp.pi*10**4
    t = s0*mu*sigma*a**2
    for mode, published in (("slab E", "3.9678 3.9776 3.9765 3.9766"),
                            ("slab H", "3.9799 3.9712 3.9701 3.9710")):
        values = [ladder(mode, 2*t, 5)]
        values += [shifted_ladder(2*t, t, shifted_elements(mode, t, 5, form), form) for form in ("q", "2")]
        values.append(impedance(mode, 2*t))
        assert [f"{float(v/(sigma*a)*10**4):.4f}" for v in values] == published.split()
        assert "| S" + mode[1:] + " | " + " | ".join(published.split()) + " |" in text


def test_served_stage_equations():
    import re
    from cln_mcp_server import server

    answer = server.cln_knowledge("basics", "mode_ladders")

    def evaluate(label, **values):
        rhs, = re.findall("^" + label + r" = (.+)$", answer, re.MULTILINE)
        assert re.fullmatch(r"[1XYtuRL+*/() -]+", rhs)
        return eval(rhs, {"__builtins__": {}}, values)

    with mp.workdps(65):
        t, u = mp.mpf(4), mp.mpf(9)
        # Exact unit-current fields at the shift.
        electric = mp.quad(lambda x: (2*mp.cosh(2*x)/mp.sinh(2))**2, [0, 1])
        magnetic = mp.quad(lambda x: (mp.sinh(2*x)/mp.sinh(2))**2, [0, 1])
        z = impedance("slab E", t)
        y = evaluate("Type 2 conductance", X=electric/z**2, Y=magnetic/z**2, t=t)
        l = evaluate("Type 1 inductance", X=magnetic, Y=electric, t=t)
        tol = mp.mpf("1e-48")
        assert abs(y*z-1) < tol and abs(l*t-z) < tol
        a, b = shifted_elements("slab E", t, 2, "2")
        shunt = evaluate("Type 2 shunt impedance", L=1/b, t=t, u=u)
        assert abs(a+shunt-shifted_ladder(u, t, [a, b], "2")) < tol
        a, b = shifted_elements("slab E", t, 2, "q")
        series = evaluate("Type 1 series impedance", R=b, t=t, u=u)
        assert abs(1/(a/u+1/series)-shifted_ladder(u, t, [a, b], "q")) < tol


def test_published_type1_v_branches():
    """The two printed branches must add up to the second v cut at a shift other than one."""
    import re
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    text = (root / "research/cln_mode_ladders/README.md").read_text(encoding="utf-8")
    first = re.search(r"Type 1 in v, the first series impedance is (u c₀)", text).group(1)
    second = re.search(r"next shunt impedance is u\(−v\)/c₁=([^\n]+?)\.\n", text).group(1)

    def evaluate(expression, **values):
        for old, new in (("u₀", "u0"), ("c₀", "*c0"), ("c₁", "c1"), ("−", "-")):
            expression = expression.replace(old, new)
        return eval(expression, {"__builtins__": {}}, values)

    with mp.workdps(40):
        u0, u = mp.mpf(10), mp.mpf(3)
        for mode in ("slab E", "slab H"):
            c0, c1 = shifted_elements(mode, u0, 2, "v")
            total = evaluate(first, u=u, c0=c0) + evaluate(second, u=u, u0=u0, c1=c1)
            assert abs(total/shifted_ladder(u, u0, [c0, c1], "v") - 1) < mp.mpf("1e-30")
