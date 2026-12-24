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
