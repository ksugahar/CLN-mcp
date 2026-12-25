"""First stage, K product and surface heat transfer against the Wolfram records.

Guards: port pairing, choice of weight, convection elements, cooling and radiation outside the body.
Assumes: the Wolfram records use continued fractions and control volumes, not the Python recursion.
"""

import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

FOLDER = Path(__file__).resolve().parents[1] / "research" / "cln_first_stage"
sys.path.insert(0, str(FOLDER))
import first_stage  # noqa: E402
import radiation  # noqa: E402


def load(name):
    return json.loads((FOLDER / name).read_text(encoding="utf-8"))


@lru_cache
def live():
    return first_stage.calculate()


def compare(actual, expected, rtol, path=""):
    if isinstance(expected, dict):
        for key, value in expected.items():
            compare(actual[key], value, rtol, f"{path}/{key}")
    else:
        np.testing.assert_allclose(actual, expected, rtol=rtol, atol=1e-10, err_msg=path)


def test_programs_agree():
    wolfram, stored = load("mathematica.json"), load("python.json")
    assert len(wolfram["symbolic"]) == 12 and all(wolfram["symbolic"].values())
    shared = ("tau", "R0", "pairing", "constants", "port_spread", "cln", "pod",
              "R0_of_plain_svd/R0", "largest_error", "insulated")
    for key in shared:
        compare(live()[key], wolfram[key], 1e-7, key)
        compare(live()[key], stored[key], 1e-7, key) if key != "insulated" else None
    compare(live()["convection"]["1"], wolfram["convection"], 1e-13)


def test_wrong_choices_are_visible():
    spread = live()["port_spread"]["first stage kept"]
    assert spread["dissipation"] < 1e-12 and min(spread["storage"], spread["nodal"]) > 0.5
    constants = live()["constants"]
    assert constants["first and K changed together"] == pytest.approx(1, abs=1e-12)
    assert abs(constants["only K changed"] - 1) > 0.1 and abs(constants["only first changed"] - 1) > 0.1
    # Omitting the surface part changes the first resistance by 1 + 4 g.
    assert live()["convection"]["1"]["volume_only_R0/R0"] == pytest.approx(0.2)


def test_cooling_outside_the_body():
    wolfram = load("mathematica.json")["cooling_outside"]
    for h, item in live()["cooling_outside"].items():
        assert item["steady_ratio"] == pytest.approx(1, abs=1e-10)
        assert item["largest_error"] == pytest.approx(wolfram[h], rel=1e-6)
    for item in live()["convection"].values():
        assert item["circuits_agree"] < 1e-12


def test_relation_to_the_cln():
    """Convection inside K gives the CLN; the insulated body is another model at finite order."""
    K, M, load = first_stage.cylinder(cooling=0.0)
    e = np.eye(len(load))[-1]
    cooled = K + 10*np.outer(e, e)
    vectors = [np.linalg.solve(cooled, load)]
    for _ in range(2):
        vectors.append(np.linalg.solve(cooled, M @ vectors[-1]))
    krylov = first_stage.product_basis(np.column_stack(vectors), cooled)
    ladder = first_stage.physical_cln(cooled, M, load, 3)
    uniform = np.ones((len(load), 1))
    for s in (0.0, 3j):
        assert first_stage.galerkin(cooled, M, load, krylov, s) == pytest.approx(ladder.impedance(s), rel=1e-10)
        one = first_stage.physical_cln(cooled, M, load, 1).impedance(s)
        assert abs(first_stage.galerkin(cooled, M, load, uniform, s)/one - 1) > 0.05


def test_radiation_matches_control_volumes():
    wolfram, stored = load("radiation_mathematica.json"), load("radiation_python.json")["radial"]
    for name, reference in wolfram.items():
        assert reference["grid_change"] < 0.02
        for key in ("surface", "port"):
            np.testing.assert_allclose(stored[name][key], reference[key], atol=0.05, err_msg=name)
    time, full, reduced = radiation.radial_case(15.0, 0.8, stages=(2,), dt=0.1)
    at = [int(np.argmin(abs(time - t))) for t in (10, 40, 60, 120)]
    np.testing.assert_allclose(full[at, 0], wolfram["radiation"]["surface"], atol=0.05)
    assert list(reduced) == [5] and abs(reduced[5] - full).max() < 0.5
    # Radiation is not a small correction in this comparison.
    assert wolfram["convection"]["surface"][-1] - wolfram["radiation"]["surface"][-1] > 50


def test_billet_geometry_and_independent_solution():
    body = radiation.Billet(8, 10)
    a, length = radiation.RADIUS, 0.05
    side = body.nodes // len(body.z) == len(body.r) - 1
    corner = body.nodes == len(body.load) - 1
    last_ring = np.pi*(a - body.r[-2])*(body.r[-2] + 2*a)/3
    assert body.area[side].sum() - last_ring == pytest.approx(2*np.pi*a*length, rel=1e-12)
    assert body.area.sum() == pytest.approx(2*np.pi*a*length + np.pi*a*a, rel=1e-12)
    assert corner.sum() == 1 and body.load.sum() == pytest.approx(1, rel=1e-12)
    assert body.M.sum() == pytest.approx(radiation.CAPACITY*np.pi*a*a*length, rel=1e-12)
    wolfram, stored = load("billet_mathematica.json"), load("radiation_python.json")["billet"]
    assert wolfram["grid_change"] < 0.6
    np.testing.assert_allclose(stored["places"], wolfram["places"], rtol=0, atol=0.7)
    with pytest.raises(ValueError, match="compared places and times"):
        radiation.billet_case(dt=0.7, body=body)
    # A coarse live run is still within 1.5 % of the separate solution.
    result = radiation.billet_case(counts=(9,), dt=0.5, body=radiation.Billet(14, 16))[3]
    np.testing.assert_allclose(result["places"], wolfram["places"], rtol=0.015)


def test_reduced_billet():
    body = radiation.Billet(8, 10)
    on = np.where(np.arange(20) < 10, 4000.0, 0.0)
    training = np.hstack([body.run(on, 6.0, h, 0.0) for h in (20.0, 400.0)])
    V = body.basis(training, 12)
    full = body.run(on, 6.0, 15.0, 0.8)
    x = V @ body.run(on, 6.0, 15.0, 0.8, V)
    assert abs(x - full).max() < 3 < 0.01*full.max()
    flux = radiation.surface_flux(x[body.nodes], 15.0, 0.8)[0]
    stored = np.ones(len(x)) @ (body.M @ x[:, -1])
    assert stored + 6.0*(body.area @ flux).sum() == pytest.approx(on.sum()*6.0, rel=1e-10)
    # Balance of the README, with the extra term of the backward Euler step.
    before = np.column_stack([np.zeros(len(x)), x[:, :-1]])
    half = lambda v: 0.5*np.sum(v*(body.M @ v), axis=0)
    surface = np.sum(body.area[:, None]*x[body.nodes]*radiation.surface_flux(x[body.nodes], 15.0, 0.8)[0], axis=0)
    conduction = np.sum(x*(body.K @ x), axis=0)
    left = half(x) - half(before) + half(x - before) + 6.0*(conduction + surface)
    np.testing.assert_allclose(left, 6.0*on*(body.load @ x), rtol=0, atol=1e-9*abs(left).max())
    assert surface.min() > 0 and conduction.min() > 0


def test_topic():
    from cln_mcp_server import server

    answer = server.cln_knowledge("basics", "first_stage")
    for expected in ("x0^T K T = l^T T", "multiple of K", "radiation", "SA-25-014", "Rudnyi"):
        assert expected in answer
    assert answer in server.cln_knowledge("basics", "all")
