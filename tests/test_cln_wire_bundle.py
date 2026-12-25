"""Mode ladders of parallel round wires against the Wolfram record.

Guards: ladder elements, translation signs, magnetization response, positive energy with a return, errata.
Assumes: the Wolfram record comes from symbolic series and surface matching.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

FOLDER = Path(__file__).resolve().parents[1] / "research" / "cln_wire_bundle"
sys.path.insert(0, str(FOLDER))
import wire_bundle as bundle  # noqa: E402


def load(name):
    return json.loads((FOLDER / name).read_text(encoding="utf-8"))


def matrix(rows):
    values = np.array(rows) @ [1, 1j]
    size = int(round(np.sqrt(values.size)))
    return values.reshape(size, size)


def test_elements_and_impedance():
    wolfram = load("mathematica.json")
    assert wolfram["symbolic"] and all(wolfram["symbolic"].values())
    for key, expected in wolfram["elements"].items():
        mode, mu = map(int, key.split("/"))
        actual = np.array(bundle.elements(mode, 4, mu))
        np.testing.assert_allclose(actual, expected, rtol=1e-13)
        # Fourteen stages also check the formulas beyond the symbolic range.
        r, l = bundle.elements(mode, 14, mu)
        s = 2j / mu
        z = 0
        for resistance, inductance in zip(r[::-1], l[::-1]):
            z = resistance + 1 / (1 / (s * inductance) + (1 / z if z else 0))
        assert z == pytest.approx(bundle.exact_impedance(mode, 2j, mu), rel=1e-12)


def test_bundle_matches_surface_solution():
    wolfram = load("mathematica.json")["matching"]
    record = load("python.json")
    assert record["matching"].keys() == wolfram.keys() and len(wolfram) == 9
    for key, rows in wolfram.items():
        name, omega = key.split("/")
        wires, s = bundle.CASES[name], 1j * float(omega)
        expected = matrix(rows)
        assert bundle.error(matrix(record["matching"][key]), expected) < 1e-6, key
        exact = bundle.admittance(wires, s, 12)
        assert bundle.error(exact, expected) < 1e-6, key
        np.testing.assert_allclose(exact, matrix(record["admittance"][key]["exact"]), rtol=1e-9)
        np.testing.assert_allclose(bundle.admittance(wires, s, 3, 4),
                                   matrix(record["admittance"][key]["ladder"]), rtol=1e-9)
        # Without the magnetization response, only nonmagnetic wires agree.
        plain = bundle.error(bundle.admittance(wires, s, 12, magnetization=False), expected)
        assert (plain < 1e-6) if name == "nonmagnetic" else (plain > 1e-2), key


def test_energy_is_positive_with_a_return():
    for wires in bundle.CASES.values():
        coupling = bundle.coupling(wires, 4)
        np.testing.assert_allclose(coupling, coupling.T, atol=1e-13)
        # Zero net current removes the dependence on the reference distance.
        inductance, resistance, incidence = bundle.network(wires, 4, 4)
        net = incidence[np.arange(len(wires)) * len(bundle.labels(4))].sum(axis=0)
        basis = np.linalg.svd(net[None])[2][1:].T
        assert np.linalg.eigvalsh(basis.T @ inductance @ basis).min() > 0
        assert np.linalg.eigvalsh(resistance).min() > 0


def test_paper_corrections():
    paper = load("mathematica.json")["paper"]
    for key in ("e0_boundary", "a1_corrected", "j2_corrected", "l1_r2_corrected", "h1_corrected"):
        assert paper[key] is True, key
    assert paper["printed_e0_r_right"] == [True, False, False, False]
    assert paper["printed_e0_l_right"] == [False] * 4
    assert paper["printed_h1_ratio_right"] == [True, False, False, False]
    assert [row[1] for row in paper["h1_ratio_copper"]] == [8, 32]


def test_topic():
    from cln_mcp_server import server

    answer = str(server.cln_knowledge("multiport", "wire_bundle"))
    for expected in ("SA-20-050", "mu_r - 1", "Do not copy", "33_round_wire_bundle.ipynb"):
        assert expected in answer
