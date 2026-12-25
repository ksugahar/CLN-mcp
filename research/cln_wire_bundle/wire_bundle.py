"""Parallel round wires as mode ladders joined by mutual inductances.

Dimensionless units: mu0 = 1 and lengths, conductivities and s are consistent.
A wire is (x, y, radius, relative permeability, conductivity).
"""
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from scipy.special import ive

CASES = {
    # Unequal copper wires without a symmetry plane, so sine modes are needed.
    "nonmagnetic": [(0., 0., 1., 1., 1.), (2.3, .4, 1.2, 1., .7), (.5, 2.4, .8, 1., 1.5)],
    "magnetic": [(0., 0., 1., 10., 1.), (2.3, .4, 1.2, 1., .7), (.5, 2.4, .8, 50., 1.5)],
    "four": [(0., 0., 1., 10., 1.), (2.2, 0., 1., 10., 1.),
             (0., 2.2, 1., 10., 1.), (2.2, 2.2, 1., 10., 1.)],
}
FREQUENCIES = (.1, 1., 10.)


def elements(mode, stages, permeability):
    """Unit radius and conductivity: resistances and inductances of one ladder.

    The first current density is 2 mu/(mu + 1) r**mode cos(mode theta), the
    static response to a unit applied field, or 1 for the net-current mode.
    """
    n = np.arange(stages)
    mu = permeability
    if mode == 0:
        return (2 * n + 1) / np.pi, mu / (8 * np.pi * (n + 1))
    p = mu + 1 + 2 * n * (n + mode + 1) / mode
    q = mu + 1 + 2 * (n + 1) * (n + mode + 2) / mode
    return ((mode + 1 + 2 * n) * p**2 / (2 * np.pi * mu**2),
            p * q / (8 * np.pi * mu * (2 * n + mode + 2)))


def exact_impedance(mode, u, permeability):
    """Unit radius and conductivity, with u = s mu sigma a**2."""
    z = np.sqrt(complex(u))
    ratio = z * ive(mode, z) / ive(mode + 1, z)
    if mode == 0:
        return ratio / (2 * np.pi)
    mu = permeability
    gain = 2 * mu / (mu + 1)
    return ((mu + 1) * mode * ratio + z * z) / (np.pi * mode * (mu + 1) * gain**2)


def labels(order):
    """Mode number and phase: cosine is 0 and sine is 1."""
    return [(0, 0)] + [(m, k) for m in range(1, order + 1) for k in (0, 1)]


def coupling(wires, order, magnetization=True):
    """Symmetric inductance matrix seen by the mode currents of all wires."""
    modes = labels(order)
    size = len(modes)
    transfer = np.zeros((len(wires) * size,) * 2)
    for i, (xi, yi, ai, *_) in enumerate(wires):
        for j, (xj, yj, aj, *_) in enumerate(wires):
            if i == j:
                continue
            d = complex(xi - xj, yi - yj)
            for row, (m, target) in enumerate(modes):
                for col, (n, source) in enumerate(modes):
                    if n == 0:
                        k = -np.log(abs(d)) if m == 0 else (-ai / d)**m / m
                    else:
                        k = comb(n + m - 1, m) * (-1)**m * ai**m * aj**n / d**(n + m)
                    if source:
                        k = 1j * k
                    k = complex(k)
                    transfer[i * size + row, j * size + col] = -k.imag if target else k.real
    moment, response, own = [], [], []
    for _, _, radius, mu, _ in wires:
        for m, _ in modes:
            moment.append(1 / (2 * np.pi * max(m, 1)))
            response.append(0. if m == 0 or not magnetization else (mu - 1) / (mu + 1))
            own.append(-np.log(radius) / (2 * np.pi) if m == 0 else 0.)
    incident = np.linalg.solve(np.eye(len(moment)) - transfer * response, transfer * moment)
    return incident + np.diag(own)


def network(wires, order, stages, magnetization=True):
    """Return inductance, resistance and incidence matrices of the bundle."""
    modes = labels(order)
    tails = np.triu(np.ones((stages, stages)))
    resistance, inductance = [], []
    for _, _, radius, mu, sigma in wires:
        for m, _ in modes:
            r, l = elements(m, stages, mu)
            resistance.append(tails.T @ (r[:, None] * tails) / (sigma * radius**2))
            inductance.append(np.diag(l))
    count = len(wires) * len(modes)
    incidence = np.kron(np.eye(count), np.ones(stages))
    external = coupling(wires, order, magnetization)
    return (block_diag(*inductance) + incidence.T @ external @ incidence,
            block_diag(*resistance), incidence)


def admittance(wires, s, order, stages=None, magnetization=True):
    """Per-unit-length admittance; no stage count selects the exact modes."""
    modes = labels(order)
    ports = np.arange(len(wires)) * len(modes)
    if stages:
        inductance, resistance, incidence = network(wires, order, stages, magnetization)
        incidence = incidence[ports]
        return incidence @ np.linalg.solve(s * inductance + resistance, incidence.T)
    z = [exact_impedance(m, s * mu * sigma * a * a, mu) / (sigma * a * a)
         for _, _, a, mu, sigma in wires for m, _ in modes]
    full = np.diag(z) + s * coupling(wires, order, magnetization)
    return np.linalg.inv(full)[np.ix_(ports, ports)]


def matching(wires, s, order):
    """Reference: match field and tangential field at points on every surface.

    It uses no translation formula, mode impedance or ladder.
    """
    modes = labels(order)
    size = len(modes)
    points = 4 * order + 8
    t = 2 * np.pi * (np.arange(points) + .5) / points
    count = len(wires)
    matrix = np.zeros((2 * count * points, 2 * count * size), complex)
    load = np.zeros((2 * count * points, count), complex)
    for i, (xi, yi, a, mu, sigma) in enumerate(wires):
        rows = slice(2 * i * points, (2 * i + 1) * points)
        slopes = slice((2 * i + 1) * points, (2 * i + 2) * points)
        z = np.sqrt(s * mu * sigma) * a
        load[rows, i] = -1 / s
        for col, (m, sine) in enumerate(modes):
            angle = np.sin(m * t) if sine else np.cos(m * t)
            matrix[rows, i * size + col] = -angle / s
            matrix[slopes, i * size + col] = -(m + z * ive(m + 1, z) / ive(m, z)) * angle / (s * mu)
        surface = complex(xi, yi) + a * np.exp(1j * t)
        for j, (xj, yj, aj, *_) in enumerate(wires):
            w = surface - complex(xj, yj)
            for col, (n, sine) in enumerate(modes):
                if n == 0:
                    value, slope = -np.log(abs(w)), -a * np.exp(1j * t) / w
                else:
                    value = (1j if sine else 1) * (aj / w)**n
                    slope = -n * value * a * np.exp(1j * t) / w
                column = (count + j) * size + col
                matrix[rows, column] = -value.real
                matrix[slopes, column] = -slope.real
    solution = np.linalg.lstsq(matrix, load, rcond=None)[0]
    return 2 * np.pi * solution[count * size::size]


def error(actual, expected):
    return float(np.linalg.norm(actual - expected) / np.linalg.norm(expected))


def pairs(matrix):
    return [[float(z.real), float(z.imag)] for z in np.ravel(matrix)]


def make_record():
    record = {"elements": {}, "admittance": {}, "matching": {}, "errors": {}}
    for m in range(5):
        for mu in (1, 10):
            record["elements"][f"{m}/{mu}"] = [list(map(float, e)) for e in elements(m, 6, mu)]
    for name, wires in CASES.items():
        for w in FREQUENCIES:
            key = f"{name}/{w:g}"
            s = 1j * w
            reference = matching(wires, s, 16)
            record["matching"][key] = pairs(reference)
            record["admittance"][key] = {
                "exact": pairs(admittance(wires, s, 12)),
                "ladder": pairs(admittance(wires, s, 3, 4))}
            record["errors"][key] = {
                "modes": [error(admittance(wires, s, n), reference) for n in (0, 1, 2, 3, 4, 8, 12, 16)],
                "stages": [error(admittance(wires, s, 12, k), reference) for k in (1, 2, 4, 6, 8)],
                "no_magnetization": error(admittance(wires, s, 12, magnetization=False), reference)}
    return record


if __name__ == "__main__":
    path = Path(__file__).with_name("python.json")
    path.write_text(json.dumps(make_record(), indent=1) + "\n", encoding="utf-8", newline="\n")
