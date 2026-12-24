"""P1 cylinder impedance and reduction on an inscribed polar mesh."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import factorized, spsolve
from scipy.special import ive


def mesh(nr, corrected):
    m = 4*nr
    theta = 2*np.pi*np.arange(m)/m
    radius = np.arange(1, nr+1)/nr
    scale = np.sqrt(2*np.pi/(m*np.sin(2*np.pi/m))) if corrected else 1
    points = np.vstack(([0, 0], (scale * radius[:, None, None] *
                                  np.column_stack((np.cos(theta), np.sin(theta)))).reshape(-1, 2)))
    ring = 1 + np.arange(nr*m).reshape(nr, m)
    nxt = np.roll(ring, -1, axis=1)
    triangles = np.vstack((
        np.column_stack((np.zeros(m, dtype=int), ring[0], nxt[0])),
        np.column_stack((ring[:-1].ravel(), ring[1:].ravel(), nxt[1:].ravel())),
        np.column_stack((ring[:-1].ravel(), nxt[1:].ravel(), nxt[:-1].ravel())),
    ))
    return points, triangles, 1+(nr-1)*m


def assemble(nr, corrected=False):
    points, triangles, interior = mesh(nr, corrected)
    vertices = points[triangles]
    edges = np.roll(vertices, 1, axis=1) - np.roll(vertices, -1, axis=1)
    area = abs(np.linalg.det(vertices[:, 1:] - vertices[:, :1]))/2
    stiffness = (edges @ edges.transpose(0, 2, 1))/(4*area[:, None, None])
    mass = area[:, None, None]*(np.ones((3, 3))+np.eye(3))/12
    rows = np.repeat(triangles, 3, axis=1).ravel()
    columns = np.tile(triangles, (1, 3)).ravel()
    shape = (len(points), len(points))
    k = coo_matrix((stiffness.ravel(), (rows, columns)), shape=shape).tocsc()
    m = coo_matrix((mass.ravel(), (rows, columns)), shape=shape).tocsc()
    load = np.asarray(m.sum(axis=1)).ravel()
    return k[:interior, :interior], m[:interior, :interior], load[:interior], load.sum()


def exact(u):
    if u == 0:
        return 1/np.pi
    z = np.sqrt(u)
    return z*ive(0, z)/(2*np.pi*ive(1, z))


def full(u, k, m, load, area):
    return 1/(area - u*(load @ spsolve(k + u*m, load)))


def coefficients(k, m, load, area, count=6):
    """Extract coefficients from the Taylor moments of the FE admittance."""
    invert = factorized(k)
    moments = [area]
    vector = invert(load)
    for _ in range(count - 1):
        moments.append(-load @ vector)
        vector = -invert(m @ vector)

    def reciprocal(series):
        result = []
        for j, _ in enumerate(series):
            result.append((int(j == 0) - sum(series[i]*result[j-i]
                                            for i in range(1, j+1)))/series[0])
        return result

    series = reciprocal(moments)
    elements = []
    while series:
        elements.append(series[0])
        series = reciprocal(series[1:])
    return moments, elements


def record(nr, corrected):
    matrices = assemble(nr, corrected)
    moments, elements = coefficients(*matrices)
    samples = np.geomspace(.01, 200, 32)
    errors = [full(u, *matrices) - exact(u) for u in samples]
    crossings = [brentq(lambda u: full(u, *matrices) - exact(u), a, b)
                 for a, b, ea, eb in zip(samples[:-1], samples[1:], errors[:-1], errors[1:])
                 if ea*eb < 0]
    values = []
    for u in (0., 1., 8., 40.):
        zh = full(u, *matrices)
        z = exact(u)
        cuts = []
        for count in (4, 5):
            value = elements[count-1]
            for coefficient in reversed(elements[:count-1]):
                value = coefficient + u/value
            cuts.append([float(value-zh), float(zh-z), float(value-z)])
        values.append([float(zh), float(z), cuts])
    return {"nr": nr, "corrected": corrected, "moments": moments, "elements": elements,
            "values": values, "crossings": crossings,
            "crossings_per_second": [u/(4*np.pi*1e-5) for u in crossings]}


if __name__ == "__main__":
    data = [record(nr, corrected) for nr in (10, 20, 40) for corrected in (False, True)]
    Path(__file__).with_name("fem_python.json").write_text(
        json.dumps(data, indent=2) + "\n", encoding="utf-8", newline="\n")
