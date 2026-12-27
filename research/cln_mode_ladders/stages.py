"""Unit half-slab. Taylor shooting for the two dual shifted circuits."""
import json
from pathlib import Path

import mpmath as mp


def increment(b, t, odd, method, initial):
    """Solve f' = t g + b, g' = f with f(1) prescribed."""
    def shoot(seed):
        f, g = mp.matrix(len(b), 1), mp.matrix(len(b), 1)
        (g if odd else f)[0] = seed
        if method == "EH":
            for k in range(1, len(b)):
                f[k] = (t*g[k-1] + b[k-1])/k
                g[k] = f[k-1]/k
        else:
            # f'' - t f = b' or g'' - t g = b
            y = f if method == "f" else g
            y[1] = t*g[0] + b[0] if method == "f" else f[0]
            for k in range(2, len(b)):
                source = (k-1)*b[k-1] if method == "f" else b[k-2]
                y[k] = (t*y[k-2] + source)/(k*(k-1))
            for k in range(1, len(b)):
                if method == "f":
                    g[k-1] = (k*f[k]-b[k-1])/t
                else:
                    f[k-1] = k*g[k]
        return f, g

    f, g = shoot(0)
    a, c = shoot(1)
    weight = (int(initial)-mp.fsum(f))/mp.fsum(a-f)
    return f + weight*(a-f), g + weight*(c-g)


def pairs(kind, odd_e, method="EH", t=4, count=3):
    """Return primary, scaled auxiliary, companion and fraction coefficients."""
    t = mp.mpf(t)
    f = g = h = b = mp.matrix(64, 1)

    def square(y):
        terms = [(i, a) for i, a in enumerate(y) if a]
        return mp.fsum(a*c/(i+j+1) for i, a in terms for j, c in terms)

    for i in range(count):
        df, dg = increment(b, t, odd_e ^ (kind == 1), method, i == 0)
        f, g = f+df, g+dg
        a = 1/(square(f) + t*square(g))
        h = h + a*g
        c = 1/square(h)
        yield f, g, h, a, c
        b = c*h


def tiles(kind, coefficients, u, t):
    """Series and shunt areas at unit current. Return magnetic sensitivity too."""
    branches = []
    for i, a in enumerate(coefficients):
        series = (i % 2 == 0) == (kind != 1)
        if series:
            z = a/(1-t/u) if kind == 1 else a
            slope = -t/(u-t) if kind == 1 else 0
        else:
            z = (u-t if kind == 2 else u)/a
            slope = u/(u-t) if kind == 2 else 1
        branches.append((series, z, slope))
    admittance = mp.mpf(0)
    tails = []
    for series, z, _ in reversed(branches):
        if series:
            admittance = 1/(z + (1/admittance if admittance else 0))
        else:
            admittance += 1/z
        tails.append(1/admittance)
    current = mp.mpf(1)
    r = l = magnetic = 0
    for (series, z, slope), tail in zip(branches, reversed(tails)):
        branch = current if series else current*tail/z
        area = branch**2*z
        magnetic += slope*area
        if series:
            r += area
        else:
            l += area
            current -= branch
    return [r, l, magnetic]


def slab_fe(u, cells=4):
    """P1 Neumann compliance times u, and derivative by a mass product."""
    matrix = mp.matrix(cells+1)
    mass = mp.matrix(cells+1)
    for k in range(cells):
        for i in range(2):
            for j in range(2):
                mass[k+i, k+j] += mp.mpf(1+(i == j))/(6*cells)
                matrix[k+i, k+j] += cells*(-1)**(i+j)
    load = mp.matrix(cells+1, 1)
    load[cells] = 1
    y = mp.lu_solve(matrix+u*mass, load)
    return u*y[cells], y[cells]-u*mp.fdot(y, mass*y)


def record():
    with mp.workdps(80):
        data = {}
        for kind in (1, 2):
            for parity in ("E", "H"):
                rows = []
                for f, g, h, a, c in pairs(kind, parity == "H"):
                    rows.append([a, c, *(mp.polyval(list(y)[::-1], mp.mpf(".5"))
                                          for y in (f, g, h))])
                data[parity+str(kind)] = rows
                data["tiles"+parity+str(kind)] = tiles(
                    kind, [x for row in rows for x in row[:2]], mp.mpf(8), 4)
        data["ordinary"] = tiles(0, [1, 3, 5, 7, 9, 11], mp.mpf(8), 0)
        z, slope = slab_fe(4)
        data["fe"] = [[u, slab_fe(u)[0], z, z+(u-4)*slope] for u in (2, 4, 8)]
        data["crossing"] = mp.findroot(lambda u: z-mp.sqrt(u)*mp.coth(mp.sqrt(u)), 4)
        return data


if __name__ == "__main__":
    path = Path(__file__).with_name("stages_python.json")
    path.write_text(json.dumps(record(), default=float, indent=2)+"\n", newline="\n")
