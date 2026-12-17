"""Aggregate the Wolfram FEM exports and independently check one mesh in NGSolve."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import jn_zeros

TIMES = np.geomspace(0.001, 1, 25)


def ladder(nodes, weights):
    """Gragg–Harrod rkpw squared Givens updates, followed by Jacobi pivots."""
    diag = np.zeros(3)
    beta2 = np.zeros(3)
    for i, (x, carry) in enumerate(zip(nodes, weights, strict=True)):
        if i < 3:
            diag[i] = x
        cosine, sine, shift = 1.0, 0.0, 0.0
        for j in range(min(i + 1, 3)):
            old_beta = beta2[j]
            rho = old_beta + carry
            beta2[j] = cosine * rho
            old_sine, old_shift = sine, shift
            cosine, sine = (old_beta / rho, carry / rho) if rho else (1.0, 0.0)
            shift = sine * (diag[j] - x) - cosine * old_shift
            diag[j] += old_shift - shift
            carry = shift**2 / sine if carry else old_sine * old_beta
    r, pivot = 1 / beta2[0], diag[0]
    rows = [[r, r * pivot]]
    for j in range(1, 3):
        r *= pivot**2 / beta2[j]
        pivot = diag[j] - beta2[j] / pivot
        rows.append([r, r * pivot])
    return rows


def moment_ladder(moments):
    """Three Stieltjes stages from moments zero through five."""
    moments = np.asarray(moments[:6])
    q = moments[1:] / moments[:-1]
    r = 1 / moments[0]
    e = np.zeros(5)
    rows = []
    for j in range(3):
        rows.append([r, r * q[0]])
        if j < 2:
            e = np.diff(q) + e[1:len(q)]
            r *= q[0] / e[0]
            q = q[1:-1] * e[1:] / e[:-1]
    return rows


def ngsolve_check(mesh, reference):
    from netgen.meshing import Element1D, Element2D, Mesh, MeshPoint, Pnt
    from ngsolve import BilinearForm, H1, LinearForm, Mesh as NGMesh, SetNumThreads, dx, grad
    from collections import Counter

    SetNumThreads(4)
    raw = Mesh(dim=2)
    raw.SetMaterial(1, "domain")
    raw.SetBCName(0, "boundary")
    ids = [raw.Add(MeshPoint(Pnt(x, y, 0))) for x, y in mesh["points"]]
    edges = Counter()
    for triangle in mesh["triangles"]:
        raw.Add(Element2D(1, [ids[i-1] for i in triangle]))
        for a, b in zip(triangle, triangle[1:] + triangle[:1]):
            edges[tuple(sorted((a,b)))] += 1
    for (a, b), count in edges.items():
        if count == 1:
            raw.Add(Element1D([ids[a-1], ids[b-1]], index=1))
    space = H1(NGMesh(raw), order=1, dirichlet="boundary")
    u, v = space.TnT()
    k = BilinearForm(grad(u)*grad(v)*dx).Assemble()
    m = BilinearForm(u*v*dx).Assemble()
    load = LinearForm(v*dx).Assemble()
    free = np.flatnonzero(list(space.FreeDofs()))
    subset = np.ix_(free, free)
    vals, vecs = eigh(k.mat.ToDense().NumPy()[subset], m.mat.ToDense().NumPy()[subset],
                      subset_by_index=(0, 4))
    g = (load.vec.FV().NumPy()[free] @ vecs)**2
    return {"lambda": vals.tolist(), "g": g.tolist(),
            "max_lambda_error": max(abs(vals - reference["lambda"][:5])),
            "max_g_error": max(abs(g - reference["g"][:5]))}


def polygon_heat(area, perimeter, angles):
    def corner(angle):
        if abs(angle - np.pi) < 1e-14:
            return 0.
        return 4 * quad(lambda x: np.sinh((np.pi-angle)*x) /
                        (np.sinh(np.pi*x)*np.cosh(angle*x)), 0, 60)[0]
    coefficient = sum(map(corner, angles))
    return coefficient, area - 2*perimeter*np.sqrt(TIMES/np.pi) + coefficient*TIMES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = {}
    for path in sorted(args.raw.glob("*-*-*.json")):
        row = json.loads(path.read_text())
        rows.setdefault(row["name"], {})[f'{row["n"]}-{row["order"]}'] = row
    for i, part in enumerate(("square", "rect"), 1):
        rows[f"chapman{i}"] = {}
        for mesh, a in rows["square" if i == 1 else "chapman_rect"].items():
            b = rows[f"chapman_tri{i}"][mesh]
            modes = sorted(zip(a["lambda"]+b["lambda"], a["g"]+b["g"], strict=True))
            rows[f"chapman{i}"][mesh] = {
                "lambda": [x for x, _ in modes], "g": [w for _, w in modes],
                "area": a["area"]+b["area"],
                **{k: list(np.add(a[k], b[k])) for k in
                   ("moments", "spectral_moments", "heat", "heat_tail_bound")},
            }

    for series in rows.values():
        for row in series.values():
            row["foster_ladder"] = ladder(1/np.array(row["lambda"]), row["g"])
            row["direct_ladder"] = moment_ladder([row["area"], *row["moments"]])

    roots = jn_zeros(0, 5000)
    n = np.arange(1, 402, 2)
    products = n[:, None]*n
    ga = 64/(np.pi**4 * products**2)
    la = np.pi**2*(n[:, None]**2 + n**2)
    controls = {
        "disk": {"lambda_radial": (roots[:5]**2).tolist(),
                 "g_radial": (4*np.pi/roots[:5]**2).tolist(),
                 "moments": [sum(4*np.pi/roots**(2*j+2)) for j in range(1,7)],
                 "heat": [sum(4*np.pi/roots**2*np.exp(-t*roots**2)) for t in TIMES]},
        "square": {"lambda_first": 2*np.pi**2, "g_first": 64/np.pi**4,
                   "moments": [float(np.sum(ga/la**j)) for j in range(1,7)],
                   "heat": [float(np.sum(ga*np.exp(-t*la))) for t in TIMES]},
    }
    quarter = np.pi/4
    gww_angles = [1,1,2,2,3,3,6,6]
    gww_perimeter = 12 + 6*np.sqrt(2)
    geometries = {"gww1": (14, gww_perimeter, gww_angles),
                  "gww2": (14, gww_perimeter, gww_angles),
                  "square": (1, 4, [2]*4),
                  "chapman1": (3, 8+2*np.sqrt(2), [2]*5+[1]*2),
                  "chapman2": (3, 8+2*np.sqrt(2), [2]*5+[1]*2)}
    asymptotics = {"disk": {"heat": (np.pi - 4*np.sqrt(np.pi*TIMES) + np.pi*TIMES).tolist()}}
    for name, (area, perimeter, angles) in geometries.items():
        coeff, heat = polygon_heat(area, perimeter, np.asarray(angles)*quarter)
        asymptotics[name] = {"area": area, "perimeter": perimeter, "corner_coefficient": coeff,
                            "heat": heat.tolist()}
    check = ngsolve_check(json.loads((args.raw/"mesh.json").read_text()), rows["gww1"]["4-1"])
    args.output.write_text(json.dumps({"times": TIMES.tolist(), "cases": rows, "controls": controls,
                                       "small_time": asymptotics, "ngsolve": check},
                                      indent=2, allow_nan=False)+"\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
