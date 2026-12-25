"""Arrange the same linear snapshots in several ways and compare them with the CLN basis.

Half slab in linear elements. The response solves (K + s S) x = b and the DC state solves K x = b.
Everything runs in 80-digit arithmetic, so the remaining differences are not rounding.
"""
import json
from fractions import Fraction
from pathlib import Path

from mpmath import mp, mpf

mp.dps = 80
CELLS, MODES, SAMPLES = 8, 5, 5


def matrices(cells=CELLS):
    """Exact stiffness and mass matrices, with the field fixed to zero at the centre."""
    k = [[Fraction(0)] * cells for _ in range(cells)]
    m = [[Fraction(0)] * cells for _ in range(cells)]
    for node in range(cells):
        last = node == cells - 1
        k[node][node] = Fraction(cells if last else 2 * cells)
        m[node][node] = Fraction(2 if last else 4, 6 * cells)
        if not last:
            k[node][node + 1] = k[node + 1][node] = Fraction(-cells)
            m[node][node + 1] = m[node + 1][node] = Fraction(1, 6 * cells)
    return k, m


def solve(matrix, right):
    rows = [list(row) + [value] for row, value in zip(matrix, right)]
    n = len(rows)
    for i in range(n):
        pivot = max(range(i, n), key=lambda r: abs(rows[r][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        for r in range(i + 1, n):
            factor = rows[r][i] / rows[i][i]
            rows[r] = [a - factor * c for a, c in zip(rows[r], rows[i])]
    out = [0] * n
    for i in reversed(range(n)):
        out[i] = (rows[i][n] - sum(rows[i][j] * out[j] for j in range(i + 1, n))) / rows[i][i]
    return out


def apply(matrix, x):
    return [sum(a * c for a, c in zip(row, x)) for row in matrix]


def dot(x, y):
    return sum(a * c for a, c in zip(x, y))


def exact_vectors(count):
    """x0 = K^-1 b and x_{j+1} = K^-1 S x_j / tau, tau = mean time constant of x0."""
    k, s = matrices()
    x = [solve(k, [Fraction(0)] * (CELLS - 1) + [Fraction(1)])]
    tau = dot(x[0], apply(s, x[0])) / dot(x[0], apply(k, x[0]))
    for _ in range(count - 1):
        x.append([v / tau for v in solve(k, apply(s, x[-1]))])
    return x, tau


def field_ladder(stages):
    """Fields of the Cauer recursion, before normalization, in exact arithmetic."""
    # The names are those of the ladder elements: K gives the inductance, S the loss term.
    k, s = matrices()
    h = solve(k, [Fraction(0)] * (CELLS - 1) + [Fraction(1)])
    e, fields = [Fraction(0)] * CELLS, []
    for _ in range(stages):
        fields.append(h)
        if len(fields) == stages:
            return fields
        inductance = dot(h, apply(k, h))
        e = [a + c / inductance for a, c in zip(e, h)]
        loss = dot(e, apply(s, e))
        if loss == 0:
            break
        h = [a - c / loss for a, c in zip(h, solve(k, apply(s, e)))]
        if not any(h):
            break
    raise ValueError(f"the ladder ends after {len(fields)} stages")


def ladder_numbers(count):
    """c1, c2, ... of Y(s)/Y(0) = 1/(1 + c1 s/(1 + c2 s/(1 + ...))), two exact routes."""
    k, _ = matrices()
    x, _ = exact_vectors(count + 1)
    kx = [apply(k, v) for v in x]
    moments = [(-1)**j * dot(x[j // 2], kx[j - j // 2]) / dot(x[0], kx[0]) for j in range(count + 1)]
    numerator, denominator, euclid = [Fraction(1)] + [Fraction(0)] * count, list(moments), []
    for _ in range(count):                      # divide, keep the remainder, swap
        quotient = numerator[0] / denominator[0]
        rest = [a - quotient * c for a, c in zip(numerator, denominator)][1:] + [Fraction(0)]
        euclid.append(rest[0] / denominator[0])
        numerator, denominator = denominator, [r / euclid[-1] for r in rest]
    # Monic Lanczos: alpha_n = c_{2n-1} + c_{2n-2}, beta_n = c_{2n-1} c_{2n}
    lanczos, p, before, beta = [], x[0], [Fraction(0)] * CELLS, Fraction(0)
    _, s = matrices()
    _, tau = exact_vectors(1)
    while len(lanczos) < count:
        ap = [v / tau for v in solve(k, apply(s, p))]
        alpha = dot(p, apply(k, ap)) / dot(p, apply(k, p))
        lanczos.append(alpha - (lanczos[-1] if lanczos else 0))
        following = [a - alpha * c - beta * d for a, c, d in zip(ap, p, before)]
        beta = dot(following, apply(k, following)) / dot(p, apply(k, p))
        if len(lanczos) < count:
            lanczos.append(beta / lanczos[-1])
        before, p = p, following
    return euclid, lanczos


class Space:
    """Snapshots in coordinates where the energy product is the ordinary product."""

    def __init__(self, euclidean=False):
        k, s = matrices()
        number = lambda q: mpf(q.numerator) / q.denominator
        self.k = mp.matrix([[number(v) for v in row] for row in k])
        s = mp.matrix([[number(v) for v in row] for row in s])
        root = mp.eye(CELLS) if euclidean else mp.cholesky(self.k).T
        x, tau = exact_vectors(MODES + 2)
        self.pencil = mp.inverse(self.k) * s / number(tau)
        self.root = root
        self.x = [root * mp.matrix([number(v) for v in vector]) for vector in x]
        self.cln = [root * mp.matrix([number(v) for v in f]) for f in field_ladder(MODES)]
        self.cln = [f / mp.norm(f) for f in self.cln]
        self.x0 = mp.matrix([number(v) for v in x[0]])

    def band(self, top):
        """DC state, then real and imaginary parts at omega tau = top (j/n)^2."""
        columns = [self.x[0]]
        for j in range(1, SAMPLES + 1):
            theta = mpf(top) * mpf(j * j) / SAMPLES**2
            real = mp.lu_solve(mp.eye(CELLS) + theta**2 * self.pencil * self.pencil, self.x0)
            columns += [self.root * real, self.root * (-theta * (self.pencil * real))]
        return columns


def gram_schmidt(columns, count=MODES):
    basis = []
    for x in columns:
        for _ in range(2):
            for q in basis:
                x = x - q * mp.fdot(q, x)
        basis.append(x / mp.norm(x))
        if len(basis) == count:
            return basis
    raise ValueError(f"only {len(basis)} vectors for {count} modes")


def svd(columns, count=MODES):
    x = mp.matrix(CELLS, len(columns))
    for j, column in enumerate(columns):
        x[:, j] = column
    values, vectors = mp.eigsy(x * x.T)
    order = sorted(range(CELLS), key=lambda i: -values[i])
    return [vectors[:, i] for i in order[:count]], [values[i] for i in order]


def greedy(columns, count=MODES):
    rest, basis, picks = list(columns), [], []
    while len(basis) < count:
        j = max(range(len(rest)), key=lambda i: mp.norm(rest[i]))
        q = rest[j] / mp.norm(rest[j])
        for b in basis:
            q = q - b * mp.fdot(b, q)
        q = q / mp.norm(q)
        basis.append(q)
        picks.append(j)
        rest = [r - q * mp.fdot(q, r) for r in rest]
        rest = [r - q * mp.fdot(q, r) for r in rest]
    return basis, picks


def mode_sines(basis, reference):
    """Sine between mode k and CLN vector k."""
    return [mp.norm(b - r * mp.fdot(r, b)) for b, r in zip(basis, reference)]


def space_sines(basis, reference):
    """Sine of the largest angle between the spaces of the first n vectors."""
    out = []
    for n in range(1, len(basis) + 1):
        rest = mp.matrix(CELLS, n)
        for j in range(n):
            v = basis[j]
            for r in reference[:n]:
                v = v - r * mp.fdot(r, basis[j])
            rest[:, j] = v
        out.append(mp.sqrt(max(0, *mp.eigsy(rest.T * rest, eigvals_only=True))))
    return out


def first_mode_prediction(space, top):
    """Leading-order tilt of the first SVD mode away from the DC state."""
    size = mp.norm(space.x[0])
    q = space.x[0] / size
    a, b = space.x[1], space.x[2]
    tilt = a * (mp.fdot(q, a) / size) - b
    tilt = tilt - q * mp.fdot(q, tilt)
    total = sum((mpf(top) * mpf(j * j) / SAMPLES**2)**2 for j in range(1, SAMPLES + 1))
    return total / (SAMPLES + 1) * mp.norm(tilt) / size


def snapshot_residual(space, top):
    """Largest residual of (K + j omega S) x = b, which also fixes the sign of the imaginary part."""
    k, s = matrices()
    _, tau = exact_vectors(1)
    number = lambda q: mpf(q.numerator) / q.denominator
    columns, back, worst = space.band(top), mp.inverse(space.root), mpf(0)
    for j in range(1, SAMPLES + 1):
        omega = mpf(top) * mpf(j * j) / SAMPLES**2 / number(tau)
        x = back * (columns[2 * j - 1] + mp.mpc(0, 1) * columns[2 * j])
        for i in range(CELLS):
            row = sum((number(k[i][m]) + mp.mpc(0, 1) * omega * number(s[i][m])) * x[m] for m in range(CELLS))
            worst = max(worst, abs(row - (i == CELLS - 1)))
    return worst


def unit(columns):
    return [c / mp.norm(c) for c in columns]


def record():
    space = Space()
    text = lambda values: [mp.nstr(v, 20) for v in values]
    result = {"cells": CELLS, "samples": SAMPLES}
    result["derivatives_in_order"] = text(mode_sines(gram_schmidt(space.x[:MODES]), space.cln))
    basis, _ = svd(space.x[:MODES])
    result["derivatives_svd"] = {"mode": text(mode_sines(basis, space.cln)),
                                 "space": text(space_sines(basis, space.cln))}
    result["derivatives_reversed"] = text(space_sines(gram_schmidt(space.x[:MODES][::-1]), space.cln))
    result["band"] = {}
    for top in ("1e-3", "1e-2", "1e-1", "1", "10"):
        columns = space.band(top)
        basis, values = svd(columns)
        lost = []
        for n in (1, 2, 3):
            rest = 0
            for c in columns:
                for q in basis[:n]:
                    c = c - q * mp.fdot(q, c)
                rest += mp.fdot(c, c)
            lost.append(rest / sum(values[n:]) - 1)
        scaled, _ = svd(unit(columns))
        chosen, picks = greedy(columns)
        result["band"][top] = {
            "svd_mode": text(mode_sines(basis, space.cln)), "svd_space": text(space_sines(basis, space.cln)),
            "sigma_squared": text([v / values[0] for v in values[:MODES]]),
            "lost_energy_minus_tail": max(abs(float(v)) for v in lost),
            "snapshot_residual": float(snapshot_residual(space, top)),
            "first_mode_prediction": mp.nstr(first_mode_prediction(space, top), 20),
            "equal_length_mode": text(mode_sines(scaled, space.cln)),
            "equal_length_space": text(space_sines(scaled, space.cln)),
            "greedy_mode": text(mode_sines(chosen, space.cln)),
            "greedy_space": text(space_sines(chosen, space.cln)), "greedy_picks": picks}
    euclid, lanczos = ladder_numbers(2 * MODES - 1)
    result["ladder_euclid"], result["ladder_lanczos"] = [str(v) for v in euclid], [str(v) for v in lanczos]
    wrong = Space(euclidean=True)
    result["mutation_plain_inner_product"] = text(mode_sines(svd(wrong.band("1e-3"))[0], wrong.cln))
    return result


if __name__ == "__main__":
    data = record()
    Path(__file__).with_name("python.json").write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8", newline="\n")
    for key, value in data.items():
        if key != "band":
            print(key, value)
    for top, row in data["band"].items():
        print("\nomega tau <=", top)
        for key, value in row.items():
            print(f"  {key:24s}", [f"{float(v):.2e}" for v in value] if isinstance(value, list) else value)
