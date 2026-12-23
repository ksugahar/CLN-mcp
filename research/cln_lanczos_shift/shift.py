"""Regenerate the Python record for the shifted Lanczos examples."""

from dataclasses import dataclass
from fractions import Fraction as Q
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import jn_zeros, jv


@dataclass(frozen=True)
class Gaussian:
    """A number in Q(i), for the small exact diagonal pencil."""
    real: Q = Q(0)
    imag: Q = Q(0)

    def __add__(self, other):
        return Gaussian(self.real + other.real, self.imag + other.imag)

    def __sub__(self, other):
        return Gaussian(self.real - other.real, self.imag - other.imag)

    def __mul__(self, other):
        return Gaussian(self.real * other.real - self.imag * other.imag,
                        self.real * other.imag + self.imag * other.real)

    def __truediv__(self, other):
        norm = other.real**2 + other.imag**2
        product = self * other.conjugate()
        return Gaussian(product.real / norm, product.imag / norm)

    def conjugate(self):
        return Gaussian(self.real, -self.imag)

    def pair(self):
        return [str(self.real), str(self.imag)]


ZERO, ONE = Gaussian(), Gaussian(Q(1))
SHIFTS = (0, 20, 20j, 50j, 15 + 15j)
PROJECTION_SHIFTS = (0, 20j, 50j, 100j, 20, 50, 100)


def dot(left, right, conjugated=False):
    if conjugated:
        left = [value.conjugate() for value in left]
    return sum((x * y for x, y in zip(left, right, strict=True)), ZERO)


def exact_pencil(shift, mutation=None):
    """Check both projected forms and six admittance coefficients with exact arithmetic."""
    poles = [Gaussian(Q(k)) + shift for k in (1, 2, 4, 7, 11)]
    drive = [Gaussian(Q(k)) for k in (1, 2, 1, 3, 2)]
    old = [ZERO] * 5
    current = drive
    increments, currents, vectors, rs, ls = [], [], [], [], []
    for _ in range(3):
        resistance = ONE / dot(current, current, mutation == "conjugate")
        delta = [resistance * j / b for j, b in zip(current, poles)]
        field = [a + d for a, d in zip(old, delta)]
        weighted = [b * a for b, a in zip(poles, field)]
        inductance = dot(field, weighted, mutation == "conjugate")
        currents.append([resistance * j for j in current])
        increments.append(delta)
        vectors.append(field)
        rs.append(resistance)
        ls.append(inductance)
        current = [j - a / inductance for j, a in zip(current, field)]
        old = field

    diagonal = [[rs[i] if i == j else ZERO for j in range(3)] for i in range(3)]
    mesh = [[ZERO] * 3 for _ in range(3)]
    for i, value in enumerate(ls):
        mesh[i][i] = mesh[i][i] + value
        if i + 1 < 3:
            mesh[i + 1][i + 1] = mesh[i + 1][i + 1] + value
            off = ls[i + 1] if mutation == "index" else value
            mesh[i][i + 1] = mesh[i + 1][i] = ZERO - off

    b_form = [[dot(row, [b * a for b, a in zip(poles, col)])
               for col in increments] for row in currents]
    n_form = [[dot(row, col) for col in increments] for row in currents]
    assert b_form == diagonal
    assert n_form == mesh

    operator = [ONE / b for b in poles]
    snapshots = [drive]
    for _ in range(5):
        snapshots.append([t * v for t, v in zip(operator, snapshots[-1])])
    reduced = [ONE / rs[0], ZERO, ZERO]
    moments = [reduced[0]]
    sign = ONE
    for degree in range(1, 6):
        sign = ZERO - sign
        q_sign = ZERO - ONE if mutation == "shift" else ONE
        reduced = [(ZERO - q_sign * dot(row, reduced)) / r
                   for row, r in zip(mesh, rs)]
        expected = sign * dot(drive, snapshots[degree])
        assert reduced[0] == expected
        moments.append(reduced[0])

    orthogonal = []
    for seed in snapshots[1:4]:
        vector = seed[:]
        for previous in orthogonal:
            coefficient = dot(previous, vector, True) / dot(previous, previous, True)
            vector = [v - coefficient * p for v, p in zip(vector, previous)]
        orthogonal.append(vector)
    offband = dot(orthogonal[0], [a * b for a, b in zip(operator, orthogonal[2])], True)
    assert (offband != ZERO) == (shift.imag != 0)

    return {
        "rs": [value.pair() for value in rs],
        "ls": [value.pair() for value in ls],
        "moments": [value.pair() for value in moments],
        "arnoldi_offband": offband.pair(),
    }


def exact_breakdown():
    # Q(i/sqrt(3)) embeds in matrices over Q(i) after adjoining sqrt(3).
    # Use w = B^-1 u written as real part plus t times a rational vector,
    # with t=i/sqrt(3) and t^2=-1/3.
    real = [Q(-3, 4), Q(0), Q(3, 4)]
    scaled_imag = [Q(-3, 4), Q(-3), Q(-3, 4)]
    assert sum(real) == 0 and sum(scaled_imag) != 0
    assert sum(x * y for x, y in zip(real, scaled_imag)) == 0
    gram = sum(x*x - y*y/3 for x, y in zip(real, scaled_imag))
    assert gram == -sum(scaled_imag)**2 / 9
    # At w0^2=2+d, the numerator of the sum of the three inverses
    # is 3*d^2-1 and none of the denominators vanishes for d^2=1/3.
    assert 3 * Q(1, 3) - 1 == 0 and Q(1, 3) not in (0, 1)
    return {"j1_norm": "0", "wave_displacement_squared": "1/3"}


def wire_impedance(s):
    x = np.sqrt(-np.asarray(s, dtype=complex))
    if x.ndim == 0 and x == 0:
        return 1 / np.pi
    return x * jv(0, x) / (2 * np.pi * jv(1, x))


def polynomial(coefficients, x):
    value = 0
    for coefficient in reversed(coefficients):
        value = coefficient + x * value
    return value


def wire_elements(shift):
    """Extract the four pairs by formal inversion of the impedance series."""
    with mp.workdps(55):
        def normalized_impedance(s):
            # Entire numerator and denominator also handle s=0.
            return mp.hyp0f1(1, s/4) / mp.hyp0f1(2, s/4)

        series = mp.taylor(normalized_impedance, mp.mpc(shift), 7)
        elements = []
        for _ in range(4):
            resistance, inductance = series[:2]
            elements.append((complex(resistance / mp.pi), complex(inductance / mp.pi)))
            if len(series) > 2:
                regular = series[1:]
                inverse = mp.taylor(lambda q: 1/polynomial(regular, q), 0, len(regular)-1)
                tail = inverse[1:]
                series = mp.taylor(lambda q: 1/polynomial(tail, q), 0, len(tail)-1)
    return elements


def ladder_response(s, shift, elements):
    q = s - shift
    resistance, inductance = elements[-1]
    response = resistance + q * inductance
    for resistance, inductance in reversed(elements[:-1]):
        branch = q * inductance
        response = resistance + branch * response / (branch + response)
    return response


def projected_wire(shift, s, eigenvalues):
    """Project the original 400-mode wire admittance, retaining four real states."""
    f = np.sqrt(4 * np.pi / eigenvalues)
    inverse = 1 / (eigenvalues + shift)
    powers = 2 if complex(shift).imag else 4
    snapshots = np.column_stack([f * inverse**k for k in range(1, powers + 1)])
    if complex(shift).imag:
        snapshots = np.column_stack((snapshots.real, snapshots.imag))
    basis, _ = np.linalg.qr(snapshots)
    poles, modes = np.linalg.eigh(basis.T @ (eigenvalues[:, None] * basis))
    weights = (modes.T @ (basis.T @ f))**2
    return 1 / (f @ f - s * np.sum(weights / (s[..., None] + poles), axis=-1))


def band():
    return 10.0**np.linspace(-2, 2.5, 501)


def build_record():
    frequencies = band()
    s = 1j * frequencies
    reference = wire_impedance(s)
    wire = []
    for shift in SHIFTS:
        elements = wire_elements(shift)
        approximation = ladder_response(s, shift, elements)
        pos, neg = [ladder_response(point, shift, elements) for point in (10j, -10j)]
        wire.append({
            "elements": [[[v.real, v.imag] for v in pair] for pair in elements],
            "max_error": float(np.max(np.abs(approximation / reference - 1))),
            "realness_defect": abs(neg - pos.conjugate()) / abs(pos),
        })

    eigenvalues = jn_zeros(0, 400)**2
    modal_reference = 1 / np.sum(4 * np.pi / (s[:, None] + eigenvalues), axis=1)
    return {
        "exact": [exact_pencil(shift) for shift in (Gaussian(Q(2)), Gaussian(Q(2), Q(1)))],
        "breakdown": exact_breakdown(),
        "wire": wire,
        "projection": [float(np.max(np.abs(projected_wire(shift, s, eigenvalues)
                                           / modal_reference - 1)))
                       for shift in PROJECTION_SHIFTS],
    }


if __name__ == "__main__":
    path = Path(__file__).with_name("python.json")
    path.write_text(json.dumps(build_record(), indent=2) + "\n", encoding="utf-8", newline="\n")
