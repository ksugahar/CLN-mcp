"""Exact small-pencil port controls used by the paired-record test."""

from fractions import Fraction


K = ((4, 1, 1), (1, 3, 1), (1, 1, 2))
N = (1, 2, 3)


def reaction(s):
    """Evaluate the boundary Schur complement by two-by-two elimination."""
    m11 = K[1][1] + s * N[1]
    m22 = K[2][2] + s * N[2]
    m12 = K[1][2]
    b1, b2 = K[0][1:]
    denominator = m11 * m22 - m12**2
    interior = (
        Fraction(m12 * b2 - m22 * b1, denominator),
        Fraction(m12 * b1 - m11 * b2, denominator),
    )
    return K[0][0] + s * N[0] + b1 * interior[0] + b2 * interior[1], interior


def two_port(p=(1, 0), q=(1, 2)):
    """Form the transfer using the two scalar diagonal pencil entries at s=1."""
    return [
        [
            str(Fraction(left[0] * right[0], 3) + Fraction(left[1] * right[1], 5))
            for right in (p, q)
        ]
        for left in (p, q)
    ]


def evaluate():
    c, interior = reaction(0)
    boundary = []
    for s in (1, 2, 3):
        reaction_s, _ = reaction(s)
        y = reaction_s / s
        boundary.append({"s": s, "values": [str(y), str(y - c / s), str(1 / y)]})
    return {
        "boundary": boundary,
        "staticEnergy": str(c),
        "lift": ["1", *map(str, interior)],
        "twoPort": two_port(),
    }
