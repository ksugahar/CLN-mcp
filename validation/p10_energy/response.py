"""Small matrix energy, shifted ladder, and expansion-moment fixture."""
import numpy as np
from cln.energy import physical_cln
from cln.ladder import ladder_impedance
from validation.cln3d.general_shape import TAU, moments


K = np.array([[4., 1.], [1., 3.]])
M = np.diag([3., 2.])
LOAD = np.array([1., 2.])
SHIFT = 0.5


class MatrixPort:
    """Supply the mixed validator with a two-dimensional exact port pencil."""
    na = 2
    np = 0

    def response(self, forcing, frequency):
        right = forcing[0] * LOAD + forcing[1:]
        field = np.linalg.solve(K + frequency * M, right)
        return field, M @ field

    def port(self, field):
        return LOAD @ field


def evaluate(shift=SHIFT):
    rc = physical_cln(K, M, LOAD, 2)
    pencil = K + shift * M
    current = np.linalg.solve(pencil, LOAD)
    cumulative = np.zeros_like(current)
    rl = []
    for _ in range(2):
        resistance = 1 / (current @ pencil @ current)
        cumulative += resistance * current
        inductance = cumulative @ M @ cumulative
        rl.append([float(resistance), float(inductance)])
        current -= np.linalg.solve(pencil, M @ cumulative) / inductance
    r, ell = np.array(rl).T
    impedance = ladder_impedance(
        {0: r[0], 2: r[1]}, {1: ell[0], 3: ell[1]}, 2, s0=shift
    )
    solution = np.linalg.solve(pencil, LOAD)
    coefficients = []
    for _ in range(4):
        coefficients.append(float(LOAD @ solution))
        solution = -np.linalg.solve(pencil, M @ solution)
    return {
        "rc": np.column_stack((rc.R, rc.C)).tolist(),
        "rl": rl,
        "at2": [float(np.real(rc.impedance(2))), float(impedance)],
        "moments": coefficients,
    }


def validator_impedance_coefficients():
    coefficients = moments(MatrixPort(), SHIFT, K, M, LOAD, 4)
    return [value * TAU**index
            for index, value in enumerate(coefficients["full_Z_coefficients"])]
