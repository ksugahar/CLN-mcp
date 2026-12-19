"""Circular response and disk/tile spectral fixture."""
import math

import numpy as np
from scipy.integrate import quad
from scipy.special import jn_zeros


def evaluate(circle_at_hz, tau):
    a = 2

    def mode(x, y):
        return (2 / a) * (
            math.sin(math.pi*x/a) * math.sin(2*math.pi*y/a)
            - math.sin(2*math.pi*x/a) * math.sin(math.pi*y/a)
        )

    integral = quad(lambda x: quad(lambda y: mode(x, y), 0, x)[0], 0, a)[0]
    eigenvalue = 5*math.pi**2/a**2
    weight = integral**2
    circle = [1+0j, *(circle_at_hz(u/(2*math.pi*tau))/(1j*u) for u in (0.5, 2))]
    zeros = jn_zeros(0, 4)
    disk = np.column_stack((zeros**2, 4*math.pi/zeros**2))
    return {
        "circle": [[z.real, z.imag] for z in circle],
        "tile": [eigenvalue, weight, weight*math.exp(-eigenvalue/4)],
        "disk": disk.tolist(),
        "diskHeat": heat_content(disk),
    }


def heat_content(disk):
    terms = np.asarray(disk)
    return float(terms[:, 1] @ np.exp(-terms[:, 0]/4))
