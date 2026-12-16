"""Axisymmetric, axially uniform Galerkin restriction of the cylinder A-T problem."""
import argparse
import json

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from analytic import ladders


def run(cells, order, stages, aspect):
    # For s = r², disk mass has measure π ds and axial A stiffness
    # has measure 4π s ds. The end-cap condition holds for axial A.
    points, weights = np.polynomial.legendre.leggauss(order + 1)
    points, weights = (points + 1) / 2, weights / 2
    coefficients = np.linalg.inv(np.polynomial.polynomial.polyvander(
        np.linspace(0, 1, order + 1), order
    ))
    basis = np.polynomial.polynomial.polyvander(points, order) @ coefficients
    gradient = np.polynomial.polynomial.polyvander(points, order - 1) @ (
        np.arange(1, order + 1)[:, None] * coefficients[1:]
    )
    mass = np.zeros((cells * order + 1,) * 2)
    stiffness = np.zeros_like(mass)
    local_mass = basis.T @ (weights[:, None] * basis) * np.pi / cells
    edges = np.linspace(0, 1, cells + 1)**2
    for cell, width in enumerate(np.diff(edges)):
        ix = slice(order * cell, order * (cell + 1) + 1)
        s = edges[cell] + width * points
        mass[ix, ix] += local_mass * (width * cells)
        stiffness[ix, ix] += (4 * np.pi / width) * gradient.T @ (
            (s * weights)[:, None] * gradient
        )
    interior = stiffness[:-1, :-1]
    factor = cho_factor(interior)
    mass_factor = cho_factor(mass)
    results = {}
    for route in ("physical", "reorthogonalized"):
        residuals_a = []

        class Capacity:
            def __matmul__(self, current):
                source = (mass @ current)[:-1]
                potential = cho_solve(factor, source)
                residual = np.linalg.norm(interior @ potential - source) / np.linalg.norm(source)
                if not np.isfinite(residual) or residual > 1e-6:
                    raise RuntimeError(f"Relative radial A solve residual {residual:.3e}")
                residuals_a.append(float(residual))
                return mass[:, :-1] @ potential * aspect

        r, c, _, residuals_t, seconds, orthogonality = ladders(
            mass * aspect, Capacity(), mass.sum(axis=1) * aspect,
            lambda source: cho_solve(mass_factor, source / aspect), stages, route,
        )
        results[route] = {
            "seconds": seconds,
            "a_solve_relative_residuals": residuals_a,
            "t_solve_relative_residuals": residuals_t,
            "stages": [
                {
                    "stage": i,
                    "resistance_relative_error": abs(np.pi * aspect / (ri * (2 * i - 1)) - 1),
                    "inductance_relative_error": abs(ci * 8 * np.pi * aspect * i - 1),
                    "K_orthogonality_defect": orthogonality[i - 1],
                }
                for i, (ri, ci) in enumerate(zip(r, c), 1)
            ],
        }
    return {"cells": cells, "order": order, "aspect": aspect, "routes": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cells", type=int)
    parser.add_argument("order", type=int)
    parser.add_argument("stages", type=int)
    parser.add_argument("aspect", type=float)
    print(json.dumps(run(**vars(parser.parse_args())), indent=2, allow_nan=False))
