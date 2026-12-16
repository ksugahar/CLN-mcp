"""Compare CLN ladder elements of the normalized half-slab."""
import json
import platform
from time import perf_counter

import numpy as np
import scipy
from scipy.linalg import cho_factor, cho_solve


def slab_pencil(cells, order):
    """Assemble nodal Lagrange elements with H(0)=0 and H'(1)=1."""
    points, weights = np.polynomial.legendre.leggauss(order + 1)
    nodes = np.linspace(-1, 1, order + 1)
    coefficients = np.linalg.inv(np.polynomial.polynomial.polyvander(nodes, order))
    basis = np.polynomial.polynomial.polyvander(points, order) @ coefficients
    gradient = np.polynomial.polynomial.polyvander(points, order - 1) @ (
        np.arange(1, order + 1)[:, None] * coefficients[1:]
    )
    k = np.zeros((cells * order + 1,) * 2)
    m = np.zeros_like(k)
    local_k = gradient.T @ (weights[:, None] * gradient) * (2 * cells)
    local_m = basis.T @ (weights[:, None] * basis) / (2 * cells)
    for cell in range(cells):
        dofs = slice(order * cell, order * (cell + 1) + 1)
        k[dofs, dofs] += local_k
        m[dofs, dofs] += local_m
    b = np.zeros(cells * order)
    b[-1] = 1
    return k[1:, 1:], m[1:, 1:], b


def ladders(k, m, b, solve, stages, route, project=None):
    """Compute the raw physical recursion or the K-metric Lanczos ladder."""
    start = perf_counter()
    residuals = []

    def checked_solve(rhs):
        vector = solve(rhs)
        residual = np.linalg.norm(k @ vector - rhs) / np.linalg.norm(rhs)
        if not np.isfinite(residual) or residual > 1e-6:
            raise RuntimeError(f"Relative stiffness residual {residual:.3e}")
        residuals.append(float(residual))
        return vector if project is None else project(vector)

    r, c, modes = [], [], []
    if route in ("physical", "arnoldi", "arnoldi_two_pass"):
        old_q, old_h = [], []
        q = b.copy()
        h = np.zeros_like(b)
        for _ in range(stages):
            t = checked_solve(q)
            resistance = t @ (k @ t)
            e = t / resistance
            h += e
            mh = m @ h
            if route != "physical":
                # Reproduce the lab memo's separate orthogonalizations of
                # inductive and dissipative modes in their energy metrics.
                history = old_h if route == "arnoldi_two_pass" else old_h[:-1]
                for _ in range(2 if route == "arnoldi_two_pass" else 1):
                    for previous_h, previous_mh, previous_c in history:
                        component = previous_h @ mh / previous_c
                        h -= component * previous_h
                        mh -= component * previous_mh
            capacity = h @ mh
            r.append(resistance)
            c.append(capacity)
            modes.append(e)
            q -= mh / capacity
            if route != "physical":
                for _ in range(2 if route == "arnoldi_two_pass" else 1):
                    for previous_t, previous_q, previous_r in old_q:
                        q -= (previous_t @ q / previous_r) * previous_q
                old_q.append((t, k @ t, r[-1]))
                old_h.append((h.copy(), mh, capacity))
    else:
        x = checked_solve(b)
        c0 = b @ x
        q = x / np.sqrt(c0)
        previous = np.zeros_like(b)
        beta = 0.0
        basis = []
        for stage in range(stages):
            basis.append(q)
            mq = m @ q
            w = checked_solve(mq) - beta * previous
            alpha = q @ mq
            if stage == 0:
                pivot = alpha
                resistance = c0
            else:
                resistance = r[-1] * (beta / pivot)**2
                pivot = alpha - beta**2 / pivot
            if pivot <= 0 or resistance <= 0:
                raise RuntimeError(f"Non-positive ladder element at stage {stage + 1}")
            r.append(resistance)
            c.append(pivot / resistance)
            modes.append(q * (-1)**stage / np.sqrt(resistance))
            if stage + 1 == stages:
                break
            w -= alpha * q
            if route == "reorthogonalized":
                for _ in range(2):
                    for p in basis:
                        w -= (p @ (k @ w)) * p
            if project is not None:
                w = project(w)
            beta = np.sqrt(w @ (k @ w))
            previous, q = q, w / beta
    resistance = np.asarray(r)
    scaled_modes = np.column_stack(modes) * np.sqrt(resistance)
    gram = scaled_modes.T @ (k @ scaled_modes)
    orthogonality = [
        float(np.max(np.abs(gram[:n, :n] - np.eye(n)))) for n in range(1, stages + 1)
    ]
    elapsed = perf_counter() - start
    return resistance, np.asarray(c), modes, residuals, elapsed, orthogonality


def slab_case(cells, order, stages=20):
    k, m, b = slab_pencil(cells, order)
    factor = cho_factor(k)
    stage = np.arange(stages)
    resistance_ref = 4 * stage + 1
    inductance_ref = 1 / (4 * stage + 3)
    routes = {}
    for route in ("physical", "lanczos", "reorthogonalized"):
        r, c, _, residuals, seconds, orthogonality = ladders(
            k, m, b, lambda rhs: cho_solve(factor, rhs), stages, route
        )
        resistance, inductance = 1 / r, c
        routes[route] = {
            "seconds": seconds,
            "solve_relative_residuals": residuals,
            "stages": [
                {
                    "stage": int(i + 1),
                    "K_orthogonality_defect": orthogonality[i],
                    "resistance": float(resistance[i]),
                    "inductance": float(inductance[i]),
                    "resistance_relative_error": float(abs(resistance[i] / resistance_ref[i] - 1)),
                    "inductance_relative_error": float(abs(inductance[i] / inductance_ref[i] - 1)),
                }
                for i in stage
            ],
        }
    return {"cells": cells, "order": order, "dofs": len(b), "routes": routes}


if __name__ == "__main__":
    print(json.dumps({
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "slab": [slab_case(cells, order) for cells, order in [(20, 2), (40, 2), (80, 2), (80, 3)]],
    }, indent=2, allow_nan=False))
