"""POD transfer and one-coordinate nonlinear decay without an FE assembly."""
import numpy as np
from scipy.integrate import solve_ivp

from research.energy_pod_cln_equivalence.run import pod


def transient(mass):
    result = solve_ivp(lambda _, x: -(2*x+x**3)/mass, (0, 0.5), [1.],
                       rtol=1e-11, atol=1e-13, method="DOP853")
    if not result.success:
        raise RuntimeError(result.message)
    return float(result.y[0, -1])


def evaluate():
    k = np.array([[4, 1], [1, 3]], dtype=float)
    mass = np.diag([3., 2.])
    force = np.array([1., 2.])
    root = np.linalg.cholesky(k).T
    first = np.linalg.solve(k, force)
    second = -np.linalg.solve(k, mass @ first)
    snapshots = root @ np.column_stack((first, second))
    pencil = k + 2*mass

    def reduced(count):
        basis = np.linalg.solve(root, pod(snapshots[:, :count]))
        p = basis.T @ force
        return float(p @ np.linalg.solve(basis.T @ pencil @ basis, p))

    return {
        "full": float(force @ np.linalg.solve(pencil, force)),
        "reduced": reduced(2),
        "omittedSnapshot": reduced(1),
        "atHalf": transient(2),
    }
