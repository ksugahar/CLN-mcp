"""POD and one-coordinate material controls without an FE assembly."""
import numpy as np
from scipy.integrate import solve_ivp

from research.energy_pod_cln_equivalence.run import pod
from research.energy_pod_nonlinear_mmm.reduced_ecsw import solve


class CubicLaw:
    def evaluate(self, magnitude):
        x2 = magnitude**2
        return np.column_stack((
            magnitude*(1+x2), 1+x2, 1+3*x2, x2/2+x2*x2/4,
        ))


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

    equilibrium, diagnostic = solve(
        np.array([[[1.], [0.], [0.]]]), np.ones(1), CubicLaw(),
        np.ones((1, 1)), np.array([3.]), np.array([0.9]),
    )
    if not diagnostic["converged"]:
        raise RuntimeError(diagnostic["failure"])
    return {
        "full": float(force @ np.linalg.solve(pencil, force)),
        "reduced": reduced(2),
        "omittedSnapshot": reduced(1),
        "equilibrium": float(equilibrium[0]),
        "tangent": diagnostic["tangent_min_eigenvalues"][-1],
        "atHalf": transient(2),
    }
