"""First stage and K product of a heat conduction model (per radian of a cylinder)."""
import json
from pathlib import Path

import numpy as np

from cln import physical_cln

BAND = (0.1, 1.0, 10.0, 100.0, 1000.0)          # snapshots, omega tau
CHECK = tuple(10.0**(j/2) for j in range(-2, 7))  # comparison, omega tau


def cylinder(core=20.0, outer=1.0, cooling=10.0, n=16):
    """Linear elements on 0 < r < 1; the material changes at r = 5/8 and the
    source fills the outer eighth. Returns K, M and the unit-sum load."""
    r = np.arange(n + 1)/n
    K, M, load = np.zeros((n+1, n+1)), np.zeros((n+1, n+1)), np.zeros(n+1)
    for i in range(n):
        a, b, d = r[i], r[i+1], 1/n
        inner = i < 5*n//8
        s = slice(i, i+2)
        K[s, s] += (core if inner else outer)*(a+b)/(2*d)*np.array([[1, -1], [-1, 1]])
        M[s, s] += (1 if inner else 2)*d/12*np.array([[3*a+b, a+b], [a+b, a+3*b]])
        if i >= 7*n//8:
            load[s] += d/6*np.array([2*a+b, a+2*b])
    K[n, n] += cooling
    return K, M, load/load.sum()


def product_basis(vectors, weight):
    """Gram-Schmidt in the given product, first vector first."""
    basis = []
    for x in np.asarray(vectors).T:
        x = x.copy()
        for _ in range(2):
            for v in basis:
                x -= v*(v @ weight @ x)
        basis.append(x/np.sqrt(x @ weight @ x))
    return np.array(basis).T


def product_svd(vectors, weight, count):
    """Leading left singular vectors in the given product."""
    lower = np.linalg.cholesky(weight)
    left = np.linalg.svd(lower.T @ vectors, full_matrices=False)[0]
    return np.linalg.solve(lower.T, left[:, :count])


def port_spread(basis, load):
    """Share of the port vector outside the first mode."""
    p = basis.T @ load
    return float(np.linalg.norm(p[1:])/np.linalg.norm(p))


def snapshots(K, M, load, band=BAND):
    x0 = np.linalg.solve(K, load)
    tau = float(x0 @ M @ x0/(x0 @ K @ x0))
    rows = [np.linalg.solve(K + 1j*w/tau*M, load) for w in band]
    return x0, tau, np.column_stack([part for x in rows for part in (x.real, x.imag)])


def pod_with_first_stage(K, M, load, count=4):
    """Keep x0, then take the K-product SVD of what the snapshots add to it."""
    x0, _, X = snapshots(K, M, load)
    first = x0/np.sqrt(x0 @ K @ x0)
    rest = X - np.outer(first, first @ K @ X)
    return np.column_stack([first, product_svd(rest, K, count-1)])


def reduced_ladder(K, M, load, basis):
    k, m = basis.T @ K @ basis, basis.T @ M @ basis
    return physical_cln((k+k.T)/2, (m+m.T)/2, basis.T @ load, basis.shape[1])


def galerkin(K, M, load, basis, s):
    p = basis.T @ load
    return p @ np.linalg.solve(basis.T @ K @ basis + s*(basis.T @ M @ basis), p)


def insulated():
    """Heat balance part and internal part of a body without cooling."""
    K, M, load = cylinder(cooling=0.0)
    one = np.ones(len(load))
    capacity = float(one @ M @ one)
    # The bordered system fixes the mean temperature of w0 to zero.
    border = M @ one
    A = np.block([[K, border[:, None]], [border[None], np.zeros((1, 1))]])
    w0 = np.linalg.solve(A, np.append(load - border/capacity, 0))[:-1]
    # Orthonormal coordinates of the zero-mean temperatures.
    Q = np.linalg.svd(border[None])[2][1:].T
    ladder = physical_cln(Q.T @ K @ Q, Q.T @ M @ Q, Q.T @ load, 4)
    return K, M, load, capacity, w0, ladder


def convection_ladder(g, count):
    """Uniform cylinder, uniform heating, g = k/(h a). Units: R in 1/k, C in
    rho c a^2, per unit length. g = 0 fixes the surface temperature."""
    p = lambda n: 1 + 2*n*(n+1)*g
    b = lambda n: 1 + 2*n*(n+2)*g + 4/3*(n*(n+2)*g)**2
    n = np.arange(count)
    return (p(n)*p(n+1)/(8*np.pi*(n+1)**5*b(n)**2),
            np.pi*((n+1)*(n+2))**2*b(n)*b(n+1)/((2*n+3)*p(n+1)**2))


def separated_circuit(s, g, count):
    """Same response with the whole capacity to reference and one resistor for
    the heat transfer. The remaining elements do not contain g."""
    body = 0
    for j in reversed(range(count)):
        tail = (2*j+3)/(np.pi*s) + body
        body = 1/(8*np.pi*(j+1) + 1/tail)
    return 1/(np.pi*s + 1/(g/(2*np.pi) + body))


def ladder_impedance(R, C, s):
    z = 0
    for r, c in zip(R[::-1], C[::-1]):
        z = 1/(1/r + 1/(1/(s*c) + z))
    return z


def body_basis(K, M, inputs, stages):
    """Basis of an insulated body: the uniform temperature, then K-orthogonal
    shapes driven by every heat input (columns of inputs)."""
    one = np.ones(len(K))
    border = M @ one
    A = np.block([[K, border[:, None]], [border[None], np.zeros((1, 1))]])
    shapes, rhs = [], inputs - np.outer(border, one @ inputs)/(one @ border)
    for _ in range(stages):
        w = np.linalg.solve(A, np.vstack([rhs, np.zeros((1, rhs.shape[1]))]))[:-1]
        shapes.append(w)
        rhs = M @ w
    return np.column_stack([one/np.sqrt(one @ border), product_basis(np.column_stack(shapes), K)])


def cooling_outside():
    """One reduced body for every heat transfer coefficient."""
    K, M, load = cylinder(cooling=0.0)
    surface = np.zeros(len(load))
    surface[-1] = 1
    V = body_basis(K, M, np.column_stack([load, surface]), 2)
    k, m, p, e = V.T @ K @ V, V.T @ M @ V, V.T @ load, V.T @ surface
    out = {}
    for h in (0.1, 1.0, 10.0, 100.0, 1000.0):
        full = K + h*np.outer(surface, surface)
        x0 = np.linalg.solve(full, load)
        tau = x0 @ M @ x0/(x0 @ full @ x0)
        errors = []
        for w in CHECK:
            s = 1j*w/tau
            errors.append(abs(p @ np.linalg.solve(k + h*np.outer(e, e) + s*m, p)
                              / (load @ np.linalg.solve(full + s*M, load)) - 1))
        steady = p @ np.linalg.solve(k + h*np.outer(e, e), p)/(load @ x0)
        out[f"{h:g}"] = {"steady_ratio": float(steady), "largest_error": float(max(errors))}
    return V, out


def calculate():
    K, M, load = cylinder()
    x0, tau, X = snapshots(K, M, load)
    # One implicit time step from the initial temperature r: an arbitrary state.
    state = np.linalg.solve(K + M, load + M @ (np.arange(17)/16))
    port = load @ state
    K2, _, _ = cylinder(core=4.0, outer=3.0)
    other = np.linalg.solve(K2, load)
    model = physical_cln(K, M, load, 4)
    following = np.linalg.solve(K, M @ x0)
    weights = {"dissipation": K, "storage": M, "nodal": np.eye(17)}
    ordered = np.column_stack([x0, X[:, [0, 5, 8]]])
    basis = pod_with_first_stage(K, M, load)
    pod = reduced_ladder(K, M, load, basis)
    svd = product_svd(X, K, 4)
    exact = {w: load @ np.linalg.solve(K + 1j*w/tau*M, load) for w in CHECK}
    worst = lambda f: float(max(abs(f(1j*w/tau)/z - 1) for w, z in exact.items()))
    Ki, Mi, li, capacity, w0, ladder = insulated()
    slow = [li @ np.linalg.solve(Ki + 1j*w*Mi, li) for w in (0.1, 1.0)]
    split = [1/(1j*w*capacity) + ladder.impedance(1j*w) for w in (0.1, 1.0)]
    convection = {}
    for g in (0.0, 0.1, 1.0, 10.0):
        r, c = convection_ladder(g, 6)
        s = 1j/(r[0]*c[0])
        convection[f"{g:g}"] = {"R": r.tolist(), "C": c.tolist(),
                                "volume_only_R0/R0": 1/(1+4*g),
                                "circuits_agree": float(abs(ladder_impedance(*convection_ladder(g, 30), s)
                                                            / separated_circuit(s, g, 30) - 1))}
    return {
        "convection": convection, "cooling_outside": cooling_outside()[1],
        "tau": tau, "R0": float(load @ x0),
        "pairing": {"itself/R0": float(x0 @ K @ x0/(load @ x0)),
                    "state/port": float(x0 @ K @ state/port),
                    "next/(R0^2 C1)": float(x0 @ K @ following/(model.R[0]**2*model.C[0]))},
        "constants": {"first and K changed together": float(other @ K2 @ state/port),
                      "only K changed": float(x0 @ K2 @ state/port),
                      "only first changed": float(other @ K @ state/port)},
        "port_spread": {"first stage kept": {k: port_spread(product_basis(ordered, w), load) for k, w in weights.items()},
                        "SVD of all snapshots": {k: port_spread(product_svd(X, w, 4), load) for k, w in weights.items()}},
        "cln": {"R": model.R.tolist(), "C": model.C.tolist()},
        "pod": {"R": pod.R.tolist(), "C": pod.C.tolist()},
        "R0_of_plain_svd/R0": float(galerkin(K, M, load, svd, 0)/(load @ x0)),
        "largest_error": {"cln": worst(model.impedance), "pod": worst(pod.impedance),
                          "plain svd": worst(lambda s: galerkin(K, M, load, svd, s))},
        "insulated": {"capacity": capacity, "R1": float(w0 @ Ki @ w0),
                      "port_of_w0": float(li @ w0), "R": ladder.R.tolist(), "C": ladder.C.tolist(),
                      "split_error": float(max(abs(a/b - 1) for a, b in zip(split, slow)))},
    }


if __name__ == "__main__":
    result = calculate()
    Path(__file__).with_name("python.json").write_bytes((json.dumps(result, indent=2) + "\n").encode())
    print(json.dumps(result, indent=1))
