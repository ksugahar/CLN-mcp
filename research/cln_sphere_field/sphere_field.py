"""Dimensionless sphere response, with time measured in a² μ σ."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.special import gammaln, spherical_in, spherical_jn


def exact(u, permeability):
    if u == 0:
        return np.array([3 * permeability, permeability - 1, 3]) / (permeability + 2)
    z = np.sqrt(complex(u))
    i = spherical_in(1, z)
    derivative = i + z * spherical_in(1, z, derivative=True)
    denominator = derivative + permeability * i
    return np.array([3 * permeability * i, permeability * i - derivative / 2, z]) / denominator


def system(stages, permeability):
    """Return energy matrix, dissipation matrix, input and centre weights."""
    indices = np.arange(stages)
    inductances = 1 / (4 * indices + 3.0)
    inductances[0] = 0.5
    capacity = np.diag(inductances) + np.ones((stages, stages)) / permeability
    drive = np.full(stages, 1.5 / permeability)
    centre = (-1.0)**indices * np.exp(
        gammaln(indices + 1.5) - gammaln(1.5) - gammaln(indices + 1)
    ) * (2 / 3)
    centre[0] = 1
    # The exterior current equals 3 H/2 minus the sum of the shunt currents.
    # Each series resistor carries the sum of the downstream shunt currents.
    tails = np.triu(np.ones((stages - 1, stages)), k=1)
    loss = tails.T @ ((4 * indices[1:, None] + 1) * tails)
    return capacity, loss, drive, centre


def frequency(u, permeability, stages):
    if u == 0:
        return exact(0, permeability)
    capacity, loss, drive, centre = system(stages, permeability)
    currents = np.linalg.solve(u * capacity + loss, u * drive)
    mean = permeability * currents[0]
    return np.array([mean, (mean - 1) / 2, centre @ currents])


def step_reference(times, permeability, roots=64):
    def boundary(y):
        return y * spherical_jn(0, y) + (permeability - 1) * spherical_jn(1, y)

    y = np.array([brentq(boundary, k * np.pi, (k + 1) * np.pi)
                  for k in range(1, roots + 1)]) if permeability != 1 else np.pi * np.arange(1, roots + 1)
    j = spherical_jn(1, y)
    derivative = (permeability * spherical_jn(1, y, derivative=True)
                  + (2 / y - y) * j)
    weights = np.array([6 * permeability * j / y, 2 * np.ones_like(y)]) / derivative
    static = exact(0, permeability)[[0, 2]]
    return y, static + np.exp(-np.outer(times, y*y)) @ weights.T


def time_record():
    permeability = 12
    stages = 5
    capacity, loss, drive, centre = system(stages, permeability)
    generator = -np.linalg.solve(capacity, loss)
    forcing = np.linalg.solve(capacity, drive)
    period = 1 / (50 * 0.01**2 * (4e-7 * np.pi) * permeability * 1e7)
    fractions = np.array([0, 1, 2, 3, 4]) / 4
    values = np.array([0., 1., 1., -1., 0.])
    coordinate = np.vstack((permeability * np.eye(stages)[0], centre))
    augmented = np.zeros((stages + 1, stages + 1))
    augmented[:stages, :stages] = generator
    augmented[:stages, -1] = forcing

    def exact_map(h, slope):
        advance = expm(h * augmented)
        return advance[:stages, :stages], slope * advance[:stages, -1]

    slopes = np.diff(values) / (np.diff(fractions) * period)
    h = period / 4
    affine = np.zeros(stages)
    for slope in slopes:
        transition, offset = exact_map(h, slope)
        affine = transition @ affine + offset
    # The loss matrix has one null direction. The first flux constraint
    # fixes the otherwise arbitrary DC component of periodic solutions.
    steady = np.eye(stages) - expm(period * generator)
    steady[0] = capacity[0]
    affine[0] = drive[0] * values[0]
    initial = np.linalg.solve(steady, affine)

    def energy(x, applied):
        reaction = 1.5 * applied - x.sum()
        return (x @ (capacity - 1 / permeability) @ x
                + reaction**2 / permeability) / 2

    errors = []
    period_energy = None
    for per_segment in (8, 16, 32, 64, 128, 256, 512):
        dt = h / per_segment
        states = np.tile(initial, (3, 1))
        peak = np.zeros(2)
        joule = work = residual = 0.
        eye = np.eye(stages)
        points, weights = np.polynomial.legendre.leggauss(8)
        quadrature = [(exact_map(dt * (p + 1) / 2, 1), w * dt / 2)
                      for p, w in zip(points, weights)]
        for segment, slope in enumerate(slopes):
            transition, offset = exact_map(dt, slope)
            for k in range(per_segment):
                old = states[2].copy()
                states[0] = np.linalg.solve(eye - dt * generator, states[0] + dt * forcing * slope)
                states[1] = np.linalg.solve(eye - dt * generator / 2,
                                            (eye + dt * generator / 2) @ states[1] + dt * forcing * slope)
                states[2] = transition @ old + offset
                peak = np.maximum(peak, np.max(abs((states[:2] - states[2]) @ coordinate.T), axis=1))
                absorbed = dissipated = 0.
                for point, ((propagator, input_map), weight) in zip(points, quadrature):
                    x = propagator @ old + slope * input_map
                    velocity = generator @ x + slope * forcing
                    absorbed += weight * 1.5 * (values[segment] + slope * dt * (k + (point + 1) / 2)) * velocity[0] / 2
                    dissipated += weight * (x @ loss @ x)
                start = values[segment] + slope * dt * k
                end = start + slope * dt
                residual = max(residual, abs(absorbed - dissipated - energy(states[2], end) + energy(old, start)))
                work += absorbed
                joule += dissipated
        errors.append([per_segment, *peak])
        factor = 8 * np.pi * 0.01**2 / 3 * (4e-7 * np.pi) * permeability * 0.01
        period_energy = [factor * x for x in (work, joule, residual)]
    step_state = expm(.03 * generator) @ forcing
    finite_step = coordinate @ step_state
    exact_step = step_reference([.03], permeability)[1][0]
    truncation = np.stack((exact_step, finite_step, abs(finite_step - exact_step)))
    modes = np.arange(1, 513)
    omega = 2 * np.pi * modes / period
    phases = np.exp(2j * np.pi * np.outer(fractions, modes))
    changes = slopes - np.roll(slopes, 1)
    coefficients = -(phases[:-1].conj().T @ changes) / (period * omega**2)
    response = np.array([exact(1j * w, permeability)[[0, 2]] for w in omega])
    dc = np.mean(values[:-1]) * exact(0, permeability)[[0, 2]]
    reference = dc + 2 * np.real(phases @ (coefficients[:, None] * response))
    corners = [initial]
    for slope in slopes:
        transition, offset = exact_map(h, slope)
        corners.append(transition @ corners[-1] + offset)
    finite = np.array(corners) @ coordinate.T
    return {"periodic_corners": np.stack((reference, finite)).tolist(),
            "step_truncation": truncation.tolist(),
            "integrator_errors": errors, "period_energy": period_energy,
            "jump": forcing.tolist(), "period_initial": initial.tolist()}


def thin_skin():
    result = []
    for m in (1, 100):
        for depth in (1.5, 5, 15):
            z = (1 + 1j) * depth
            i = spherical_in(1, z)
            derivative = i + z * spherical_in(1, z, derivative=True)
            planar = m / z
            mean = exact(z*z, m)[0]
            result.append([m, depth, abs(derivative / (z * i) - 1),
                           abs(3 * planar / (1 + planar) / mean - 1)])
    return result

def main():
    frequencies = [5j, 60j]
    rows = {}
    for permeability in (1, 12, 500):
        for u in frequencies:
            for stages in (0, 2, 5, 8):
                values = frequency(u, permeability, stages) if stages else exact(u, permeability)
                rows[f"{permeability}/{u.imag:g}/{stages}"] = np.column_stack(
                    (values.real, values.imag)).tolist()
    roots, step = step_reference([0.03, 0.1, 0.2], 12)
    Path(__file__).with_name("python.json").write_text(
        json.dumps({"frequency": rows, "roots": roots[:4].tolist(),
                    "step": step.tolist(), "thin_skin": thin_skin(), **time_record()}, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
