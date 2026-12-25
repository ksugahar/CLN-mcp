"""Heated steel cylinders with convection and radiation outside the reduced body.

SI units. The conduction model is insulated; the surface law acts on the surface
temperature only. Material properties are constant.
"""
import json
from pathlib import Path

import numpy as np

from first_stage import body_basis

RADIUS, CONDUCTIVITY, CAPACITY = 0.025, 30.0, 7800*650.0
AMBIENT, STEFAN = 293.15, 5.670374e-8
DEPTH = 0.004


def surface_flux(rise, h, emissivity):
    """Outward flux and its derivative; rise is measured from the surroundings."""
    T = rise + AMBIENT
    return (h*rise + emissivity*STEFAN*(T**4 - AMBIENT**4), h + 4*emissivity*STEFAN*T**3)


def radial_model(n=160):
    r = RADIUS*(1 - (1 - np.arange(n+1)/n)**1.5)
    K, M, load = np.zeros((n+1, n+1)), np.zeros((n+1, n+1)), np.zeros(n+1)
    x, w = np.polynomial.legendre.leggauss(4)
    for i in range(n):
        p, q, s = r[i], r[i+1], slice(i, i+2)
        d = q - p
        K[s, s] += np.pi*CONDUCTIVITY*(p+q)/d*np.array([[1, -1], [-1, 1]])
        M[s, s] += np.pi*CAPACITY*d/6*np.array([[3*p+q, p+q], [p+q, p+3*q]])
        g = p + d*(x+1)/2
        load[s] += np.array([(q-g)/d, (g-p)/d]) @ (w*g*np.exp(2*(g-RADIUS)/DEPTH)*d)
    return K, M, load/load.sum()


def radial_run(K, M, load, surface, power, dt, h, emissivity):
    """Implicit midpoint rule. Newton acts on the scalar surface temperature."""
    A = np.linalg.inv(2*M/dt + K)
    response, area = A @ surface, 2*np.pi*RADIUS
    v, out = np.zeros(len(load)), []
    for f in power:
        free = A @ (2*M @ v/dt + load*f)
        t = surface @ v
        for _ in range(50):
            q, slope = surface_flux(t, h, emissivity)
            step = (t - surface @ free + area*(surface @ response)*q)/(1 + area*(surface @ response)*slope)
            t -= step
            if abs(step) < 1e-10*max(1, abs(t)):
                break
        else:
            raise RuntimeError("surface temperature did not converge")
        v = 2*(free - response*area*surface_flux(t, h, emissivity)[0]) - v
        out.append((surface @ v, load @ v))
    return np.array(out), v


def radial_case(h, emissivity, stages=(0, 1, 2, 3), dt=0.05, stop=120.0):
    K, M, load = radial_model()
    surface = np.zeros(len(load))
    surface[-1] = 1
    time = np.arange(1, round(stop/dt)+1)*dt
    power = np.where(time < 40 + dt/2, 190e3, 0.0)
    full, _ = radial_run(K, M, load, surface, power, dt, h, emissivity)
    one, reduced = np.ones(len(load)), {}
    for count in stages:
        V = (body_basis(K, M, np.column_stack([load, surface]), count) if count
             else (one/np.sqrt(one @ M @ one))[:, None])
        reduced[V.shape[1]], _ = radial_run(V.T @ K @ V, V.T @ M @ V, V.T @ load, V.T @ surface,
                                            power, dt, h, emissivity)
    return time, full, reduced


class Billet:
    """Upper half of a cylinder of length 0.1 m, heated near its middle."""

    def __init__(self, nr=28, nz=32):
        import scipy.sparse as sp
        self.r = RADIUS*(1 - (1 - np.arange(nr+1)/nr)**1.6)
        self.z = 0.05*np.arange(nz+1)/nz
        r, z, size = self.r, self.z, (nr+1)*(nz+1)
        index = lambda i, j: i*(nz+1) + j
        x, w = np.polynomial.legendre.leggauss(3)
        x, w = (x+1)/2, w/2
        rows, cols, kv, mv, load = [], [], [], [], np.zeros(size)
        for i in range(nr):
            for j in range(nz):
                dr, dz = r[i+1]-r[i], z[j+1]-z[j]
                ids = [index(i, j), index(i+1, j), index(i, j+1), index(i+1, j+1)]
                k, m, f = np.zeros((4, 4)), np.zeros((4, 4)), np.zeros(4)
                for a, wa in zip(x, w):
                    for b, wb in zip(x, w):
                        R, Z = r[i]+dr*a, z[j]+dz*b
                        weight = wa*wb*dr*dz*2*np.pi*R
                        n = np.array([(1-a)*(1-b), a*(1-b), (1-a)*b, a*b])
                        g = np.array([[b-1, 1-b, -b, b], [a-1, -a, 1-a, a]])/[[dr], [dz]]
                        k += weight*CONDUCTIVITY*g.T @ g
                        m += weight*CAPACITY*np.outer(n, n)
                        f += weight*n*np.exp(2*(R-RADIUS)/DEPTH - (Z/0.015)**2)
                load[ids] += f
                rows += np.repeat(ids, 4).tolist()
                cols += ids*4
                kv += k.ravel().tolist()
                mv += m.ravel().tolist()
        self.K = sp.csc_matrix((kv, (rows, cols)), (size, size))
        self.M = sp.csc_matrix((mv, (rows, cols)), (size, size))
        self.load = load/load.sum()
        area = np.zeros(size)
        edges = [(index(nr, j), index(nr, j+1), RADIUS, RADIUS, z[j+1]-z[j]) for j in range(nz)]
        edges += [(index(i, nz), index(i+1, nz), r[i], r[i+1], r[i+1]-r[i]) for i in range(nr)]
        for p, q, a, b, length in edges:
            area[p] += np.pi*length*(2*a+b)/3
            area[q] += np.pi*length*(a+2*b)/3
        self.nodes = np.flatnonzero(area)
        self.area = area[self.nodes]
        self.trace = sp.identity(size, format="csr")[self.nodes]

    def run(self, power, dt, h, emissivity, V=None):
        """Backward Euler with Newton; V selects a reduced basis."""
        import scipy.sparse as sp
        from scipy.sparse.linalg import spsolve
        K, M, p, B = self.K, self.M, self.load, self.trace
        if V is not None:
            K, M, p, B = V.T @ (K @ V), V.T @ (M @ V), V.T @ p, V[self.nodes]
        L, v, states = K + M/dt, np.zeros(M.shape[0]), []
        for f in power:
            right = M @ v/dt + p*f
            for _ in range(30):
                q, slope = surface_flux(B @ v, h, emissivity)
                residual = L @ v - right + B.T @ (self.area*q)
                if V is None:
                    step = spsolve((L + B.T @ sp.diags(self.area*slope) @ B).tocsc(), residual)
                else:
                    step = np.linalg.solve(L + (B.T*(self.area*slope)) @ B, residual)
                v = v - step
                if np.abs(step).max() < 1e-9*max(1, np.abs(v).max()):
                    break
            else:
                raise RuntimeError("Newton iteration did not converge")
            states.append(v)
        return np.array(states).T

    def basis(self, states, count):
        """Uniform temperature, then the SVD of the rest in the conduction product."""
        one = np.ones(len(self.load))
        first = one/np.sqrt(one @ (self.M @ one))
        rest = states - np.outer(first, first @ (self.M @ states))
        gram = rest.T @ (self.K @ rest)
        value, vector = np.linalg.eigh((gram + gram.T)/2)
        order = np.argsort(value)[::-1][:count-1]
        return np.column_stack([first, rest @ vector[:, order]/np.sqrt(value[order])])


def billet_case(counts=(5, 9, 13, 17), dt=0.25, stop=120.0, body=None):
    """Errors are relative to the full model with the same mesh and time step."""
    body = body or Billet()
    steps = np.array([60, 120])/dt
    if len(body.z) % 2 == 0 or stop < 120 or not np.allclose(steps, np.rint(steps), rtol=0, atol=1e-9):
        raise ValueError("the mesh and time steps must contain the compared places and times")
    time = np.arange(1, round(stop/dt)+1)*dt
    on = np.where(time <= 60, 4000.0, 0.0)
    training = np.hstack([body.run(on, dt, h, 0.0) for h in (20.0, 400.0)])
    power = on*(1 + 0.4*np.sign(np.sin(2*np.pi*(time - dt/2)/10)))
    full = body.run(power, dt, 15.0, 0.8)
    top = full[body.nodes]
    lost = lambda T, h, e: dt*float((body.area @ surface_flux(T, h, e)[0]).sum())
    # Middle of the length, 25 mm above it, and the centre of the end face.
    columns, rows = len(body.z), (len(body.z)-1)//2
    places = [columns*(len(body.r)-1), columns*(len(body.r)-1) + rows, columns-1]
    at = np.rint(steps).astype(int) - 1
    result = {"unknowns": len(body.load), "places": full[np.ix_(places, at)].T.tolist(), "peak_surface_celsius": float(top.max() + AMBIENT - 273.15),
              "largest_surface_difference": float(np.ptp(top, axis=0).max()),
              "radiated_share": lost(top, 0, 0.8)/lost(top, 15.0, 0.8), "error": {}, "heat_balance": {}}
    for count in counts:
        V = body.basis(training, count)
        x = body.run(power, dt, 15.0, 0.8, V)
        T = V @ x
        result["error"][str(count)] = float(np.abs(T - full).max())
        stored = float(np.ones(len(T)) @ (body.M @ T[:, -1]))
        supplied = float(power.sum()*dt)
        result["heat_balance"][str(count)] = (supplied - stored - lost(T[body.nodes], 15.0, 0.8))/supplied
    return body, time, full, result


def calculate():
    out = {"radial": {}}
    for name, h, emissivity in (("convection", 15.0, 0.0), ("radiation", 15.0, 0.8), ("both strong", 2000.0, 0.8)):
        time, full, reduced = radial_case(h, emissivity)
        at = [int(np.argmin(abs(time - t))) for t in (10, 40, 60, 120)]
        out["radial"][name] = {
            "surface": full[at, 0].tolist(), "port": full[at, 1].tolist(),
            "largest_surface_error": {str(k): float(abs(v[:, 0]-full[:, 0]).max()) for k, v in reduced.items()}}
    out["billet"] = billet_case()[3]
    return out


if __name__ == "__main__":
    result = calculate()
    Path(__file__).with_name("radiation_python.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print(json.dumps(result, indent=1))
