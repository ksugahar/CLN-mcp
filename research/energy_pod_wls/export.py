"""Export the FE inputs and independent Python reference."""
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "energy_pod_cln_equivalence"))

from run import compare, slab


def cylinder(cells=12, order=3):
    """Radial diffusion in a unit cylinder.

    Returns the modal decay rates and the port in unit-stiffness coordinates,
    where the mass matrix is the diagonal of the reciprocal rates.
    """
    from scipy.linalg import eigh
    from ngsolve import BilinearForm, H1, LinearForm, dx, grad, x
    from ngsolve.meshes import Make1DMesh

    space = H1(Make1DMesh(cells, lambda t: 4*t**3 if t <= 0.5 else 1-4*(1-t)**3),
               order=order, dirichlet="right")
    u, v = space.TnT()
    measure = dx(bonus_intorder=4)
    stiffness = BilinearForm(x*grad(u)*grad(v)*measure).Assemble()
    mass = BilinearForm(x*u*v*measure).Assemble()
    load = LinearForm(x*v*measure).Assemble()
    free = np.array(list(space.FreeDofs()), dtype=bool)
    k, m = (np.asarray(form.mat.ToDense())[np.ix_(free, free)] for form in (stiffness, mass))
    values, modes = eigh(k, m)
    port = modes.T @ load.vec.FV().NumPy()[free]
    return dict(stiffness=values.tolist(), port=(port/np.sqrt(values)).tolist(), volume=0.5)


def export():
    from ngsolve import SetNumThreads
    SetNumThreads(1)
    k, m, b = slab(24)

    # Python JSON floats round-trip. Numeric strings retain exact binary64
    # ratios for the arbitrary-precision Wolfram experiment.
    def ratios(array):
        return np.vectorize(lambda x: str(float(x).as_integer_ratio()[0]) + "/" +
                            str(float(x).as_integer_ratio()[1]))(array).tolist()

    data = dict(slab=dict(K=ratios(k), M=ratios(m), b=ratios(b)),
                cylinder=cylinder())
    reference = dict(slab=compare("slab", (k, m, b), 3))
    return data, reference


if __name__ == "__main__":
    data_dir = HERE / "data"
    data_dir.mkdir(exist_ok=True)
    for name, content in zip(("pencils", "python"), export()):
        (data_dir / (name + ".json")).write_text(
            json.dumps(content, allow_nan=False, separators=(",", ":")) + "\n",
            encoding="utf-8", newline="\n")
