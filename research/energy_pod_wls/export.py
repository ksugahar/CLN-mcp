"""Export the FE inputs and independent Python reference."""
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / name) for name in
                ("energy_pod_cln_equivalence", "energy_pod_surface")]

from run import compare, slab
from pencil import model, response, orthogonal_surface
from skin_band import shifted


def surface_reference(pencil, omega, layers):
    bulk = shifted(pencil, 0, 2)
    full = pencil.full(1j * omega)
    adapted = np.array([response(pencil, 1j*w, bulk, layer, True)[0]
                        for w, layer in zip(omega, layers)])
    removed = np.array([response(pencil, 1j*w, bulk)[0] for w in omega])
    def metrics(values):
        return dict(slope=np.polyfit(np.log(omega), np.log(abs(values)), 1)[0],
                    impedance_error=max(abs(full / values - 1)))
    layer = pencil.snapshots(67j, curvature=1)
    diagonal = 1 + 67j*pencil.operator
    residual = orthogonal_surface(bulk, layer, diagonal)
    layer = pencil.snapshots(450j, curvature=1)
    direct, state = response(pencil, 450j, bulk, layer)
    condensed, reduced = response(pencil, 450j, bulk, layer, True)
    return dict(adapted=metrics(adapted), removed=metrics(removed),
                orthogonality=np.linalg.norm((bulk.T*diagonal) @ residual),
                state_difference=np.linalg.norm(state-reduced),
                condensed=[condensed.real, condensed.imag],
                direct=[direct.real, direct.imag])


def export():
    from ngsolve import SetNumThreads
    SetNumThreads(1)
    k, m, b = slab(24)
    cylinder = model("cylinder", 12, 3)
    omega = 2 * np.geomspace(50, 200, 12)**2
    layers = [cylinder.snapshots(1j*w) for w in omega]

    def pair(values):
        return np.stack((values.real, values.imag), axis=-1).tolist()

    # Python JSON floats round-trip. Numeric strings retain exact binary64
    # ratios for the arbitrary-precision Wolfram experiment.
    def ratios(array):
        return np.vectorize(lambda x: str(float(x).as_integer_ratio()[0]) + "/" +
                            str(float(x).as_integer_ratio()[1]))(array).tolist()

    data = dict(slab=dict(K=ratios(k), M=ratios(m), b=ratios(b)),
                cylinder=dict(stiffness=cylinder.stiffness.tolist(),
                              port=cylinder.port.tolist(), volume=cylinder.volume,
                              omega=omega.tolist(), layers=[pair(layer) for layer in layers],
                              orthogonal_layer=pair(cylinder.snapshots(67j, curvature=1)),
                              condensation_layer=pair(cylinder.snapshots(450j, curvature=1))))
    reference = dict(slab=compare("slab", (k, m, b), 3),
                     cylinder=surface_reference(cylinder, omega, layers))
    return data, reference


if __name__ == "__main__":
    data_dir = HERE / "data"
    data_dir.mkdir(exist_ok=True)
    for name, content in zip(("pencils", "python"), export()):
        (data_dir / (name + ".json")).write_text(
            json.dumps(content, allow_nan=False, separators=(",", ":")) + "\n",
            encoding="utf-8", newline="\n")
