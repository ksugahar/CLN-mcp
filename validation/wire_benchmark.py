"""Round-wire benchmark behind the cln_wire_benchmark tool: one run, one record.

Usage: python validation/wire_benchmark.py docs/data/wire_benchmark.json [threads]
"""
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import ngsolve
from cln import TOmegaCLN, cylinder_mesh, ladder_impedance, wire_internal_impedance

A, H, SIGMA, MU = 0.01, 0.01, 1e6, 4e-7*math.pi
SETTINGS = dict(order=3, bc="Neumann", solver="direct")
LAST = 8


def main(path, threads=2):
    ngsolve.SetNumThreads(threads)
    mesh = cylinder_mesh(A, H, maxh=A/2, maxh_conductor=A/10)
    runs = []
    for s0 in (0.0, 2*math.pi*1e5):
        start = time.perf_counter()
        R, L, _ = TOmegaCLN(mesh, SIGMA, MU, A, H, s0=s0, **SETTINGS).run(nmax=LAST)
        rows = []
        for f in (1e3, 1e5, 1e6):
            s = 2j*math.pi*f
            z, exact = ladder_impedance(R, L, s, s0=s0, nmax=LAST), wire_internal_impedance(s, A, SIGMA, MU)
            rows.append(dict(frequency_hz=f, ladder=[z.real, z.imag], exact=[exact.real, exact.imag],
                             relative_error=abs(z/exact - 1)))
        runs.append(dict(s0=s0, last_index=LAST, R={str(k): float(v) for k, v in R.items()},
                         L={str(k): float(v) for k, v in L.items()}, rows=rows,
                         seconds=round(time.perf_counter() - start, 1)))
        print(s0, [f"{r['relative_error']:.3g}" for r in rows], runs[-1]["seconds"], flush=True)
    record = dict(schema="cln.wire-benchmark.v1", radius_m=A, length_m=H, sigma=SIGMA, mu=MU,
                  mesh=dict(maxh=A/2, maxh_conductor=A/10, elements=mesh.ne), settings=SETTINGS,
                  ngsolve=ngsolve.__version__, threads=threads,
                  error="abs(Z_ladder/Z_exact - 1), complex, s = 2j*pi*f, ladder ends with R at last_index",
                  runs=runs)
    Path(path).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2)
