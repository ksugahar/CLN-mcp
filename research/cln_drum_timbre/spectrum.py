"""Solve the Wolfram-assembled generalized eigenproblem with shift-invert."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import mmread
from scipy.sparse.linalg import eigsh

root = Path(sys.argv[1])
row = json.loads((root / "direct.json").read_text())
k = mmread(root / "stiffness.mtx").tocsc()
m = mmread(root / "mass.mtx").tocsc()
b = np.array(row.pop("load"))
count = min(int(sys.argv[2]), len(b)-2)
vals, vecs = eigsh(k, count, M=m, sigma=0, which="LM", tol=1e-10,
                   v0=np.random.default_rng(1217).normal(size=len(b)))
g = (b @ vecs)**2
times = np.geomspace(0.001, 1, 25)
residual = np.max(np.linalg.norm(k @ vecs - (m @ vecs)*vals, axis=0) /
                  np.linalg.norm(k @ vecs, axis=0))
if residual > 1e-6:
    raise RuntimeError(f"Eigen residual {residual}")
row.update(lambda_=vals.tolist(), g=g.tolist(), eigen_residual_max=float(residual),
           spectral_moments=[float(g @ vals**(-j)) for j in range(1,7)],
           heat=(np.exp(-np.outer(times, vals)) @ g).tolist(),
           heat_tail_bound=(max(0, row["area"]-sum(g))*np.exp(-times*vals[-1])).tolist())
row["lambda"] = row.pop("lambda_")
if "wolfram_lambda" in row:
    row["wolfram_lambda_max_error"] = max(abs(vals[:len(row["wolfram_lambda"])] - row["wolfram_lambda"]))
(root / "eigen.json").write_text(json.dumps(row, indent=2, allow_nan=False)+"\n", encoding="utf-8")
