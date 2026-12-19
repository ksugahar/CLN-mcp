"""Positive measure and clustered-pencil reorthogonalization fixture."""
from pathlib import Path

import mpmath as mp
import numpy as np

from cln.ladder import ladder_impedance
from validation.surface_hybrid.positive_foster import response


ROOT = Path(__file__).resolve().parents[2]


def orthogonality_defect(values, sweeps):
    n = len(values)
    q = np.zeros((n, n))
    q[:, 0] = 1 / np.sqrt(n)
    for j in range(n - 1):
        trial = values * q[:, j]
        retained = q[:, :j + 1]
        for _ in range(sweeps):
            trial -= retained @ (retained.T @ trial)
        q[:, j + 1] = trial / np.linalg.norm(trial)
    return float(np.max(np.abs(q.T @ q - np.eye(n))))


def evaluate():
    # Exercise the runnable reference example served by the knowledge tool.
    knowledge = (ROOT / "src/cln_mcp_server/knowledge/cln_3d.py").read_text(encoding="utf-8")
    start = knowledge.index("def hankel_pade_cauer(")
    end = knowledge.index("# Hiruma extraction", start)
    namespace = {"mp": mp}
    exec(compile(knowledge[start:end], "cln_3d Foster example", "exec"), namespace)
    with mp.workdps(60):
        rungs = namespace["kameari_cauer_from_bem"]([1, 3], [1, 2], max_pairs=2)
    r = [1 / rung["R_2k"] for rung in rungs]
    c = [rung["L_2k+1"] for rung in rungs]
    times = np.array([1., 2.])
    weights = np.array([1., 3.])
    clustered = 1 + np.arange(8) / 10**4
    return {
        "r": r,
        "c": c,
        "at2": float(response(1/times, weights/times, np.array([2.]))[0]/2),
        "ladderAt2": 1 / ladder_impedance({0: 1/r[0], 2: 1/r[1]}, {1: c[0], 3: c[1]}, 2),
        "twoSweepsDefect": orthogonality_defect(clustered, 2),
        "oneSweepDefect": orthogonality_defect(clustered, 1),
    }
