"""Checked field solves with optional gradient-kernel projection."""

import math

import numpy as np

RESIDUAL_BOUND_FACTOR = 1e3
KERNEL_FRACTION_BOUND = 1e-8


def _free_mask(freedofs, ndof):
    return np.fromiter(freedofs, dtype=bool, count=ndof)


def explicit_residual(mat, u, rhs, free):
    """Relative residual ||rhs - mat*u|| / ||rhs|| on the free dofs ``free``."""
    r = rhs.CreateVector()
    r.data = rhs - mat * u
    rv = r.FV().NumPy()[free]
    fv = rhs.FV().NumPy()[free]
    fnorm = float(np.linalg.norm(fv))
    rnorm = float(np.linalg.norm(rv))
    if fnorm == 0.0:
        return 0.0 if rnorm == 0.0 else math.inf
    return rnorm / fnorm


def gradient_kernel(fes, amat=None):
    """Kernel basis of a curl-curl matrix on the HCurl space ``fes``.

    Returns ``(G, kfree)``: the discrete gradient ``G`` (scipy CSR, HCurl dofs x
    H1 dofs, from ``fes.CreateGradient()``) and the free-dof mask of the
    matching H1 space.  ``G[:, kfree]`` spans the null space of
    ``curl . curl`` restricted to the free HCurl dofs.  If the assembled
    curl-curl matrix ``amat`` is given, dofs whose matrix column vanishes
    (pure gradient basis functions not covered by CreateGradient, as for
    ``type1=True`` on prisms) are appended as unit columns.
    """
    import scipy.sparse as sp

    G, h1 = fes.CreateGradient()
    # G.CSR() returns views into NGSolve memory: copy before G is released
    Gs = sp.csr_matrix(G.CSR()).copy()
    kfree = _free_mask(h1.FreeDofs(), h1.ndof)
    if amat is None:
        return Gs, kfree

    # Some spaces keep higher-order basis functions that are exact gradients
    # (e.g. HCurl type1 on prisms: gradient-type quad-face functions) while
    # CreateGradient only returns the lowest-order part.  Every dof whose
    # curl-curl column vanishes is such a kernel function; add it as a unit
    # column.  (Lowest-order edge functions never have a zero column, so the
    # added columns are independent of G.)
    A = sp.csr_matrix(amat.CSR()).copy()
    amax = float(abs(A).max())
    colmax = np.asarray(abs(A).max(axis=0).todense()).ravel()
    extra = np.flatnonzero(colmax <= 1e-12 * amax)
    if len(extra) == 0:
        return Gs, kfree
    E = sp.csr_matrix((np.ones(len(extra)), (extra, np.arange(len(extra)))),
                      shape=(fes.ndof, len(extra)))
    return sp.hstack([Gs, E], format="csr"), np.concatenate([kfree, np.ones(len(extra), bool)])


def _project_out(b, G):
    """Euclidean projection of ``b`` onto the orthogonal complement of range(G)."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    G = G[:, np.asarray(G.getnnz(axis=0)).ravel() > 0]
    if G.shape[1] == 0:
        return b.copy()
    M = (G.T @ G).tocsc()
    # G may have a constant null vector (pure-Neumann H1); a relative
    # regularisation of 1e-14 removes the singularity without affecting G c.
    M = M + 1e-14 * float(M.diagonal().max()) * sp.identity(M.shape[0], format="csc")
    solve = spla.factorized(M)
    # Refine the projection once to reduce the remaining kernel component.
    for _ in range(2):
        b = b - G @ solve(G.T @ b)
    return b


def solve_field(a, f, fes, tol=1e-10, gf=None, kernel=None,
                 residual_bound=None, kernel_fraction_bound=KERNEL_FRACTION_BOUND,
                 label="", gauge_weight=1.0, solver="ams", rotate_coordinates=False, shift=0.0):
    """Solve on free dofs, preserving any boundary lifting in gf.

    For a supplied gradient kernel, bound the removed load component and check
    the residual against the original matrix and projected load.
    rotate_coordinates rotates the auxiliary basis for extruded prism meshes.
    """
    from ngsolve import GridFunction
    from ._ams import checked_cg, compact_amg, compact_ams

    if not math.isfinite(tol) or tol <= 0:
        raise ValueError("tol must be finite and positive")
    if solver not in ("ams", "direct"):
        raise ValueError("solver must be 'ams' or 'direct'")
    hcurl = fes.type == "hcurlho"
    if not hcurl and fes.type != "h1ho":
        raise ValueError(f"Unsupported space for field solve: {fes.type}")
    beta_zero = hcurl and shift == 0.0
    if beta_zero and kernel is None:
        kernel = gradient_kernel(fes, a.mat)
    rhs = f.vec if hasattr(f, "vec") else f
    if residual_bound is None:
        residual_bound = min(RESIDUAL_BOUND_FACTOR * tol, 1e-6)
    else:
        residual_bound = min(residual_bound, 1e-6)
    if gf is None:
        gf = GridFunction(fes)

    freedofs = fes.FreeDofs()
    free = _free_mask(freedofs, fes.ndof)
    b_orig = rhs.FV().NumPy()[free].copy()
    b = b_orig
    kernel_fraction = None
    if beta_zero and kernel is not None:
        G, kfree = kernel
        b = _project_out(b_orig, G[free][:, kfree])
        nb = float(np.linalg.norm(b_orig))
        kernel_fraction = float(np.linalg.norm(b_orig - b)) / nb if nb else 0.0

    solve_mat = a.mat
    gauge_null_defect = None
    gauge_scale = None
    if beta_zero and kernel is not None:
        if not math.isfinite(gauge_weight) or gauge_weight <= 0:
            raise ValueError("gauge_weight must be finite and positive")
        import scipy.sparse as sp
        from ngsolve.la import SparseMatrixdouble
        Gf = G[:, kfree].copy().tocsr()
        Gf = sp.diags(free.astype(float)) @ Gf
        Gf = Gf[:, np.asarray(Gf.getnnz(axis=0)).ravel() > 0]
        As = sp.csr_matrix(a.mat.CSR()).copy()
        Af = As[free][:, free]
        Qf = Gf[free]
        gauge_null_defect = float(sp.linalg.norm(Af @ Qf) / (sp.linalg.norm(Af) * sp.linalg.norm(Qf)))
        if not math.isfinite(gauge_null_defect) or gauge_null_defect > 1e-10:
            raise RuntimeError(f"Invalid gradient kernel [{label}]: {gauge_null_defect}")
        if solver == "direct":
            GG = (Gf @ Gf.T).tocsr()
            gauge_scale = gauge_weight * float(abs(Af.diagonal()).max() / GG.diagonal().max())
            gauged = (As + gauge_scale * GG + sp.diags((~free).astype(float))).tocoo()
            solve_mat = SparseMatrixdouble.CreateFromCOO(gauged.row.tolist(), gauged.col.tolist(), gauged.data.tolist(), fes.ndof, fes.ndof)

    if kernel_fraction is not None and kernel_fraction > kernel_fraction_bound:
        raise RuntimeError(f"Incompatible load [{label}]: kernel fraction {kernel_fraction:.3e} exceeds {kernel_fraction_bound:.3e}")
    bnorm = float(np.linalg.norm(b))
    rs = rhs.CreateVector()
    rs[:] = 0.0
    rs.FV().NumPy()[free] = b
    iterations = 0
    history = []
    u = rhs.CreateVector()
    backend = "sparsecholesky"
    if solver == "ams":
        backend = "CG + compact AMS" if hcurl else "CG + compact AMG"
    if bnorm and solver == "ams":
        if hcurl:
            pre = compact_ams(solve_mat, fes, freedofs, beta_zero=beta_zero,
                              kernel=G[:, kfree] if beta_zero else None,
                              rotate_coordinates=rotate_coordinates)
        else:
            pre = compact_amg(solve_mat, freedofs)
        u, iterations, _, history = checked_cg(
            a.mat, pre, rs, freedofs, min(tol, residual_bound), 10000, label
        )
    elif bnorm == 0.0:
        u[:] = 0.0
    else:
        u.data = solve_mat.Inverse(freedofs, "sparsecholesky") * rs
    uv = u.FV().NumPy()
    uv[~free] = 0.0

    true_res = explicit_residual(a.mat, u, rs, free)
    info = {
        "label": label,
        "solver": backend,
        "gauge_null_defect": gauge_null_defect,
        "gauge_scale": gauge_scale,
        "ndof_free": int(free.sum()),
        "tol": float(tol),
        "rhs_norm": bnorm,
        "rhs_kernel_fraction": kernel_fraction,
        "original_rhs_residual": float(explicit_residual(a.mat, u, rhs, free)),
        "gauge_weight": float(gauge_weight) if kernel is not None else None,
        "converged": math.isfinite(true_res) and true_res <= residual_bound,
        "iterations": iterations,
        "residual_history": history,
        "solver_residual": float(true_res),
        "explicit_residual": float(true_res),
        "residual_bound": float(residual_bound),
    }
    if not math.isfinite(true_res) or true_res > residual_bound:
        raise RuntimeError(
            f"Field solve explicit residual check failed [{label}]: "
            f"||f - A u||/||f|| = {true_res:.3e} > bound {residual_bound:.1e}")

    original_residual = info["original_rhs_residual"]
    if not math.isfinite(original_residual) or original_residual > 1e-6:
        error = RuntimeError(
            f"Original load residual check failed [{label}]: {original_residual:.3e} > 1e-6"
        )
        error.relative_residual = original_residual
        error.residual_history = history
        raise error

    gv = gf.vec.FV().NumPy()
    gv[free] = uv[free]
    return gf, info


def print_solve(info):
    print(f"  [{info['label']}] {info['solver']}: ndof={info['ndof_free']} "
          f"iterations={info['iterations']} "
          f"solver residual={info['solver_residual']:.3e} "
          f"residual={info['explicit_residual']:.3e}"
          + (f" rhs kernel fraction={info['rhs_kernel_fraction']:.3e}"
             if info.get("rhs_kernel_fraction") is not None else ""))


def rel_err(value, theory):
    return abs(value - theory) / abs(theory)


def write_json(path, data):
    """Write ``data`` as indented JSON (numpy scalars converted)."""
    import json

    def conv(x):
        if isinstance(x, dict):
            return {str(k): conv(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [conv(v) for v in x]
        if isinstance(x, np.generic):
            return x.item()
        return x

    with open(path, "w", encoding="utf-8") as fh:
        json.dump(conv(data), fh, indent=2)
    print(f"wrote {path}")


def sample_fields(mesh, E0, B1, E2, radius, length):
    """Sample independent physical fields, not potential coordinates."""
    rho=np.linspace(.05,.95,25)
    points=[mesh(float(t*radius),0.0,length/2) for t in rho]
    return {"rho":rho.tolist(),
            "E0":[list(map(float,E0(pt))) for pt in points],
            "B1":[list(map(float,B1(pt))) for pt in points],
            "E2":[list(map(float,E2(pt))) for pt in points]}
