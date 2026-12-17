"""Checked conjugate gradient for the compact multigrid field solvers."""

import math

from ngsolve import GridFunction, Projector, TaskManager
from ngsolve.krylovspace import CGSolver


def compact_amg(matrix, free):
    from radia.sparsesolv_ngsolve import CompactAMGPreconditioner

    return CompactAMGPreconditioner(matrix, freedofs=free)


def checked_cg(matrix, preconditioner, rhs, free, tolerance, maxiter, label):
    """Check the free-row residual of the original operator before returning."""
    project = Projector(free, True)
    load = rhs.CreateVector()
    load.data = project * rhs
    solution = rhs.CreateVector()
    solution[:] = 0.0
    scale = load.Norm()
    iterations = 0
    history = []
    if scale:
        trial = rhs.CreateVector()
        trial.data = preconditioner * load
        initial = float(trial.InnerProduct(load))
        if not math.isfinite(initial) or initial <= 0:
            error = RuntimeError(f"{label} did not converge: invalid preconditioner response {initial}")
            error.residual_history = [initial]
            error.relative_residual = 1.0
            raise error
        cg = CGSolver(matrix, pre=preconditioner, tol=tolerance * 0.1, maxiter=maxiter)
        with TaskManager():
            cg.Solve(load, solution)
        iterations = int(cg.iterations)
        history = [float(value) for value in cg.residuals]
    error = rhs.CreateVector()
    error.data = project * (load - matrix * solution)
    residual = error.Norm() / scale if scale else 0.0
    if not math.isfinite(residual) or residual > tolerance:
        failure = RuntimeError(
            f"{label} did not converge: relative residual {residual:.3e} > {tolerance:.3e}"
        )
        failure.residual_history = history
        failure.relative_residual = residual
        raise failure
    return solution, iterations, residual, history

def solve_h1(a, f, fes, tol=1e-10, gf=None, label=""):
    """Solve a scalar correction with compact AMG and preserve boundary data."""
    if not math.isfinite(tol) or tol <= 0:
        raise ValueError("tol must be finite and positive")
    rhs = f.vec if hasattr(f, "vec") else f
    free = fes.FreeDofs()
    bound = min(1e-6, 1e3 * tol)
    x, iterations, residual, history = checked_cg(
        a.mat, compact_amg(a.mat, free), rhs, free, min(tol, bound), 10000, label
    )
    if gf is None:
        gf = GridFunction(fes)
    mask = list(free)
    gf.vec.FV().NumPy()[mask] = x.FV().NumPy()[mask]
    return gf, {
        "label": label, "solver": "CG + compact AMG", "ndof_free": sum(mask),
        "iterations": iterations, "solver_residual": residual, "converged": True,
        "explicit_residual": residual, "residual_bound": bound, "residual_history": history,
    }

def compact_ams(matrix, fes, free, *, beta_zero, kernel=None, rotate_coordinates=False):
    """Embed lowest-order compact AMS and smooth the remaining HCurl modes."""
    import numpy as np
    import scipy.sparse as sp
    from scipy.sparse.linalg import factorized
    from ngsolve import BaseMatrix, HCurl, IntRange
    from ngsolve.la import DiagonalMatrix, Embedding, SparseMatrixdouble
    from radia.sparsesolv_ngsolve import CompactAMSPreconditioner

    mesh = fes.mesh
    low = HCurl(mesh, order=1, nograds=True)
    nedges = mesh.nedge
    free_mask = np.array(list(free))
    from ngsolve import BitArray
    low_free = BitArray(nedges)
    for edge in mesh.edges:
        if fes.GetDofNrs(edge)[0] != edge.nr:
            raise ValueError("Unsupported HCurl edge numbering for compact AMS")
        low_free[edge.nr] = bool(free_mask[edge.nr])
    operator = sp.csr_matrix(matrix.CSR())
    edge_matrix = operator[:nedges, :nedges].tocoo()
    coarse = SparseMatrixdouble.CreateFromCOO(
        edge_matrix.row.tolist(), edge_matrix.col.tolist(), edge_matrix.data.tolist(),
        nedges, nedges,
    )
    gradient, _ = low.CreateGradient()
    g = sp.csr_matrix(gradient.CSR())[:nedges, :mesh.nv].tocoo()
    gradient = SparseMatrixdouble.CreateFromCOO(
        g.row.tolist(), g.col.tolist(), g.data.tolist(), nedges, mesh.nv,
    )
    coordinates = np.asarray(mesh.ngmesh.Coordinates())
    if rotate_coordinates:
        # The extruded prism case has a singular Cartesian auxiliary cycle.
        # Rotate the vector auxiliary basis without changing the field operator.
        frame, _ = np.linalg.qr([[1., 2., 3.], [2., -1., 2.], [3., 1., -2.]])
        coordinates = coordinates @ frame
    x, y, z = (coordinates[:, i].tolist() for i in range(3))
    ams = CompactAMSPreconditioner(coarse, gradient, low_free, x, y, z, beta_zero=beta_zero)
    embedding = Embedding(fes.ndof, IntRange(0, nedges))
    diagonal = operator.diagonal()
    inverse_diagonal = matrix.CreateColVector()
    inverse_diagonal.FV().NumPy()[:] = np.divide(
        1.0, diagonal, out=np.zeros_like(diagonal),
        where=free_mask & (diagonal > 1e-12 * max(abs(diagonal))),
    )
    preconditioner = DiagonalMatrix(inverse_diagonal) + embedding @ ams @ embedding.T
    if not beta_zero:
        return preconditioner

    if kernel is None:
        discrete_gradient, scalar_space = fes.CreateGradient()
        kernel = sp.csr_matrix(discrete_gradient.CSR()).copy()[:, list(scalar_space.FreeDofs())]
    kernel = kernel[free_mask]
    kernel = kernel[:, np.asarray(kernel.getnnz(axis=0)).ravel() > 0]
    if not kernel.shape[1]:
        return preconditioner
    gram = (kernel.T @ kernel).tocsc()
    solve_gram = factorized(gram + 1e-14 * max(gram.diagonal()) * sp.eye(gram.shape[0], format="csc"))

    def project(vector):
        values = vector.FV().NumPy()
        values[~free_mask] = 0.0
        free_values = values[free_mask]
        for _ in range(2):
            free_values -= kernel @ solve_gram(kernel.T @ free_values)
        values[free_mask] = free_values

    class ProjectedAMS(BaseMatrix):
        def __init__(self):
            super().__init__()

        def Height(self):
            return matrix.height

        def Width(self):
            return matrix.width

        def CreateRowVector(self):
            return matrix.CreateRowVector()

        def CreateColVector(self):
            return matrix.CreateColVector()

        def Mult(self, vector, result):
            projected = vector.CreateVector()
            projected.data = vector
            project(projected)
            result.data = preconditioner * projected
            project(result)

    return ProjectedAMS()
