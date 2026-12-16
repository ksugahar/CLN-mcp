"""Scalar axial-current CLN on square and circular cross sections."""
import argparse
import json
from time import perf_counter

import ngsolve as ng
import numpy as np
from netgen.geom2d import SplineGeometry
from netgen.occ import Circle, OCCGeometry
from ngsolve.meshes import MakeStructured2DMesh
from scipy.sparse import csr_matrix

from analytic import ladders


def matrix(form):
    values, columns, offsets = form.mat.CSR()
    return csr_matrix((values, columns, offsets), shape=(form.mat.height, form.mat.width))


def scalar_case(shape, divisions, order, stages):
    tic = perf_counter()
    if shape == "memo":
        mesh = MakeStructured2DMesh(quads=False, nx=divisions, ny=divisions)
        area = 1
    elif shape == "square":
        geometry = SplineGeometry()
        geometry.AddRectangle((0, 0), (1, 1), bc="outer")
        mesh = ng.Mesh(geometry.GenerateMesh(maxh=1 / divisions))
        area = 1
    else:
        disk = Circle((0, 0), 1).Face()
        disk.edges.name = "outer"
        mesh = ng.Mesh(OCCGeometry(disk, dim=2).GenerateMesh(maxh=1 / divisions))
        mesh.Curve(order + 1)
        area = np.pi

    space = ng.H1(mesh, order=order, dirichlet=".*" if shape == "memo" else "outer")
    free = np.array(list(space.FreeDofs()), dtype=bool)
    u, v = space.TnT()
    a = ng.BilinearForm(space, symmetric=True)
    a += ng.InnerProduct(ng.grad(u), ng.grad(v)) * ng.dx
    a.Assemble()
    k = ng.BilinearForm(space, symmetric=True)
    k += u * v * ng.dx
    k.Assemble()
    b = ng.LinearForm(space)
    b += v * ng.dx
    b.Assemble()
    stiffness = matrix(a)
    mass = matrix(k)
    inverse_a = a.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky")
    inverse_k = k.mat.Inverse(inverse="sparsecholesky")
    rhs = b.vec.CreateVector()
    solution = b.vec.CreateVector()

    def apply_inverse(inverse, array):
        rhs.FV().NumPy()[:] = array
        solution.data = inverse * rhs
        return solution.FV().NumPy().copy()

    class Capacity:
        def __matmul__(self, field):
            source = mass @ field
            potential = apply_inverse(inverse_a, source)
            residual = np.linalg.norm((stiffness @ potential - source)[free]) / np.linalg.norm(source[free])
            if not np.isfinite(residual) or residual > 1e-6:
                raise RuntimeError(f"Relative Laplace residual {residual:.3e}")
            laplace_residuals.append(float(residual))
            return mass @ potential

    assembly_seconds = perf_counter() - tic
    data = {}
    rng = np.random.default_rng(21)
    xy = rng.uniform(0.001, 0.999, size=(600, 2))
    points = mesh(xy[:, 0], xy[:, 1]) if shape != "disk" else None
    swapped = mesh(xy[:, 1], xy[:, 0]) if shape != "disk" else None
    field = ng.GridFunction(space)
    routes = ("physical", "lanczos", "reorthogonalized")
    if shape == "memo":
        routes += ("arnoldi",)
    for route in routes:
        laplace_residuals = []
        r, c, modes, residuals, seconds, orthogonality = ladders(
            mass, Capacity(), b.vec.FV().NumPy().copy(),
            lambda source: apply_inverse(inverse_k, source), stages, route
        )
        rows = []
        for stage, (resistance, inductance, mode) in enumerate(zip(1 / r, c, modes), 1):
            row = {
                "stage": stage, "resistance_over_r0": resistance * area,
                "K_orthogonality_defect": orthogonality[stage - 1],
                "inductance_over_mu": inductance,
            }
            if points is not None:
                field.vec.FV().NumPy()[:] = mode
                samples = field(points)
                flipped = field(swapped)
                row["sampled_xy_symmetry_defect"] = np.max(np.abs(samples - flipped)) / max(
                    np.max(np.abs(samples)), np.max(np.abs(flipped))
                )
            else:
                row["resistance_relative_error"] = abs(resistance * area / (2 * stage - 1) - 1)
                row["inductance_relative_error"] = abs(inductance * 8 * np.pi * stage - 1)
            rows.append(row)
        data[route] = {
            "stages": rows, "seconds": seconds,
            "mass_solve_relative_residuals": residuals,
            "laplace_solve_relative_residuals": laplace_residuals,
        }
    return {"shape": shape, "divisions": divisions, "order": order, "dofs": space.ndof,
            "triangles": mesh.ne, "assembly_seconds": assembly_seconds, "routes": data,
            "ngsolve": ng.__version__}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shape", choices=["square", "memo", "disk"])
    parser.add_argument("divisions", type=int)
    parser.add_argument("order", type=int)
    parser.add_argument("stages", type=int)
    args = parser.parse_args()
    ng.SetNumThreads(8)
    with ng.TaskManager():
        result = scalar_case(args.shape, args.divisions, args.order, args.stages)
    print(json.dumps(result, indent=2, allow_nan=False))
