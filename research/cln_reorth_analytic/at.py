"""Finite-cylinder A-T comparison using the curl-space current metric.

The radial exact solution extends uniformly along the cylinder. Its axial A
vanishes on the wall and is normal to the end caps, so both tangential trace
conditions hold for this conductor-only model.
"""
import argparse
import json
from time import perf_counter

import ngsolve as ng
import numpy as np
from netgen.occ import Cylinder, OCCGeometry, Z
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree

from analytic import ladders
from scalar import matrix


def gauge_dofs(space):
    """Fix a spanning forest of edge coefficients to remove gradients."""
    free = space.FreeDofs()
    gradient, h1 = space.CreateGradient()
    h1_free = np.array(list(h1.FreeDofs()), dtype=bool)
    g = csr_matrix(gradient.CSR(), shape=(gradient.height, gradient.width))[:, h1_free]
    root = g.shape[1]
    edge_rows = {}
    for row in range(g.shape[0]):
        if not free[row]:
            continue
        endpoints = g.indices[g.indptr[row]:g.indptr[row + 1]]
        if len(endpoints) in (1, 2):
            i, j = sorted((int(endpoints[0]), int(endpoints[-1]) if len(endpoints) == 2 else root))
            edge_rows.setdefault((i, j), row)
    if edge_rows:
        first, second = zip(*edge_rows)
        graph = csr_matrix((np.ones(len(first)), (first, second)), shape=(root + 1, root + 1))
        tree = minimum_spanning_tree(graph).tocoo()
        for i, j in zip(tree.row, tree.col):
            free[edge_rows[int(i), int(j)]] = False
    return free


def current_symmetry(mesh, current, aspect):
    """Sample curl(T) in cylindrical components on rings and an axial line."""
    angle_count = 256
    angles = 2 * np.pi * np.arange(angle_count) / angle_count
    cosine, sine = np.cos(angles), np.sin(angles)
    radii = np.array([0.2, 0.45, 0.7, 0.9, 0.98])
    heights = aspect * np.array([0.07, 0.21, 0.5, 0.79, 0.93])
    z, radius, angle = np.meshgrid(heights, radii, angles, indexing="ij")
    locations = mesh((radius * np.cos(angle)).ravel(),
                     (radius * np.sin(angle)).ravel(), z.ravel())
    cartesian = current(locations).reshape(*z.shape, 3)
    cylindrical = np.stack((
        cartesian[..., 0] * cosine + cartesian[..., 1] * sine,
        -cartesian[..., 0] * sine + cartesian[..., 1] * cosine,
        cartesian[..., 2],
    ), axis=-1)
    # Weight uniform angle and height samples by the cylindrical Jacobian.
    def norm(values):
        return np.linalg.norm(values * np.sqrt(radii)[None, :, None, None])

    scale = norm(cylindrical)
    angular_average = cylindrical.mean(axis=2, keepdims=True)
    reflected_angle = cylindrical[:, :, (-np.arange(angle_count)) % angle_count] * [1, -1, 1]
    reflected_height = cylindrical[::-1] * [-1, -1, 1]
    projected = (angular_average + angular_average[::-1] * [-1, -1, 1]) / 2
    axis_heights = np.linspace(0.03, 0.97, 33) * aspect
    axis = current(mesh(np.zeros_like(axis_heights), np.zeros_like(axis_heights), axis_heights))
    spectrum = np.fft.rfft(cylindrical[len(heights) // 2, :, :, 2], axis=1) / len(angles)
    return {
        "angle_count": angle_count,
        "radii": radii.tolist(),
        "heights": heights.tolist(),
        "angular_average_defect": norm(cylindrical - angular_average) / scale,
        "quarter_turn_defect": norm(cylindrical - np.roll(cylindrical, angle_count // 4, axis=2)) / scale,
        "azimuthal_reflection_defect": norm(cylindrical - reflected_angle) / scale,
        "midplane_reflection_defect": norm(cylindrical - reflected_height) / scale,
        "axisymmetric_midplane_projector_defect": norm(cylindrical - projected) / scale,
        "midplane_axial_fourier_magnitudes": np.abs(spectrum).tolist(),
        "axis_heights": axis_heights.tolist(),
        "axis_current": axis.tolist(),
    }


def run(divisions, order, stages, aspect):
    tic = perf_counter()
    cylinder = Cylinder((0, 0, 0), Z, r=1, h=aspect)
    cylinder.faces.name = "wall"
    cylinder.faces.Max(Z).name = "top"
    cylinder.faces.Min(Z).name = "bottom"
    mesh = ng.Mesh(OCCGeometry(cylinder).GenerateMesh(maxh=1 / divisions))
    mesh.Curve(order + 1)
    space_a = ng.HCurl(mesh, order=order, nograds=True, dirichlet="wall|top|bottom")
    space_t = ng.HCurl(mesh, order=order, nograds=True)
    a, v = space_a.TnT()
    t, w = space_t.TnT()
    magnetic = ng.BilinearForm(space_a, symmetric=True)
    magnetic += ng.InnerProduct(ng.curl(a), ng.curl(v)) * ng.dx
    magnetic.Assemble()
    dissipation = ng.BilinearForm(space_t, symmetric=True)
    dissipation += ng.InnerProduct(ng.curl(t), ng.curl(w)) * ng.dx
    dissipation.Assemble()
    coupling = ng.BilinearForm(trialspace=space_t, testspace=space_a)
    coupling += ng.InnerProduct(ng.curl(t), v) * ng.dx
    coupling.Assemble()
    excitation = ng.LinearForm(space_t)
    direction = ng.CoefficientFunction((0, 0, 1))
    excitation += -ng.InnerProduct(
        ng.Cross(direction, w.Trace()), ng.specialcf.normal(3)
    ) * ng.ds("wall", bonus_intorder=6)
    excitation.Assemble()
    gauge_a = gauge_dofs(space_a)
    gauge_t = gauge_dofs(space_t)
    free_a = np.array(list(gauge_a), dtype=bool)
    free_t = np.array(list(gauge_t), dtype=bool)
    physical_a = np.array(list(space_a.FreeDofs()), dtype=bool)
    physical_t = np.array(list(space_t.FreeDofs()), dtype=bool)
    ak = matrix(magnetic)
    tk = matrix(dissipation)
    g = matrix(coupling)[:, free_t]
    inverse_a = magnetic.mat.Inverse(gauge_a, inverse="sparsecholesky")
    inverse_t = dissipation.mat.Inverse(gauge_t, inverse="sparsecholesky")
    av = magnetic.mat.CreateRowVector()
    au = magnetic.mat.CreateColVector()
    tv = dissipation.mat.CreateRowVector()
    tu = dissipation.mat.CreateColVector()

    def solve_t(source):
        tv.FV().NumPy()[:] = 0
        tv.FV().NumPy()[free_t] = source
        tu.data = inverse_t * tv
        return tu.FV().NumPy()[free_t].copy()

    class Capacity:
        def __matmul__(self, current):
            source = g @ current
            av.FV().NumPy()[:] = source
            au.data = inverse_a * av
            potential = au.FV().NumPy()
            residual = np.linalg.norm((ak @ potential - source)[physical_a]) / np.linalg.norm(source[physical_a])
            if not np.isfinite(residual) or residual > 1e-6:
                raise RuntimeError(f"Relative A solve residual {residual:.3e}")
            a_residuals.append(float(residual))
            return g.T @ potential

    assembly_seconds = perf_counter() - tic
    results = {}
    full_load = excitation.vec.FV().NumPy().copy()
    b = full_load[free_t]
    solve_t(b)
    full_solution = tu.FV().NumPy()
    load_residual = np.linalg.norm((tk @ full_solution - full_load)[physical_t]) / np.linalg.norm(
        full_load[physical_t]
    )
    if not np.isfinite(load_residual) or load_residual > 1e-6:
        raise RuntimeError(f"Relative ungauged T source residual {load_residual:.3e}")
    kt = tk[free_t, :][:, free_t]
    field_t = ng.GridFunction(space_t)
    for route in ("physical", "lanczos", "reorthogonalized"):
        a_residuals = []
        r, c, modes, residuals, seconds, orthogonality = ladders(kt, Capacity(), b, solve_t, stages, route)
        symmetry = []
        for mode in modes:
            field_t.vec.FV().NumPy()[:] = 0
            field_t.vec.FV().NumPy()[free_t] = mode
            symmetry.append(current_symmetry(mesh, ng.curl(field_t), aspect))
        results[route] = {
            "sampled_current_symmetry": symmetry,
            "seconds": seconds, "a_solve_relative_residuals": a_residuals,
            "t_solve_relative_residuals": residuals,
            "stages": [{
                "stage": i, "resistance_over_r0": np.pi * aspect / ri,
                "K_orthogonality_defect": orthogonality[i - 1],
                "inductance_over_mu": ci,
                "resistance_relative_error": abs(np.pi * aspect / (ri * (2 * i - 1)) - 1),
                "inductance_relative_error": abs(ci * 8 * np.pi * aspect * i - 1),
            } for i, (ri, ci) in enumerate(zip(r, c), 1)],
        }
    return {
        "divisions_per_radius": divisions, "order": order, "length_over_radius": aspect,
        "a_dofs": int(free_a.sum()), "t_dofs": int(free_t.sum()), "tetrahedra": mesh.ne,
        "ngsolve": ng.__version__, "assembly_seconds": assembly_seconds,
        "ungauged_t_source_relative_residual": load_residual, "routes": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("divisions", type=int)
    parser.add_argument("order", type=int)
    parser.add_argument("stages", type=int)
    parser.add_argument("aspect", type=float)
    args = parser.parse_args()
    ng.SetNumThreads(8)
    with ng.TaskManager():
        result = run(args.divisions, args.order, args.stages, args.aspect)
    print(json.dumps(result, indent=2, allow_nan=False))
