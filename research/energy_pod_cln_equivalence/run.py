"""Rebuild the finite-element pencils and compare four Krylov bases."""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, eigh, solve, solve_triangular


def assemble_dense(form, free):
    from scipy.sparse import coo_matrix

    form.Assemble()
    rows, cols, values = form.mat.COO()
    matrix = coo_matrix((values, (rows, cols)), shape=(len(free), len(free)))
    return matrix.tocsr()[free][:, free].toarray()


def slab(cells=180):
    """Linear elements on a unit half slab with zero field at its centre."""
    from netgen.meshing import Element0D, Element1D, Mesh, MeshPoint, Pnt
    from ngsolve import BilinearForm, H1, Mesh as NGMesh, dx, grad

    line = Mesh(dim=1)
    nodes = [line.Add(MeshPoint(Pnt(i/cells, 0, 0))) for i in range(cells+1)]
    for left, right in zip(nodes[:-1], nodes[1:]):
        line.Add(Element1D([left, right], index=1))
    line.Add(Element0D(nodes[0], index=1))
    line.Add(Element0D(nodes[-1], index=2))
    line.SetBCName(0, "centre")
    line.SetBCName(1, "surface")
    space = H1(NGMesh(line), order=1, dirichlet="centre")
    trial, test = space.TnT()
    stiffness = BilinearForm(space)
    stiffness += grad(trial)*grad(test)*dx
    mass = BilinearForm(space)
    mass += trial*test*dx
    free = np.asarray(list(space.FreeDofs()), dtype=bool)
    load = np.zeros(cells)
    load[-1] = 1
    return assemble_dense(stiffness, free), assemble_dense(mass, free), load


def rectangle():
    """Quadratic elements with a unit integral current constraint."""
    from netgen.occ import Glue, OCCGeometry, Rectangle
    from ngsolve import BilinearForm, H1, LinearForm, Mesh, dx, grad
    box = Rectangle(3, 2).Face()
    box.edges.name = "outer"
    bar = Rectangle(0.8, 0.5).Face().Move((1, 0.65, 0))
    bar.faces.name = "bar"
    air = box - bar
    air.faces.name = "air"
    mesh = Mesh(OCCGeometry(Glue([air, bar]), dim=2).GenerateMesh(maxh=0.16))
    space = H1(mesh, order=2, dirichlet="outer")
    trial, test = space.TnT()
    conductor = dx(definedon=mesh.Materials("bar"))
    stiffness = BilinearForm(space)
    stiffness += grad(trial) * grad(test) * dx
    mass = BilinearForm(space)
    mass += trial * test * conductor
    load = LinearForm(space)
    load += test * conductor
    load.Assemble()
    free = np.asarray(list(space.FreeDofs()), dtype=bool)

    port = load.vec.FV().NumPy()[free] / 0.4
    return (assemble_dense(stiffness, free),
            assemble_dense(mass, free) - 0.4*np.outer(port, port), port)


def orthogonalize(vector, basis):
    for _ in range(2):
        vector = vector - basis @ (basis.T @ vector)
    return vector


def pod(snapshots):
    values, vectors = eigh(snapshots.T @ snapshots)
    if np.any(values <= 0):
        raise ValueError("Snapshot Gram matrix lost positive definiteness")
    return (snapshots @ vectors[:, ::-1]) / np.sqrt(values[::-1])


def energy_pencil(pencil):
    k, s, b = pencil
    root = cholesky(k, lower=True)
    left = solve_triangular(root, s, lower=True)
    operator = solve_triangular(root, left.T, lower=True)
    operator = (operator + operator.T) / 2
    port = solve_triangular(root, b, lower=True)
    scale = eigh(operator, subset_by_index=[len(b)-1, len(b)-1], eigvals_only=True)[0]
    return operator / scale, port, scale


def compare(case, pencil, maximum):
    k, s, b = pencil
    root = cholesky(k, lower=True)
    operator, port, scale = energy_pencil(pencil)
    points = np.geomspace(1e-3, 1e4, 200)
    eigenvalues, eigenvectors = eigh(operator)
    weights = (eigenvectors.T @ port)**2

    def response(values, residues):
        compliance = (1 / (1 + points[:, None] * values)) @ residues
        return 1 / compliance if case == "slab" else 2.5 + points / scale * compliance

    def moments(values, residues, count):
        return (-values[None, :])**np.arange(count)[:, None] @ residues

    def relative(result, reference):
        return float(np.max(np.abs((result - reference) / reference)))

    snapshots = np.empty((len(b), maximum + 1))
    snapshots[:, 0] = port
    cgs = np.empty((len(b), maximum))
    arnoldi = np.empty_like(cgs)
    arnoldi[:, 0] = port / np.linalg.norm(port)
    magnetic = port.copy()
    electric = np.zeros_like(port)
    inductances, resistances, cln_modes = [], [], []
    rows = []
    full_response = response(eigenvalues, weights)
    for index in range(maximum):
        n = index + 1
        snapshots[:, n] = -operator @ snapshots[:, index]
        raw = snapshots[:, :n]
        vector = orthogonalize(raw[:, -1], cgs[:, :index])
        cgs[:, index] = vector / np.linalg.norm(vector)
        if index:
            vector = orthogonalize(operator @ arnoldi[:, index-1], arnoldi[:, :index])
            arnoldi[:, index] = vector / np.linalg.norm(vector)

        inductance = magnetic @ magnetic
        electric += magnetic / inductance
        conduction = (scale * operator) @ electric
        resistance = 1 / (electric @ conduction)
        cln_modes.append(magnetic / np.sqrt(inductance))
        inductances.append(inductance)
        resistances.append(resistance)
        magnetic = magnetic - resistance * conduction
        frequency = points / scale
        tail = np.full_like(points, resistances[-1])
        for j in range(n-2, -1, -1):
            tail = resistances[j] + 1 / (1 / (frequency * inductances[j+1]) + 1 / tail)
        ladder_g = 1 / (1 / inductances[0] + frequency / tail)
        ladder_z = 1 / ladder_g if case == "slab" else 2.5 + frequency * ladder_g
        exact = moments(eigenvalues, weights, 2*n)
        energy_pod = pod(raw)

        def metrics(basis, pencil=operator):
            gram = basis.T @ basis
            values, vectors = eigh(basis.T @ pencil @ basis, gram)
            residues = (vectors.T @ (basis.T @ port))**2
            impedance = response(values, residues)
            return {
                "orthogonality": float(np.linalg.norm(gram - np.eye(len(gram)), ord=2)),
                "moment_defect": relative(moments(values, residues, 2*n), exact),
                "Z_vs_full": relative(impedance, full_response),
                "Z_vs_ladder": relative(impedance, ladder_z),
            }

        shifts = np.geomspace(0.01, 30, n) if n > 1 else np.array([1.0])
        samples = np.column_stack([solve(np.eye(len(b)) + t * operator, port,
                                         assume_a="pos") for t in shifts])
        multipoint, _ = np.linalg.qr(samples)
        omitted = orthogonalize(snapshots[:, n], arnoldi[:, :n])
        mutations = {"multipoint": metrics(multipoint), "double_S": metrics(energy_pod, 2*operator)}
        if n > 1:
            mutations["drop_last_POD_mode"] = metrics(energy_pod[:, :-1])
            mutations["drop_last_snapshot"] = metrics(pod(raw[:, :-1]))
            physical = solve_triangular(root.T, raw)
            euclidean_modes = np.linalg.svd(physical, full_matrices=False)[0]
            mutations["Euclidean_truncation"] = metrics(root.T @ euclidean_modes[:, :-1])
        rows.append({
            "N": n,
            "raw_gram_condition": float(np.linalg.cond(raw.T @ raw)),
            "omitted_even_moment_defect": float((np.linalg.norm(omitted) /
                                                  np.linalg.norm(snapshots[:, n]))**2),
            "methods": {
                "POD": metrics(energy_pod), "CGS2": metrics(cgs[:, :n]),
                "CLN": metrics(np.column_stack(cln_modes)),
                "Arnoldi": metrics(arnoldi[:, :n]),
            },
            "mutations": mutations,
        })
    fingerprint = hashlib.sha256()
    for array in pencil:
        fingerprint.update(np.ascontiguousarray(array, dtype="<f8").tobytes())
    return {"dofs": len(b), "frequency_scale": float(scale),
            "pencil_sha256": fingerprint.hexdigest(), "orders": rows}


def stability(case, pencil, maximum):
    operator, port, scale = energy_pencil(pencil)
    points = np.geomspace(1e-3, 1e4, 200)
    values, vectors = eigh(operator)

    def impedance(eigenvalues, port_weights):
        response = (1/(1+points[:, None]*eigenvalues)) @ port_weights
        return 1/response if case == "slab" else 2.5+points/scale*response

    true_masses = (vectors.T @ port)**2
    exact = impedance(values, true_masses)

    def metrics(q, pencil_override=None):
        gram = q.T @ q
        error = float(np.linalg.norm(gram-np.eye(len(gram)), ord=2))
        if pencil_override is None:
            try:
                eig, coords = eigh(q.T @ operator @ q, gram)
            except np.linalg.LinAlgError:
                return dict(orthogonality=error, Z_vs_full=None, moment_defect=None)
            masses = (coords.T @ (q.T @ port))**2
        else:
            eig, coords = eigh(pencil_override)
            masses = (coords[0] * np.linalg.norm(port))**2
        z_error = float(np.max(np.abs((impedance(eig, masses)-exact)/exact)))
        powers = np.arange(2*len(gram))[:, None]
        full = (-values)**powers @ true_masses
        reduced = (-eig)**powers @ masses
        return dict(orthogonality=error, Z_vs_full=z_error,
                    moment_defect=float(np.max(np.abs((full-reduced)/full))))

    empty = np.empty((len(port), 0))
    raw, cgs, arnoldi, lanczos = empty, empty, empty, empty
    initial = port/np.linalg.norm(port)
    snapshot, full_vector, three_term = port, initial, initial
    alpha, beta = [], []
    raw_breakdown = False
    rows = []
    for n in range(1, maximum+1):
        raw = np.column_stack((raw, snapshot))
        snap_vector = orthogonalize(snapshot, cgs)
        if not raw_breakdown and np.linalg.norm(snap_vector) > 5e-15*np.linalg.norm(snapshot):
            cgs = np.column_stack((cgs, snap_vector/np.linalg.norm(snap_vector)))
        else:
            raw_breakdown = True
        snapshot = -operator @ snapshot
        arnoldi = np.column_stack((arnoldi, full_vector))
        next_full = orthogonalize(operator @ full_vector, arnoldi)
        lanczos = np.column_stack((lanczos, three_term))
        next_three = operator @ three_term
        alpha.append(float(three_term @ next_three))
        next_three -= alpha[-1]*three_term
        if n > 1:
            next_three -= beta[-1]*lanczos[:, -2]
        jacobi = np.diag(alpha)+np.diag(beta, 1)+np.diag(beta, -1)
        beta.append(float(np.linalg.norm(next_three)))
        try:
            raw_result = metrics(pod(raw))
        except ValueError:
            raw_result = None
        rows.append(dict(N=n, raw_gram_condition=float(np.linalg.cond(raw.T @ raw)),
                         POD=raw_result, CGS2=None if raw_breakdown else metrics(cgs),
                         Lanczos=metrics(lanczos, jacobi), Arnoldi=metrics(arnoldi)))
        norm = np.linalg.norm(next_full)
        if norm < 1e-14 or beta[-1] < 1e-14:
            break
        three_term, full_vector = next_three/beta[-1], next_full/norm
    return rows


def stability_documentation(cases):
    lines = [
        "## Orthogonality through larger Krylov orders", "",
        "The plain three-term Lanczos transfer is evaluated with its recurrence",
        "tridiagonal. The other transfers use generalized Galerkin projection.",
        "The table shows the first order exceeding each basis-defect level.",
        "A dash means the level was not crossed before the run ended or a",
        "basis became unavailable. The JSON records each order and the first",
        "matched Taylor moment defect.", "",
        "| Case | Method | N above 1e−8 | N above 1e−3 | First unavailable N | Last Z error |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for case, rows in cases.items():
        for method in ("POD", "CGS2", "Lanczos", "Arnoldi"):
            live = [row for row in rows if row[method] is not None]
            crossings = [next((row["N"] for row in live
                               if row[method]["orthogonality"] > limit), "—")
                         for limit in (1e-8, 1e-3)]
            missing = next((row["N"] for row in rows if row[method] is None), "—")
            error = next(row[method]["Z_vs_full"] for row in reversed(live)
                         if row[method]["Z_vs_full"] is not None)
            lines.append(f"| {case} | {method} | {crossings[0]} | {crossings[1]} | "
                         f"{missing} | {error:.3e} |")
        first = next((row for row in rows if row["Lanczos"]["orthogonality"] > 1e-3), None)
        if first is not None:
            index = first["N"]
            peak_defect = max(row["Lanczos"]["orthogonality"] for row in rows)
            last = rows[-1]
            lines.extend([
                "", f'{case.capitalize()} Lanczos crossed 1e−3 at N = {index} '
                f'with a relative impedance error of {first["Lanczos"]["Z_vs_full"]:.3e}. '
                f'The basis defect reached {peak_defect:.3e}. Its final impedance '
                f'error was {last["Lanczos"]["Z_vs_full"]:.3e} at N = {last["N"]}.', "",
            ])
    # Keep the table contiguous before adding case commentary.
    table = [line for line in lines if line.startswith("|")]
    notes = [line for line in lines if "Lanczos crossed" in line]
    return lines[:lines.index(table[0])] + table + ["", *notes]


def write_docs(results, path):
    references = [
        "References", "",
        "- A. Kameari et al., Cauer Ladder Network Representation of Eddy-Current "
        "Fields for Model Order Reduction Using Finite-Element Method, IEEE "
        "Transactions on Magnetics (2018). "
        "[Paper](https://doi.org/10.1109/TMAG.2017.2743224)",
    ]
    lines = [
        "# Energy-based POD and Cauer ladders", "",
        "Energy-based POD and CLN build the same reduced model when both keep the",
        "whole span of the same zero-frequency snapshots. This page proves it,",
        "shows how the moments follow, and measures what happens when a mode is",
        "dropped or the arithmetic loses orthogonality. For energy-based POD itself, see",
        "[radia-mcp](https://github.com/ksugahar/Radia/tree/main/packages/radia-mcp).", "",
        "For symmetric positive definite K, symmetric positive semidefinite S and a",
        "collocated port b, let A = K⁻¹S and v = K⁻¹b. The Taylor snapshots of",
        "(K + sS)⁻¹b are (−A)ʲv. Retaining every independent mode of energy POD",
        "preserves their span. Congruence in the projected pencil preserves the",
        "port transfer under any invertible change of basis.", "",
        "In the K inner product A is self-adjoint. Its Lanczos basis spans the",
        "same nested Krylov spaces. In potential coordinates set h₁ = K⁻¹b and",
        "e₀ = 0. The field recursion forms Lᵢ = hᵢᵀKhᵢ, eᵢ = eᵢ₋₁ + hᵢ/Lᵢ,",
        "gᵢ = eᵢᵀSeᵢ and hᵢ₊₁ = hᵢ − K⁻¹Seᵢ/gᵢ. Each new hᵢ is a",
        "polynomial of degree i−1 in A applied to v while the recursion has",
        "positive energies and has not terminated. The hᵢ are K-orthogonal and",
        "the eᵢ are S-orthogonal. In magnetic energy coordinates the Cauer",
        "recursion has tridiagonal entries Tᵢᵢ = Lᵢ(gᵢ₋₁ + gᵢ) and",
        "Tᵢ,ᵢ₊₁ = −gᵢ√(LᵢLᵢ₊₁), with gᵢ = 1/Rᵢ and g₀ = 0.",
        "This follows by expressing the ith magnetic state as Lᵢ times the",
        "difference between consecutive electric modes and using their S",
        "orthogonality. The projected port has first component √L₁ and all",
        "other components zero. Eliminating ladder nodes gives the same transfer.", "",
        "In Euclidean energy coordinates write C = K⁻¹ᐟ²SK⁻¹ᐟ² and u = K⁻¹ᐟ²b.",
        "With P the Krylov projector, (PCP)ʲu = Cʲu for j < N.",
        "Up to degree 2N−2 each moment splits into an inner product of",
        "two such vectors. At degree 2N−1 one factor of C sits between",
        "vectors of degree N−1. The first omitted even moment has defect",
        "‖(I−P)Cᴺu‖². Thus the compliance matches Padé [N−1/N], allowing",
        "lower degrees at termination.", "",
        "Dropping a positive-energy mode changes the span. The moment Hankel",
        "matrix of order N has rank N before termination, which rules out",
        "matching all 2N coefficients with a lower-rank model. Multipoint",
        "resolvents span a rational Krylov space and generally interpolate",
        "elsewhere. A nonlinear material law gives no single fixed pencil.",
        "A fixed linearization can satisfy the hypotheses.", "",
        "Run `python research/energy_pod_cln_equivalence/run.py` from the",
        "repository root. Run the two-stage symbolic check with",
        "`wolframscript -file mathematica/verify_energy_pod_cln_equivalence.wls`.", "",
        "The comparison uses positive real s on 200 logarithmically spaced",
        "points, with s scaled by the largest generalized eigenvalue.",
        "The slab impedance is the reciprocal compliance. The rectangle",
        "impedance adds the DC resistance 2.5 to s times the compliance.",
        "The full reference uses the eigendecomposition of the same FE pencil.",
        "Raw snapshot powers use the same eigenvalue scaling without per-column",
        "normalization. The Gram condition applies to both raw-snapshot methods.", "",
        "| Case | N | Method | Gram condition | Orthogonality | Moment defect | Z vs full | Z vs ladder |",
        "|---|---:|---|---:|---:|---:|---:|---:|",
    ]
    for case, result in results["cases"].items():
        for row in result["orders"]:
            for method, data in row["methods"].items():
                condition = f'{row["raw_gram_condition"]:.3e}' if method in ("POD", "CGS2") else "—"
                entries = " | ".join(f"{value:.3e}" for value in data.values())
                lines.append(f'| {case} | {row["N"]} | {method} | {condition} | {entries} |')
    lines += [
        "", "The largest ranks show why Gram-based POD can lose orthogonality.",
        "Forming the Gram matrix squares the condition number of the energy-weighted",
        "snapshot matrix. CGS2 and full reorthogonalization give much smaller",
        "orthogonality defects here. The generalized reduced solve accounts for",
        "the measured Gram matrix, so transfer agreement can survive this loss.",
        "CGS2 still inherits errors from forming raw powers at larger ranks.",
        "", "| Case | N | Mutation | Moment defect | Z vs ladder |",
        "|---|---:|---|---:|---:|",
    ]
    for case, result in results["cases"].items():
        for row in result["orders"]:
            for name, data in row["mutations"].items():
                lines.append(f'| {case} | {row["N"]} | {name} | '
                             f'{data["moment_defect"]:.3e} | {data["Z_vs_ladder"]:.3e} |')
    lines.extend(["", *stability_documentation(results["stability"]),
                  "", *references])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("docs/data/energy_pod_cln_equivalence.json"))
    parser.add_argument("--docs", type=Path, default=Path("docs/ENERGY_POD_CLN_EQUIVALENCE.md"))
    args = parser.parse_args()
    import ngsolve
    import scipy

    pencils = {"slab": slab(), "rectangle": rectangle()}
    results = {
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "scipy": scipy.__version__, "ngsolve": ngsolve.__version__},
        "cases": {"slab": compare("slab", pencils["slab"], 5),
                  "rectangle": compare("rectangle", pencils["rectangle"], 8)},
        "stability": {case: stability(case, pencil, 40) for case, pencil in pencils.items()},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8", newline="\n")
    write_docs(json.loads(args.output.read_text(encoding="utf-8")), args.docs)


if __name__ == "__main__":
    main()
