"""Square D4 transformations, mesh construction, and sampled field defects."""
import numpy as np


def square_transforms(x, y, side=1):
    return {
        "identity": (x, y),
        "reflect_x": (side - x, y),
        "reflect_y": (x, side - y),
        "swap_xy": (y, x),
        "reflect_antidiagonal": (side - y, side - x),
        "rotate_90": (side - y, x),
        "rotate_180": (side - x, side - y),
        "rotate_270": (y, side - x),
    }


def sampled_defects(samples):
    """Estimate mass-norm symmetry defects with equally weighted samples."""
    base = samples["identity"]
    scale = np.linalg.norm(base)
    projected = np.mean(list(samples.values()), axis=0)
    return {
        **{name: np.linalg.norm(base - values) / scale
           for name, values in samples.items() if name != "identity"},
        "projector": np.linalg.norm(base - projected) / scale,
    }


def crossed_square(divisions):
    """Split each square at its center, preserving all eight D4 actions."""
    from netgen.meshing import Element1D, Element2D, Mesh, MeshPoint, Pnt
    import ngsolve as ng

    mesh = Mesh(dim=2)
    mesh.AddRegion("domain", dim=2)
    boundary = mesh.AddRegion("outer", dim=1)
    corners = [[mesh.Add(MeshPoint(Pnt(i / divisions, j / divisions, 0)))
                for i in range(divisions + 1)] for j in range(divisions + 1)]
    for j in range(divisions):
        for i in range(divisions):
            center = mesh.Add(MeshPoint(Pnt((i + 0.5) / divisions, (j + 0.5) / divisions, 0)))
            rim = (corners[j][i], corners[j][i + 1],
                   corners[j + 1][i + 1], corners[j + 1][i])
            for a, b in zip(rim, rim[1:] + rim[:1]):
                mesh.Add(Element2D(1, [a, b, center]))
    outer = (corners[0][:-1] + [row[-1] for row in corners[:-1]]
             + corners[-1][:0:-1] + [row[0] for row in corners[:0:-1]])
    for a, b in zip(outer, outer[1:] + outer[:1]):
        mesh.Add(Element1D([a, b], index=boundary))
    mesh.UpdateTopology()
    return ng.Mesh(mesh)


def vertex_projector(mesh, space, divisions):
    """Average D4 permutations of structured P1 vertex coefficients."""
    grid = np.full((2 * divisions + 1, 2 * divisions + 1), -1, dtype=int)
    x = np.empty(space.ndof, dtype=int)
    y = np.empty_like(x)
    for vertex in mesh.vertices:
        dof, = space.GetDofNrs(vertex)
        x[dof], y[dof] = np.rint(2 * divisions * np.asarray(vertex.point)).astype(int)
        grid[x[dof], y[dof]] = dof
    permutations = np.stack([grid[i, j] for i, j in
                             square_transforms(x, y, 2 * divisions).values()])
    if np.any(permutations < 0):
        raise ValueError("The vertex grid does not carry D4 permutations")

    def project(vector):
        return np.mean(vector[permutations], axis=0)

    return project
