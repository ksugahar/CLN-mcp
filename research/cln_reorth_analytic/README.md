# Analytic checks of reorthogonalized CLN elements

Each stage pairs resistance R_(2n-2) with inductance L_(2n-1), starting
at n = 1. The JSON gives individual relative errors along with FE sizes,
timings and solve residuals.

## Recursions

The physical recursion accumulates odd modes and derives the next even
mode from the field residual. The plain Lanczos route uses a three-term
recursion. The reorthogonalized route adds two modified Gram-Schmidt
sweeps over the retained basis in the K metric.

Applying K^-1 M in the K metric is equivalent to applying the
Cholesky-transformed symmetric operator in Euclidean coordinates.
The normalized first mode comes from K^-1 b. The Jacobi projection
gives the paired ladder via the LDL recurrence in
[the Wolfram prototype](../cln_reorthogonalization/README.md). In
impedance units, the elements are 1/r and c. On an exported 12-DOF
pencil at five stages, the maximum relative differences between Python
and Wolfram were 3.82e-13 for r and 4.43e-13 for c.

The scalar magnetic solve uses the Dirichlet Laplacian. Its inverse
enters the effective capacity as M0 A_D^-1 M0. M0 is the nodal mass
matrix and A_D^-1 is the free-DOF inverse extended by zeros. The scalar
disk uses the cross-sectional axial potential from the master's thesis.

## Normalized half-slab

The surface impedance is sqrt(s) coth(sqrt(s)). Its elements are
R_(2n-2) = 4n-3 and L_(2n-1) = 1/(4n-1). Quadratic refinement
from 20 to 80 cells reduced the reorthogonalized stage-10 error
from 2.39 to 0.0138. Increasing to cubic order on the 80-cell mesh
reduced it to 7.40e-5. The plain physical recursion had stage-10
error 0.115 on the cubic mesh. At stage 20 the reorthogonalized cubic
case still had 0.182 relative error.

## Square cross section

The lab memo, Eq. (17), pp. 10-11, gives intervals for L1 through
R18. The experiment uses their midpoints and retains the half-widths.
The continuum Foster reconstruction lies near the lower endpoints.
Using the midpoints shifted the reference upward by about one
half-width, up to about 2e-4 relative at R18. This shift was small
relative to the FE errors reported here.
The memo used a width of 1 mm, relative permeability 100 and
conductivity 1e4 S/m. Length is normalized by the side, resistance
by 1/(sigma a^2) and inductance by permeability. The structured runs
use first-order triangular elements. The Arnoldi variant orthogonalizes
the accumulated magnetic modes and electric residuals in their
respective energy metrics, following the memo's recurrence.

The 200-division same-diagonal mesh reproduced the independent review's
stage-5 through stage-10 errors. The stage-8 pair error was 0.975 and the
sampled D4 projector defect was 0.919. The x-y exchange defect alone
misses reflections that the mesh breaks. Averaging the vertex
coefficients on that same grid with full reorthogonalization reduced
the stage-8 error to 0.0624. The interpolated field still had a sampled
D4 defect of about 0.001 because its triangles break reflection symmetry. The one-diagonal mass matrix also breaks reflection symmetry, so vertex averaging is a diagnostic rather than a mass-orthogonal field projector. The crossed mesh supplies the symmetry-conforming control.

| Order-1 case | Stage 5 | Stage 6 | Stage 7 | Stage 8 | Stage 9 | Stage 10 R18 |
|---|---:|---:|---:|---:|---:|---:|
| Same diagonal, 200 divisions | 0.01499 | 0.02259 | 0.25689 | 0.97488 | 0.33080 | 0.43374 |
| Vertex average, same grid | 0.01509 | 0.02474 | 0.04149 | 0.06238 | 0.08866 | 0.10484 |
| Crossed cells, 200 divisions | 0.00953 | 0.01640 | 0.02740 | 0.04115 | 0.05939 | 0.07036 |
| Crossed cells, 500 divisions | 0.00154 | 0.00266 | 0.00449 | 0.00681 | 0.00996 | 0.01201 |

The table uses fully reorthogonalized Lanczos. Crossed cells preserve
D4 without projection. Explicit projection on that mesh agreed through
the displayed precision while reducing the sampled 500-division stage-8
symmetry defect from 5.3e-8 to 1.1e-15. The 500-division same-diagonal
error jumped from 0.00559 to 1.010 across the same stages. On the
same-diagonal grids, two-pass Arnoldi including the newest available
mode reproduced the reorthogonalized jumps through the displayed
precision.

The quadratic square separates a second cause. On the same fine
crossed mesh, reorthogonalization substantially reduced the plain
double-precision jumps. On the earlier independent fine mesh, plain
50-digit recursion tracked the reorthogonalized double result on the
same FE matrices. Residual errors on the symmetric meshes decreased
with refinement even after reorthogonalization, exposing the
discretization contribution. The symmetric mesh and rounding controls
change different parts of the calculation. The last measured stage on
the fine crossed mesh remains sensitive to the reorthogonalization
procedure and is excluded from these attributions.

The square diagnostics sample all seven nonidentity D4 operations
and the average over all eight actions. The root mean square over
600 uniform points estimates the mass norm. The crossed linear mesh
also allows an exact coefficient permutation and mass-matrix norm
for the projector defect.

## Scalar circular cross section

The analytic resistance is (2n-1)/(pi a^2 sigma) and inductance is
mu/(8 pi n) per unit length. For the finest scalar disk, the stage-10
errors were 0.00979 with plain physical recursion, 0.574 with plain
Lanczos and 0.01145 with full reorthogonalization.

## Three-dimensional A-T cylinder

The conductor-only cylinder is four radii long. Its radial continuum
solution extends uniformly in the axial direction for the applied
boundary source and the specified tangential trace of A. A is axial
and vanishes on the lateral boundary. It is normal to the end caps.
The analytic elements are (2n-1)/(pi a^2 sigma h) and mu/(8 pi n h)
in this formulation's unit-electric-field normalization.

The discretization uses HCurl with `nograds=True`. A spanning-tree
gauge removes the remaining discrete gradient kernel for the sparse
Cholesky solves. The A-T coupling applies the inverse curl-curl operator
on A between the current-to-potential and potential-to-current maps.
The source is assembled on the lateral boundary. The maximum ungauged
T source residual was 1.25e-12. The largest recorded stage solve residual
was 2.62e-12.

On the finest mesh, the two routes agreed with the analytic pair to
0.000213 at stage 4, 0.00169 at stage 5 and 0.00715 at stage 6. Both
had about 7.46 relative error at stage 7. At that stage,
reorthogonalization reduced the K-orthogonality defect from 3.09e-4
to 5.02e-12. Mesh and order refinement improved the early elements.
The stage-7 element error persisted with an orthogonal basis.
With 256 angles on each of five rings at five heights, the stage-7
current showed broadband mesh-scale azimuthal content near the wall.
At radius 0.98 the largest sampled nonzero harmonic was m=44. The
earlier 64-angle spectrum was susceptible to aliasing. The axial
samples and the midplane reflection defect also show axial variation.

The radial Galerkin control enforces currents uniform in angle and
height and uses a separate discretization. At comparable radial
resolution, the eight-cell and 16-cell cubic controls give stage-7
errors of 0.266 and 0.0101. The eight-cell stage-5 through stage-8
errors grow from 0.00605 to 0.0612, 0.266 and 0.576. This smooth
growth contrasts with the tetrahedral errors of 7.46 at stage 7 and
50.9 at stage 9. The field samples and radial control implicate
non-radial modes in the excess, with discretization error already
visible in the radial problem. Refining that separate problem to
32 cells gives stage-7 error 0.000192.

## Refinement comparison

The table shows the maximum relative error within the indicated pair.
The [record](results.json) includes both elements, the full stage
sequence and the plain Lanczos route.

| Case | Mesh and order | Stage | Plain physical | Reorthogonalized |
|---|---|---:|---:|---:|
| Slab | 20 cells, order 2 | 10 | 1.3503 | 2.3897 |
| Slab | 40 cells, order 2 | 10 | 0.21001 | 0.19107 |
| Slab | 80 cells, order 2 | 10 | 0.12143 | 0.013766 |
| Slab | 80 cells, order 3 | 10 | 0.11483 | 7.4048e-05 |
| Memo square | 50 divisions, order 1 | 7 | 0.75711 | 0.75711 |
| Memo square | 200 divisions, order 1 | 7 | 0.25689 | 0.25689 |
| Memo square | 500 divisions, order 1 | 7 | 0.0055899 | 0.0055899 |
| Scalar disk | 8 divisions/radius, order 2 | 10 | 0.9534 | 0.9534 |
| Scalar disk | 16 divisions/radius, order 2 | 10 | 3.9157 | 3.9157 |
| Scalar disk | 32 divisions/radius, order 3 | 10 | 0.0097918 | 0.011448 |
| 3D A-T | 3 divisions/radius, order 1 | 6 | 8.464 | 8.464 |
| 3D A-T | 5 divisions/radius, order 2 | 6 | 6.4965 | 6.4965 |
| 3D A-T | 7 divisions/radius, order 3 | 6 | 0.0071464 | 0.0071464 |

## Reproduce

Run with Python, NumPy, SciPy and NGSolve. The three-dimensional case
also uses Netgen's OCC geometry interface.

```sh
python analytic.py
python scalar.py memo 500 1 12
python scalar.py memo_orbits 200 1 10
python scalar.py crossed 500 1 12
python scalar.py projected 500 1 12
python scalar.py disk 32 3 12
python at.py 7 3 9 4
python radial.py 8 3 9 4
python radial.py 32 3 9 4
```

For the independent square FEM route, run
`wolframscript -file square.wls 40 16 square40.json`. The direct
solves use sparse Cholesky with explicit residual checks. The 50-digit
route computes each correction residual at high precision and reuses
the machine-precision sparse factors for the corrections. Add `crossed`
after the output path to use the D4-symmetric quadratic mesh.
