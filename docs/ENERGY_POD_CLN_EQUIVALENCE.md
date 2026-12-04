# Energy POD, Cauer ladders, and skin-depth snapshots

Energy-based POD keeps the zero-frequency moments of its bulk Krylov
prefix and the passivity of fixed real Galerkin projection. Energy
reorthogonalization keeps the basis well conditioned. Residual
greedy sampling replaces the choice of a nonzero expansion point
with snapshot placement. Skin-depth profiles provide additional
directions when a fixed bulk basis cannot resolve the surface layer.

For symmetric positive definite K, symmetric positive semidefinite S and a
collocated port b, let A = K⁻¹S and v = K⁻¹b. The Taylor snapshots of
(K + sS)⁻¹b are (−A)ʲv. Retaining every independent mode of energy POD
preserves their span. Congruence in the projected pencil preserves the
port transfer under any invertible change of basis.

In the K inner product A is self-adjoint. Its Lanczos basis spans the
same nested Krylov spaces. In potential coordinates set h₁ = K⁻¹b and
e₀ = 0. The field recursion forms Lᵢ = hᵢᵀKhᵢ, eᵢ = eᵢ₋₁ + hᵢ/Lᵢ,
gᵢ = eᵢᵀSeᵢ and hᵢ₊₁ = hᵢ − K⁻¹Seᵢ/gᵢ. Each new hᵢ is a
polynomial of degree i−1 in A applied to v while the recursion has
positive energies and has not terminated. The hᵢ are K-orthogonal and
the eᵢ are S-orthogonal. In magnetic energy coordinates the Cauer
recursion has tridiagonal entries Tᵢᵢ = Lᵢ(gᵢ₋₁ + gᵢ) and
Tᵢ,ᵢ₊₁ = −gᵢ√(LᵢLᵢ₊₁), with gᵢ = 1/Rᵢ and g₀ = 0.
This follows by expressing the ith magnetic state as Lᵢ times the
difference between consecutive electric modes and using their S
orthogonality. The projected port has first component √L₁ and all
other components zero. Eliminating ladder nodes gives the same transfer.

In Euclidean energy coordinates write C = K⁻¹ᐟ²SK⁻¹ᐟ² and u = K⁻¹ᐟ²b.
With P the Krylov projector, (PCP)ʲu = Cʲu for j < N.
Up to degree 2N−2 each moment splits into an inner product of
two such vectors. At degree 2N−1 one factor of C sits between
vectors of degree N−1. The first omitted even moment has defect
‖(I−P)Cᴺu‖². Thus the compliance matches Padé [N−1/N], allowing
lower degrees at termination.

Dropping a positive-energy mode changes the span. The moment Hankel
matrix of order N has rank N before termination, which rules out
matching all 2N coefficients with a lower-rank model. Multipoint
resolvents span a rational Krylov space and generally interpolate
elsewhere. A nonlinear material law gives no single fixed pencil.
A fixed linearization can satisfy the hypotheses.

Run `python research/energy_pod_cln_equivalence/run.py` from the
repository root. Run the two-stage symbolic check with
`wolframscript -file mathematica/verify_energy_pod_cln_equivalence.wls`.

The comparison uses positive real s on 200 logarithmically spaced
points, with s scaled by the largest generalized eigenvalue.
The slab impedance is the reciprocal compliance. The rectangle
impedance adds the DC resistance 2.5 to s times the compliance.
The full reference uses the eigendecomposition of the same FE pencil.
Raw snapshot powers use the same eigenvalue scaling without per-column
normalization. The Gram condition applies to both raw-snapshot methods.

| Case | N | Method | Gram condition | Orthogonality | Moment defect | Z vs full | Z vs ladder |
|---|---:|---|---:|---:|---:|---:|---:|
| slab | 1 | POD | 1.000e+00 | 0.000e+00 | 2.835e-15 | 4.978e+01 | 3.939e-16 |
| slab | 1 | CGS2 | 1.000e+00 | 0.000e+00 | 2.835e-15 | 4.978e+01 | 3.939e-16 |
| slab | 1 | CLN | — | 0.000e+00 | 2.835e-15 | 4.978e+01 | 3.939e-16 |
| slab | 1 | Arnoldi | — | 0.000e+00 | 2.835e-15 | 4.978e+01 | 3.939e-16 |
| slab | 2 | POD | 2.222e+01 | 2.013e-15 | 9.723e-15 | 1.425e+01 | 1.345e-15 |
| slab | 2 | CGS2 | 2.222e+01 | 1.110e-16 | 8.217e-15 | 1.425e+01 | 6.358e-16 |
| slab | 2 | CLN | — | 2.220e-16 | 8.902e-15 | 1.425e+01 | 8.144e-16 |
| slab | 2 | Arnoldi | — | 2.220e-16 | 8.902e-15 | 1.425e+01 | 8.144e-16 |
| slab | 3 | POD | 1.426e+04 | 2.430e-13 | 1.589e-14 | 6.300e+00 | 5.317e-15 |
| slab | 3 | CGS2 | 1.426e+04 | 1.243e-16 | 1.507e-14 | 6.300e+00 | 8.623e-16 |
| slab | 3 | CLN | — | 1.343e-15 | 1.452e-14 | 6.300e+00 | 2.145e-15 |
| slab | 3 | Arnoldi | — | 2.228e-16 | 1.452e-14 | 6.300e+00 | 6.435e-16 |
| slab | 4 | POD | 4.672e+07 | 2.671e-10 | 1.876e-14 | 3.310e+00 | 8.956e-15 |
| slab | 4 | CGS2 | 4.672e+07 | 1.922e-16 | 1.876e-14 | 3.310e+00 | 4.429e-16 |
| slab | 4 | CLN | — | 5.925e-14 | 1.904e-14 | 3.310e+00 | 4.842e-15 |
| slab | 4 | Arnoldi | — | 3.217e-16 | 1.904e-14 | 3.310e+00 | 1.356e-15 |
| slab | 5 | POD | 4.905e+11 | 1.067e-05 | 2.548e-14 | 1.889e+00 | 5.610e-13 |
| slab | 5 | CGS2 | 4.905e+11 | 1.927e-16 | 2.753e-14 | 1.889e+00 | 2.002e-13 |
| slab | 5 | CLN | — | 5.188e-12 | 2.753e-14 | 1.889e+00 | 4.332e-15 |
| slab | 5 | Arnoldi | — | 3.235e-16 | 2.753e-14 | 1.889e+00 | 1.116e-14 |
| rectangle | 1 | POD | 1.000e+00 | 2.220e-16 | 1.091e-15 | 9.970e-01 | 2.103e-15 |
| rectangle | 1 | CGS2 | 1.000e+00 | 1.110e-16 | 2.060e-15 | 9.970e-01 | 3.714e-15 |
| rectangle | 1 | CLN | — | 1.110e-16 | 1.576e-15 | 9.970e-01 | 2.762e-15 |
| rectangle | 1 | Arnoldi | — | 1.110e-16 | 2.060e-15 | 9.970e-01 | 3.714e-15 |
| rectangle | 2 | POD | 7.781e+01 | 1.494e-15 | 2.225e-15 | 9.809e-01 | 1.385e-15 |
| rectangle | 2 | CGS2 | 7.781e+01 | 8.886e-16 | 3.515e-15 | 9.809e-01 | 1.314e-14 |
| rectangle | 2 | CLN | — | 1.117e-15 | 1.697e-15 | 9.809e-01 | 4.544e-15 |
| rectangle | 2 | Arnoldi | — | 6.664e-16 | 3.394e-15 | 9.809e-01 | 7.236e-15 |
| rectangle | 3 | POD | 8.972e+03 | 5.238e-14 | 1.873e-15 | 9.557e-01 | 3.623e-14 |
| rectangle | 3 | CGS2 | 8.972e+03 | 9.053e-16 | 3.636e-15 | 9.557e-01 | 1.290e-14 |
| rectangle | 3 | CLN | — | 7.261e-15 | 1.818e-15 | 9.557e-01 | 5.731e-15 |
| rectangle | 3 | Arnoldi | — | 6.749e-16 | 3.151e-15 | 9.557e-01 | 1.519e-14 |
| rectangle | 4 | POD | 2.312e+05 | 2.330e-13 | 5.336e-15 | 9.232e-01 | 2.447e-14 |
| rectangle | 4 | CGS2 | 2.312e+05 | 9.080e-16 | 1.174e-14 | 9.232e-01 | 3.627e-15 |
| rectangle | 4 | CLN | — | 1.914e-14 | 1.115e-14 | 9.232e-01 | 5.522e-14 |
| rectangle | 4 | Arnoldi | — | 6.778e-16 | 7.826e-15 | 9.232e-01 | 4.084e-14 |
| rectangle | 5 | POD | 9.056e+06 | 1.757e-12 | 5.991e-15 | 8.924e-01 | 2.963e-13 |
| rectangle | 5 | CGS2 | 9.056e+06 | 9.086e-16 | 3.055e-14 | 8.924e-01 | 1.498e-13 |
| rectangle | 5 | CLN | — | 5.901e-14 | 4.293e-14 | 8.924e-01 | 2.040e-13 |
| rectangle | 5 | Arnoldi | — | 6.790e-16 | 3.135e-14 | 8.924e-01 | 1.788e-13 |
| rectangle | 6 | POD | 2.337e+08 | 6.381e-12 | 1.085e-14 | 7.762e-01 | 4.256e-14 |
| rectangle | 6 | CGS2 | 2.337e+08 | 9.152e-16 | 6.801e-14 | 7.762e-01 | 3.492e-13 |
| rectangle | 6 | CLN | — | 1.319e-13 | 8.738e-14 | 7.762e-01 | 4.488e-13 |
| rectangle | 6 | Arnoldi | — | 6.855e-16 | 6.433e-14 | 7.762e-01 | 3.396e-13 |
| rectangle | 7 | POD | 6.228e+10 | 3.102e-09 | 9.688e-15 | 5.571e-01 | 3.085e-14 |
| rectangle | 7 | CGS2 | 6.228e+10 | 9.171e-16 | 8.131e-14 | 5.571e-01 | 7.056e-13 |
| rectangle | 7 | CLN | — | 7.410e-13 | 1.012e-13 | 5.571e-01 | 1.005e-12 |
| rectangle | 7 | Arnoldi | — | 6.927e-16 | 7.743e-14 | 5.571e-01 | 7.790e-13 |
| rectangle | 8 | POD | 7.835e+13 | 3.184e-06 | 2.580e-14 | 3.220e-01 | 7.897e-13 |
| rectangle | 8 | CGS2 | 7.835e+13 | 9.203e-16 | 9.699e-14 | 3.220e-01 | 8.278e-13 |
| rectangle | 8 | CLN | — | 2.024e-11 | 1.021e-13 | 3.220e-01 | 1.429e-12 |
| rectangle | 8 | Arnoldi | — | 6.931e-16 | 7.785e-14 | 3.220e-01 | 1.101e-12 |

The largest ranks show why Gram-based POD can lose orthogonality.
Forming the Gram matrix squares the condition number of the energy-weighted
snapshot matrix. CGS2 and full reorthogonalization give much smaller
orthogonality defects here. The generalized reduced solve accounts for
the measured Gram matrix, so transfer agreement can survive this loss.
CGS2 still inherits errors from forming raw powers at larger ranks.

| Case | N | Mutation | Moment defect | Z vs ladder |
|---|---:|---|---:|---:|
| slab | 1 | multipoint | 3.612e-01 | 2.420e-01 |
| slab | 1 | double_S | 1.000e+00 | 9.999e-01 |
| slab | 2 | multipoint | 1.006e-01 | 5.240e-01 |
| slab | 2 | double_S | 7.000e+00 | 9.986e-01 |
| slab | 2 | drop_last_POD_mode | 9.934e-02 | 2.926e+00 |
| slab | 2 | drop_last_snapshot | 3.137e-01 | 2.329e+00 |
| slab | 2 | Euclidean_truncation | 1.006e-01 | 2.965e+00 |
| slab | 3 | multipoint | 3.889e-04 | 2.994e-01 |
| slab | 3 | double_S | 3.100e+01 | 9.940e-01 |
| slab | 3 | drop_last_POD_mode | 2.089e-04 | 1.150e+00 |
| slab | 3 | drop_last_snapshot | 1.004e-03 | 1.090e+00 |
| slab | 3 | Euclidean_truncation | 1.999e-04 | 1.153e+00 |
| slab | 4 | multipoint | 5.299e-07 | 1.761e-01 |
| slab | 4 | double_S | 1.270e+02 | 9.827e-01 |
| slab | 4 | drop_last_POD_mode | 7.527e-08 | 7.104e-01 |
| slab | 4 | drop_last_snapshot | 4.502e-07 | 6.936e-01 |
| slab | 4 | Euclidean_truncation | 7.355e-08 | 7.107e-01 |
| slab | 5 | multipoint | 2.302e-10 | 1.085e-01 |
| slab | 5 | double_S | 5.110e+02 | 9.610e-01 |
| slab | 5 | drop_last_POD_mode | 8.421e-12 | 4.983e-01 |
| slab | 5 | drop_last_snapshot | 5.619e-11 | 4.918e-01 |
| slab | 5 | Euclidean_truncation | 8.303e-12 | 4.984e-01 |
| rectangle | 1 | multipoint | 4.098e-01 | 6.604e-01 |
| rectangle | 1 | double_S | 1.000e+00 | 4.937e-01 |
| rectangle | 2 | multipoint | 4.161e-01 | 7.518e+00 |
| rectangle | 2 | double_S | 7.000e+00 | 4.948e-01 |
| rectangle | 2 | drop_last_POD_mode | 9.876e-01 | 8.450e-01 |
| rectangle | 2 | drop_last_snapshot | 9.885e-01 | 8.410e-01 |
| rectangle | 2 | Euclidean_truncation | 9.881e-01 | 8.427e-01 |
| rectangle | 3 | multipoint | 7.656e-02 | 5.064e+00 |
| rectangle | 3 | double_S | 3.100e+01 | 4.893e-01 |
| rectangle | 3 | drop_last_POD_mode | 8.752e-02 | 6.104e-01 |
| rectangle | 3 | drop_last_snapshot | 1.280e-01 | 5.688e-01 |
| rectangle | 3 | Euclidean_truncation | 8.621e-02 | 6.116e-01 |
| rectangle | 4 | multipoint | 9.542e-02 | 4.497e+00 |
| rectangle | 4 | double_S | 1.270e+02 | 4.812e-01 |
| rectangle | 4 | drop_last_POD_mode | 2.488e-02 | 5.455e-01 |
| rectangle | 4 | drop_last_snapshot | 5.804e-02 | 4.230e-01 |
| rectangle | 4 | Euclidean_truncation | 2.520e-02 | 5.452e-01 |
| rectangle | 5 | multipoint | 1.709e-01 | 4.139e+00 |
| rectangle | 5 | double_S | 5.110e+02 | 4.732e-01 |
| rectangle | 5 | drop_last_POD_mode | 1.066e-03 | 3.526e-01 |
| rectangle | 5 | drop_last_snapshot | 1.881e-02 | 2.862e-01 |
| rectangle | 5 | Euclidean_truncation | 1.066e-03 | 3.525e-01 |
| rectangle | 6 | multipoint | 1.051e-01 | 1.996e+00 |
| rectangle | 6 | double_S | 2.047e+03 | 4.397e-01 |
| rectangle | 6 | drop_last_POD_mode | 8.909e-05 | 5.703e-01 |
| rectangle | 6 | drop_last_snapshot | 2.777e-03 | 5.192e-01 |
| rectangle | 6 | Euclidean_truncation | 1.071e-04 | 5.681e-01 |
| rectangle | 7 | multipoint | 2.984e-02 | 7.336e-01 |
| rectangle | 7 | double_S | 8.191e+03 | 3.618e-01 |
| rectangle | 7 | drop_last_POD_mode | 4.317e-07 | 5.220e-01 |
| rectangle | 7 | drop_last_snapshot | 2.472e-05 | 4.947e-01 |
| rectangle | 7 | Euclidean_truncation | 4.327e-07 | 5.219e-01 |
| rectangle | 8 | multipoint | 1.944e-04 | 3.312e-01 |
| rectangle | 8 | double_S | 3.277e+04 | 2.485e-01 |
| rectangle | 8 | drop_last_POD_mode | 4.214e-10 | 3.588e-01 |
| rectangle | 8 | drop_last_snapshot | 2.528e-08 | 3.467e-01 |
| rectangle | 8 | Euclidean_truncation | 4.277e-10 | 3.587e-01 |

## Orthogonality through larger Krylov orders

The plain three-term Lanczos transfer is evaluated with its recurrence
tridiagonal. The other transfers use generalized Galerkin projection.
The table shows the first order exceeding each basis-defect level.
A dash means the level was not crossed before the run ended or a
basis became unavailable. The JSON records each order and the first
matched Taylor moment defect.

| Case | Method | N above 1e−8 | N above 1e−3 | First unavailable N | Last Z error |
|---|---|---:|---:|---:|---:|
| slab | POD | 5 | 6 | 7 | 1.121e+00 |
| slab | CGS2 | — | — | 9 | 4.033e-01 |
| slab | Lanczos | 8 | 10 | — | 2.152e-08 |
| slab | Arnoldi | — | — | — | 8.071e-15 |
| rectangle | POD | 8 | 10 | 16 | 1.602e-02 |
| rectangle | CGS2 | — | — | 17 | 7.360e-03 |
| rectangle | Lanczos | 13 | 17 | — | 1.400e-10 |
| rectangle | Arnoldi | — | — | — | 2.138e-12 |

Slab Lanczos crossed 1e−3 at N = 10 with a relative impedance error of 2.357e-01. The basis defect reached 5.000e+00. Its final impedance error was 2.152e-08 at N = 40.
Rectangle Lanczos crossed 1e−3 at N = 17 with a relative impedance error of 3.927e-03. The basis defect reached 2.000e+00. Its final impedance error was 1.400e-10 at N = 40.

## Choosing snapshots across a thin-skin frequency band

Keeping the zero-frequency Krylov modes preserves their low-frequency
moments. Energy reorthogonalization keeps a well-conditioned basis,
and fixed real Galerkin projection preserves a passive reduced pencil.
Residual-greedy snapshots use that basis without requiring a tuned
nonzero expansion point. Frequency-dependent surface modes extend
the basis into the skin layer, with a different passivity guarantee.

This band test uses the conducting part of the slab and rectangle as
scalar diffusion domains, with unit field on the exposed surfaces.
It isolates the skin effect from the rectangular terminal example's
exterior inductance and series resistance. The slab is symmetric
about its centre. The rectangle receives the same boundary drive
on all four edges. With s = jω the field is 1 − s x, where x solves
(K + sS)x = b with zero trace, and b integrates the test functions.
The admittance is the mean field and its reciprocal is the impedance.
The reference uses tensor-product
quadratic finite elements with grading toward the exposed surfaces.
The fine-mesh change below quantifies spatial discretization.

Frequencies use s = jω and sweep from L/δ = 0.03 to 300, with L the
slab half-thickness or the rectangle's shorter half-side. Each
fixed method uses one full-system solve per basis vector. The
shift sweep includes seven in-band scales and two outside the band.
Its budget applies separately at each shift. The best and worst
rows summarize the whole sweep.
Bulk Krylov vectors seed the greedy basis. Each new sample uses
s = ω on the positive real axis corresponding to the largest
energy-dual residual on the imaginary-axis grid. This keeps the
fixed basis real and uses one solve per snapshot.

A local planar field profile is exp(−(1+j)d/δ), with d the distance
to a face. The solved variable represents the difference from the
unit boundary field, so the snapshot uses one minus the profile.
On the rectangle inverse-distance weights partition the four face
profiles. It uses four face snapshots with no corner correction.
At each frequency the surface snapshots are K-orthogonalized
against the fixed modes before the small Galerkin solve. Fixed
bulk modes remain in the space at every sample. The residual
orthogonality argument retains their leading moments near zero.
The harmonic operator is dissipative at each sample. A
frequency-dependent basis does not itself give a fixed rational
transfer or a passive Cauer realization. A fixed real Galerkin
basis retains a Stieltjes transfer with a realizable ladder,
even when its trial space comes from multiple frequencies. The
fixed greedy spaces preserve the first 2k compliance moments from
their k zero-frequency Krylov vectors. The normalized admittance
multiplies the compliance by s and includes a constant, so it
retains its DC value and the next 2k coefficients.

The headline uses maximum relative admittance error across the band.
The lowest count is searched over the measured counts through seventeen.
A dash means unavailable or unreached. Shifted CLN is shown at its
best tested shift for the headline. The next table compares the
fixed methods at matched solve budgets two through eight using impedance error.
Errors use the modulus of the complex difference divided by the
reference modulus. All thresholds are relative to the discrete model.

| Case | Method | Min count at 1% | Min count at 0.1% | 2 | 3 | 4 |
|---|---|---:|---:|---:|---:|---:|
| slab | Zero-shift CLN | — | — | 2.76e+03% | 1.45e+03% | 874% |
| slab | Best shifted CLN | — | — | 244% | 184% | 147% |
| slab | Bulk + greedy | 11 | 14 | 328% | 133% | 68.5% |
| slab | Bulk + surface | 2 | 4 | 0.489% | 0.102% | 0.0918% |
| slab | Bulk + surface + greedy | 3 | 3 | — | 0.0938% | 0.0915% |
| rectangle | Zero-shift CLN | — | — | 3.47e+03% | 2.21e+03% | 1.38e+03% |
| rectangle | Best shifted CLN | — | — | 184% | 137% | 109% |
| rectangle | Bulk + greedy | 13 | 16 | 328% | 127% | 82.2% |
| rectangle | Bulk + surface | — | — | — | — | — |
| rectangle | Bulk + surface + greedy | 9 | 17 | — | — | — |

| Case | Solve budget | Zero CLN | Best shifted CLN | Worst shifted CLN | Bulk + greedy |
|---|---:|---:|---:|---:|---:|
| slab | 2 | 97.5% | 71% | 97.5% | 76.6% |
| slab | 3 | 95.4% | 64.9% | 95.4% | 57% |
| slab | 4 | 92.8% | 59.6% | 92.8% | 40.7% |
| slab | 5 | 89.6% | 54.8% | 89.6% | 28.3% |
| slab | 6 | 85.9% | 50.5% | 86.6% | 21.6% |
| slab | 7 | 81.8% | 46.4% | 85.6% | 14.3% |
| slab | 8 | 77.3% | 42.6% | 84.7% | 9.25% |
| rectangle | 2 | 98% | 64.9% | 98% | 76.6% |
| rectangle | 3 | 96.9% | 57.8% | 96.9% | 56% |
| rectangle | 4 | 95.2% | 52.2% | 95.2% | 45.1% |
| rectangle | 5 | 93.8% | 47.4% | 93.8% | 30.3% |
| rectangle | 6 | 92.2% | 43.2% | 92.2% | 25.3% |
| rectangle | 7 | 90.6% | 39.4% | 90.6% | 19.2% |
| rectangle | 8 | 89.1% | 36% | 89.1% | 13.8% |

| Case | Expansion point | Impedance error at 4 solves | At 8 solves |
|---|---:|---:|---:|
| slab | 1.800e-04 | 92.8% | 77.3% |
| slab | 1.800e-03 | 92.8% | 77.3% |
| slab | 3.878e-02 | 92.8% | 77.3% |
| slab | 8.355e-01 | 92.7% | 77.3% |
| slab | 1.800e+01 | 91.6% | 76.3% |
| slab | 3.878e+02 | 76.6% | 57.2% |
| slab | 8.355e+03 | 59.6% | 42.6% |
| slab | 1.800e+05 | 80.7% | 72.9% |
| slab | 1.800e+06 | 89% | 84.7% |
| rectangle | 2.880e-03 | 95.2% | 89.1% |
| rectangle | 2.880e-02 | 95.2% | 89.1% |
| rectangle | 6.205e-01 | 95.2% | 89.1% |
| rectangle | 1.337e+01 | 95.1% | 88.9% |
| rectangle | 2.880e+02 | 93.4% | 85.5% |
| rectangle | 6.205e+03 | 76.5% | 57.3% |
| rectangle | 1.337e+05 | 52.2% | 36% |
| rectangle | 2.880e+06 | 76.3% | 67.1% |
| rectangle | 2.880e+07 | 86.4% | 80.9% |

- Slab fine-mesh admittance changed by up to 0.0212%. The fine reference tail slope was -0.500 in log magnitude versus log frequency. At count 8, zero-shift CLN had 214% tail admittance error and its tail slope was -0.009. Greedy impedance error was 9.25%, below the best shifted result of 42.6%.
- Slab bulk + greedy reached 0.0021% minimum whole-band admittance error at total count 17.
- Slab bulk + surface reached 0.0918% minimum whole-band admittance error at total count 4.
- Slab bulk + surface + greedy reached 0.00633% minimum whole-band admittance error at total count 17.
- Rectangle fine-mesh admittance changed by up to 0.027%. The fine reference tail slope was -0.499 in log magnitude versus log frequency. At count 8, zero-shift CLN had 545% tail admittance error and its tail slope was -0.000. Greedy impedance error was 13.8%, below the best shifted result of 36%.
- Rectangle bulk + greedy reached 0.0407% minimum whole-band admittance error at total count 17.
- Rectangle bulk + surface reached 1.75% minimum whole-band admittance error at total count 7.
- Rectangle bulk + surface + greedy reached 0.0979% minimum whole-band admittance error at total count 17.
- Rectangle corner pointwise field errors reached 44.9% to 44.9% across the surface-only families at the highest frequency. The probes are within two skin depths of one corner.

The JSON includes every tested shift, greedy placement, bulk-subspace
defect and minimum sampled real admittance. The half-power tail
cannot be the large-frequency asymptote of a fixed finite rational
ladder. This is visible here as the tail slope flattens or steepens
as the finite model leaves its fitted frequency range.

References

- A. Kameari et al., Cauer Ladder Network Representation of Eddy-Current Fields for Model Order Reduction Using Finite-Element Method, IEEE Transactions on Magnetics (2018). [Paper](https://doi.org/10.1109/TMAG.2017.2743224)
- S. V. Yuferev and N. Ida, Surface Impedance Boundary Conditions, CRC Press. [Book](https://www.routledge.com/Surface-Impedance-Boundary-Conditions-A-Comprehensive-Approach-1st-Edition/Yuferev-Ida/p/book/9781315219929)
