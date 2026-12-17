# Energy-based POD in Wolfram Language

Run from the repository root with Wolfram Language 14.2 or a compatible release.

```sh
wolframscript -file research/energy_pod_wls/study.wls results.json bayesian
```

Omit the final argument to run the slab and cylinder comparisons alone. In Mathematica, use `Get` on `study.wls`, then evaluate `equivalence[MachinePrecision]`, `equivalence[50]` and `surface[]`. Load `bayesian.wl` from the same directory and evaluate `bayesianStudy[]` for the sweep.

## Snapshots and projection

For the slab, NGSolve assembles a 24-cell linear FE pencil `K + s M` and port `b`. For each order from one to three, the Taylor snapshots at zero are successive applications of `-K^-1 M` to `K^-1 b`. With `K = R^T R`, multiplying each snapshot by `R` turns its energy inner product into the ordinary dot product. The snapshot Gram eigendecomposition gives the POD modes in those coordinates. Project both matrices and the port with the same basis and evaluate the reciprocal port compliance. Keeping all the independent modes preserves the snapshot span. CGS2 and Arnoldi give independent bases for that span.

The Cauer recurrence builds magnetic and electric field directions in the same energy coordinates. Their energies give the ladder elements. Evaluating the continued fraction gives a separate impedance calculation. Changing the expansion point changes the snapshots. Multipoint resolvents need not match the same zero-frequency moments.

The cylinder uses a graded 12-cell cubic FE mesh and exports the diagonal stiffness in mass-orthonormal coordinates. NGSolve also interpolates and exports the complex surface profiles. Wolfram Language combines them with the two bulk modes, checks complex symmetric pencil orthogonality, and compares elimination by the static Schur complement with the direct projected solve. The skin-band reference uses the same FE discretization.

To regenerate the FE inputs and Python reference with NGSolve, NumPy and SciPy, run `python research/energy_pod_wls/export.py`. The slab entries are exact ratios of the assembled binary64 values. The 50-digit run starts with those same entries and increases arithmetic precision on that fixed pencil. The cylinder fixture stores round-trip binary64 values in modal coordinates.

## Python and Wolfram comparison

The maximum differences below cover slab orders 1–3 and all the original methods and mutations. Relative differences use Python magnitudes above 1e-10 because several defects are at the floating-point floor.

| Quantity | Maximum absolute difference | Maximum relative difference |
|---|---:|---:|
| Impedance defect vs ladder | 1.78e-15 | 1.51e-15 |
| Taylor moment defect | 5.48e-13 | 5.24e-11 |
| Impedance defect vs full | 2.73e-12 | 9.31e-14 |
| Basis orthogonality defect | 1.01e-12 | 1.24e-16 |

At order three, the Wolfram POD impedance defect versus the ladder was 8.54e-16, and the Arnoldi moment defect was 2.88e-15. At 50-digit working precision on the fixed pencil, these calculated defects fall below 2e-60 and 4e-53, respectively. The order-three impedance defect versus the full model remains about 2.58 over the positive-real comparison band. The three omission/truncation mutations each produce an order-three ladder defect above 1.06. Doubling the mass operator produces a ladder defect of 0.994, and multipoint sampling gives a moment defect of 3.76e-4.

| Cylinder quantity | Python | Wolfram Language |
|---|---:|---:|
| Pencil orthogonality defect | 4.34e-15 | 1.28e-15 |
| Direct vs condensed state difference | 7.15e-17 | 1.34e-17 |
| Adapted skin-band log slope | -0.501816 | -0.501816 |
| Skin-band log slope after removing surface mode | -8.67e-5 | -8.67e-5 |
| Adapted maximum relative impedance error | 0.004920 | 0.004920 |
| Maximum relative impedance error after removing surface mode | 0.955902 | 0.955902 |

## Bayesian snapshot selection

The sweep uses [Sato's BayPOD](https://doi.org/10.1109/TMAG.2026.3734293) as the starting point. Sato's journal formulation uses an RBF kernel. This experiment also evaluates Matérn 5/2. Fit a separate GP to the real and imaginary parts of every POD coefficient on normalized log frequency. Use each coefficient's sample mean and a fixed relative covariance nugget of 1e-7. Profile out the variance and maximize the marginal likelihood over eight candidate length scales from 1/64 to 2. Treat coefficient variances as independent and propagate them through the linear port response. Divide the resulting response standard deviation by the magnitude of its GP mean, with a 1e-15 floor. The reciprocal impedance has the same relative uncertainty to first order. Sample the unused candidate with the highest score, then rebuild the POD basis.

Both cases use 151 log-spaced candidates, with endpoints as the two initial snapshots. The slab uses normalized angular frequency from 0.001 to 10000. The cylinder uses angular frequency from 0.1 to 80000. Real and imaginary snapshot parts share a real trial space. Retain singular values above 1e-12 of the largest singular value. For the Euclidean mutation, apply this procedure to the physical coordinates before mapping back to energy coordinates. The GP chooses snapshots, and the projected pencil produces the impedance scored against the full sweep. The residual-greedy baseline uses the largest normalized residual in energy coordinates. The uniform baselines use distinct grid points nearest their linear or logarithmic targets.

| Method | Slab at 1e-3 | Slab at 1e-6 | Cylinder at 1e-3 | Cylinder at 1e-6 |
|---|---:|---:|---:|---:|
| Energy RBF | 5 | 7 | — | — |
| Energy Matérn 5/2 | 6 | 9 | — | — |
| Euclidean RBF | 6 | 7 | — | — |
| Euclidean Matérn 5/2 | 6 | 8 | — | — |
| Uniform | — | — | — | — |
| Log-uniform | 5 | 9 | 8 | — |
| Zero-shift Krylov | — | — | — | — |
| Residual greedy | 5 | 6 | 6 | 9 |

A dash means the target was unreached by budget ten. The Krylov row counts zero-shift basis vectors. A complex frequency snapshot can add two real directions, so the JSON also gives the Krylov error at each measured POD rank. All four Bayesian variants chose consecutive unused candidates next to the upper endpoint on the cylinder. At budget ten, their maximum relative impedance errors were about 2.66% for energy POD and 5.59% for Euclidean POD. In this sweep, the energy metric helped the RBF variant reach the slab's looser target sooner and lowered the cylinder's terminal error. The Matérn variant reached the slab's tighter target one sample earlier with the Euclidean metric. The cylinder acquisition results show sensitivity to the response normalization when the predicted admittance is small.

`data/wolfram.json` contains per-budget errors, ranks, chosen indices and the first slab RBF acquisition vector. The pytest check independently recomputes that acquisition in SciPy and checks the selected index. It also checks the recorded slab comparison against Python, rejects a substituted double-mass result, and runs the slab and surface comparison live when WolframScript is available.
