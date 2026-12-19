# Snapshot selection for nonlinear HDiv-MMM

Example 6 uses 12,093 HDiv degrees of freedom and 30 held-out solutions. Each method has a budget of 12 nonlinear training solves. Reported errors are holdout maxima.
The bound check and full holdout solutions are shared setup for the comparison.

A adds points in a fixed order from one Latin hypercube. B uses posterior GP variance in energy POD coordinates. C selects the largest unsampled residual bound. D also adds linearized sensitivity snapshots. [BayPOD prototype](../../energy_pod_wls/bayesian.wl)
The residual estimator covered all 30 combinations of tested holdout and rank. [Bound derivation and verification](../GREEDY.md)
Drive scales both coil packs over 0.5–32 on a logarithmic axis. An independent factor from 0.8 to 1.2 scales the inner pack.
A dash marks a threshold outside the measured rank series.

| Method | Error metric | Rank (solves) at 5% | Rank (solves) at 2% | Rank (solves) at 1% |
|---|---|---:|---:|---:|
| A | Total field | 6 (5) | 7 (6) | 8 (7) |
| A | Reaction field | 7 (6) | 7 (6) | 8 (7) |
| A | Magnetization energy norm | 11 (10) | 11 (10) | – |
| B | Total field | 4 (3) | 8 (7) | 12 (11) |
| B | Reaction field | 4 (3) | 10 (9) | – |
| B | Magnetization energy norm | 12 (11) | – | – |
| C | Total field | 5 (4) | 5 (4) | 11 (10) |
| C | Reaction field | 5 (4) | 5 (4) | 11 (10) |
| C | Magnetization energy norm | 11 (10) | 12 (11) | – |
| D | Total field | 13 (4) | 13 (4) | 13 (4) |
| D | Reaction field | 13 (4) | 13 (4) | 13 (4) |
| D | Magnetization energy norm | 13 (4) | 28 (9) | – |

| Method | Final rank | Total field error | Reaction field error | Magnetization energy error |
|---|---:|---:|---:|---:|
| A | 13 | 0.408% | 0.440% | 1.767% |
| B | 13 | 0.957% | 1.043% | 4.716% |
| C | 13 | 0.122% | 0.145% | 1.129% |
| D | 37 | 0.271% | 0.290% | 1.462% |

| Method | Full solves (s) | Tangent solves (s) | Candidate sweeps (s) | Holdout evaluation (s) |
|---|---:|---:|---:|---:|
| A | 487.41 | 0.00 | 0.00 | 829.69 |
| B | 409.40 | 0.00 | 1.32 | 611.66 |
| C | 550.40 | 0.00 | 2956.84 | 704.12 |
| D | 599.35 | 98.25 | 5608.59 | 1585.82 |

Full-solve times use the original checkpoint duration when methods share a candidate.
Holdout timing includes either direct field evaluation or construction and application of the projected field map, as recorded for each row.
The JSON records the worker count used for each holdout evaluation. A checkpointed candidate sweep can span stages.

![Holdout errors versus basis rank](rank-error.png)

![Holdout errors versus nonlinear training solves](solves-error.png)

## FFAG full-yoke coarse check

> **Limitation.** This FFAG fixture cannot rank the training methods. The yoke is a full annulus and the applied field is azimuthal with uniform magnitude, so the exact magnetization is azimuthal, tangential to every surface and divergence-free: the continuum reaction field is zero and the solution manifold is one-dimensional. The reaction fields below are flat-facet discretization error; they shrink from the coarse to the fine mesh, and their relative errors divide by a quantity that tends to zero. A comparison needs a geometry with poles or a gap.

The canonical annulus was remeshed into 179 affine tetrahedra with 1,341 order-1 HDiv degrees of freedom. Netgen used a maximum element size of 0.65 m. The mesh passed the mesh-quality check with a minimum scaled Jacobian of 0.247. A drive factor of 0.5–32 scales the prescribed 300 A/m azimuthal field.

The material calculation gave α = 0.864290. The bound covered all 30 checks across ten holdout points and ranks 2, 4 and 8. Effectivity ranged from 1.181 to 53.766.

Each method used twelve nonlinear training solves and the same thirty holdouts. The errors below are maxima over those holdouts. D added one drive sensitivity per chosen point. Recorded solve times include reused checkpoints at their original cost.
Across the holdouts, the reference reaction-field norm was 0.506–8.330% of the applied-field norm at the observation points. Reaction-field percentages use that smaller reference norm.

| Method | Metric | Rank (solves) at 5% | Rank (solves) at 2% | Rank (solves) at 1% |
|---|---|---:|---:|---:|
| A | Total field | 6 (5) | 7 (6) | 7 (6) |
| A | Reaction field | – | – | – |
| A | Magnetization energy | 6 (5) | 7 (6) | 7 (6) |
| C | Total field | 5 (4) | 7 (6) | 12 (11) |
| C | Reaction field | – | – | – |
| C | Magnetization energy | 2 (1) | 3 (2) | 4 (3) |
| D | Total field | 5 (2) | 9 (4) | 17 (8) |
| D | Reaction field | – | – | – |
| D | Magnetization energy | 3 (1) | 3 (1) | 5 (2) |

| Method | Final rank | Total field | Reaction field | Magnetization energy | Full solves (s) | Tangents (s) | Sweeps (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 13 | 0.262% | 28.572% | 0.092% | 28.43 | 0.00 | 0.00 |
| C | 13 | 0.882% | 108.484% | 0.156% | 36.32 | 0.00 | 312.35 |
| D | 25 | 0.372% | 46.012% | 0.065% | 36.31 | 2.58 | 436.27 |

## FFAG full-yoke fine remesh

The fine Netgen mesh of the canonical annulus uses 1,647 affine tetrahedra and 10,989 order-1 HDiv degrees of freedom. The maximum element size was 0.31 m. Three conforming axial layers span the yoke thickness. The mesh passed the quality check with positive orientations and a minimum scaled Jacobian of 0.205.

The material calculation gave α = 0.864290. The residual estimate covered all 30 checks across ten holdouts at ranks 2, 4 and 8.

| Rank | Checks | Minimum effectivity | Median effectivity | Maximum effectivity |
|---:|---:|---:|---:|---:|
| 2 | 10 | 1.183 | 7.117 | 27.259 |
| 4 | 10 | 1.208 | 11.085 | 68.134 |
| 8 | 10 | 1.168 | 9.023 | 23.645 |

A (log-uniform sampling), B (Bayesian selection), C (residual greedy) and D (residual greedy with drive sensitivities) each used twelve nonlinear training solves and were evaluated on the same thirty holdouts as the coarse check. The reference reaction-field norm was 0.065% to 1.190% of the applied-field norm. Errors are holdout maxima. Training solve times charge reused checkpoints at their recorded cost.

| Method | Final rank | Reaction field | Total field | Magnetization energy | Full solves (s) | Tangents (s) | Sweeps (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 13 | 30.728% | 0.056% | 0.068% | 180.66 | 0.00 | 0.00 |
| B | 13 | 15.902% | 0.184% | 0.291% | 153.16 | 0.00 | 0.77 |
| C | 13 | 165.184% | 0.186% | 0.045% | 233.90 | 0.00 | 1876.51 |
| D | 25 | 189.918% | 0.214% | 0.037% | 225.56 | 15.34 | 2703.10 |

At twelve solves, B had the lowest maximum reaction-field error (15.902%).
Every measured maximum reaction-field error exceeded 5%.

Each entry gives the smallest measured rank and the solve count at that rank.

| Method | Metric | Rank (solves) at 5% | Rank (solves) at 2% | Rank (solves) at 1% |
|---|---|---:|---:|---:|
| A | Reaction field | – | – | – |
| A | Total field | 2 (1) | 2 (1) | 4 (3) |
| A | Magnetization energy | 2 (1) | 6 (5) | 7 (6) |
| B | Reaction field | – | – | – |
| B | Total field | 2 (1) | 2 (1) | 3 (2) |
| B | Magnetization energy | 2 (1) | 3 (2) | 4 (3) |
| C | Reaction field | – | – | – |
| C | Total field | 2 (1) | 2 (1) | 7 (6) |
| C | Magnetization energy | 2 (1) | 2 (1) | 3 (2) |
| D | Reaction field | – | – | – |
| D | Total field | 3 (1) | 3 (1) | 7 (3) |
| D | Magnetization energy | 3 (1) | 3 (1) | 3 (1) |
