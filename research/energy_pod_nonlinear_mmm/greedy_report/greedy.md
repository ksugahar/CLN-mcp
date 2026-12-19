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

## FFAG full-yoke remesh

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
