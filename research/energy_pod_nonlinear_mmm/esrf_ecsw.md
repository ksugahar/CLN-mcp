# ESRF Example 6 element ECSW

One fused-iron, order-one HDiv mesh generated with `maxh=0.08` m had 1,686
tetrahedra and 12,093 DOFs. Radia 5.6.0 and the matched
Netgen/NGSolve 6.2.2608.post2003 wheels ran on Windows CPU with six NGSolve
threads. This mesh differs from the migration mesh (1,733 elements and
12,378 DOFs). Its SHA-256 is
`73d5ae2641a1ceb742f7390e65e7f82b0f499d3f4372fbc92ba45c98719cb138`.
The reference set was computed on this mesh for this study. All reference
solves used an internal Newton tolerance of 1e-7 and passed the existing
1e-6 true relative residual guard.
The full nonlinear training drives were 0.5, 1.414, 4, 11.314 and 32.
The holdout drives were 2.378, 6.727 and 19.027.

The family-c energy POD uses the existing linear direction and nonlinear
training states. The sweep used ranks 4, 5.
No unsampled rank from 1 through 6 met the study's joint 5% rule on
total field, reaction field and magnetization energy across all three
holdouts. Worst-case unsampled magnetization energy errors at ranks 4
and 5 were 8.8% and 7.8%. These ranks were selected for measurement.
The same-rank unsampled comparisons quantify the extra error from ECSW.

Following [Farhat, Chapman and Avery (2015)](https://doi.org/10.1002/nme.4820),
the training matrix stacks projected element material forces from all five
training states. The target is the sum over elements. Greedy positive
residual correlation selects candidate elements, with an NNLS refit after
each addition. The reported residual is relative to the Euclidean norm
of that target. The sweep records tolerance crossings and reached
candidate budgets of 1%, 3%, 10% and 30%, rounded up. The sample count
counts strictly positive weights after each refit.

Each element weight multiplies its material energy, residual and tangent.
The projected demagnetization operator and applied load are exact within
the reduced model. The damped Newton relative residual criterion is 1e-6.
The solver checks the tangent at every Newton iterate, including the
converged iterate. An unsuccessful solve reports its failure and uses
no regularization. The tangent minimum is the smallest eigenvalue of the
symmetrized reduced tangent in basis coordinates over all Newton iterates
and holdouts. The stored basis is orthonormal in the initial linear
energy metric to roundoff, so the unsampled initial linear stiffness
has unit eigenvalues in these coordinates.

The three error columns in each group are total field, reaction field
and magnetization in the existing energy norm. Each number is the
maximum across the three holdouts. Online seconds are the median across
holdouts and include Newton and tangent checks. They are diagnostic for
this mesh and run. The experiment establishes no general speed or
accuracy result for other meshes, load paths or material laws.

| Rank | Samples / elements | Relative NNLS residual | Errors vs FOM [%] | Errors vs unsampled ROM [%] | Converged | Newton steps (max) | Tangent minimum | Online [s] |
| ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: |
| 4 | 1686/1686 | — | 1.4 / 1.52 / 8.77 | — | 3/3 | 5 | 1.03 | 1.57 |
| 4 | 3/1686 | 0.0557 | 2.62 / 3.12 / 6.99 | 1.55 / 1.85 / 5.44 | 3/3 | 6 | 0.991 | 0.0017 |
| 4 | 5/1686 | 0.0231 | 2.71 / 3.23 / 12.1 | 1.65 / 1.97 / 4.08 | 3/3 | 5 | 1 | 0.00387 |
| 4 | 7/1686 | 0.00813 | 2.54 / 3.03 / 11.2 | 1.48 / 1.76 / 3.79 | 3/3 | 6 | 1.01 | 0.0053 |
| 4 | 8/1686 | 0.00264 | 2.29 / 2.72 / 11.9 | 1.21 / 1.45 / 3.53 | 3/3 | 6 | 1 | 0.00486 |
| 4 | 10/1686 | 0.000792 | 2.01 / 2.4 / 11.5 | 0.934 / 1.12 / 3.08 | 3/3 | 6 | 1.01 | 0.00586 |
| 4 | 15/1686 | 6.1e-05 | 1.3 / 1.55 / 10.5 | 0.634 / 0.922 / 2.03 | 3/3 | 5 | 1.03 | 0.0098 |
| 4 | 14/1686 | 2.81e-05 | 1.45 / 1.59 / 10.6 | 0.66 / 0.959 / 2.12 | 3/3 | 4 | 1.03 | 0.0101 |
| 4 | 20/1686 | 3e-16 | 1.6 / 1.73 / 10.1 | 0.445 / 0.647 / 1.5 | 3/3 | 4 | 1.02 | 0.0129 |
| 5 | 1686/1686 | — | 0.81 / 1.05 / 7.79 | — | 3/3 | 5 | 1.03 | 1.58 |
| 5 | 5/1686 | 0.057 | 2.82 / 3.37 / 7.19 | 2.19 / 2.62 / 4.89 | 3/3 | 6 | 1.01 | 0.00253 |
| 5 | 5/1686 | 0.024 | 2.69 / 3.2 / 10.1 | 2.05 / 2.45 / 4.87 | 3/3 | 5 | 1 | 0.0034 |
| 5 | 8/1686 | 0.00577 | 1.94 / 2.32 / 9.41 | 1.31 / 1.56 / 3.19 | 3/3 | 5 | 1.01 | 0.0051 |
| 5 | 11/1686 | 0.00132 | 1.64 / 1.95 / 9.43 | 0.997 / 1.19 / 2.51 | 3/3 | 5 | 1.01 | 0.00814 |
| 5 | 12/1686 | 0.000673 | 1.55 / 1.85 / 9.3 | 0.914 / 1.09 / 2.34 | 3/3 | 6 | 1.01 | 0.0086 |
| 5 | 15/1686 | 0.000202 | 1.22 / 1.46 / 9.23 | 0.582 / 0.811 / 1.75 | 3/3 | 5 | 1.07 | 0.0107 |
| 5 | 15/1686 | 6.99e-05 | 1.1 / 1.32 / 8.89 | 0.523 / 0.761 / 1.55 | 3/3 | 6 | 1.04 | 0.0107 |
| 5 | 22/1686 | 7.18e-07 | 0.749 / 0.84 / 8.55 | 0.191 / 0.278 / 1.07 | 3/3 | 6 | 1.01 | 0.012 |

The [results JSON](esrf_ecsw.json) contains every tolerance crossing,
element ID and weight, holdout error, convergence status, tangent
eigenvalue minimum at each Newton iterate and online timing.

The training matrix has rank × 5 rows: 20 at rank 4 and 25 at rank 5. A nonnegative least-squares fit needs at most that many elements, so the sample counts here are bounded by the number of training rows, not by the mesh. At rank 4 the 20-element set reproduces the training rows to rounding, and the greedy selection then stops because no positive correlation remains. Candidate budgets of 3%, 10% and 30% were therefore not reached at either rank. The remaining difference from the unsampled model at the largest sets is holdout generalization error from five training states. Reducing it requires more training states, not a tighter tolerance. The errors against the full model combine truncation and sampling errors and are not monotonic in the sample count: at rank 4 the magnetization error is 7.0% with 3 elements and 10.1% with 20, against 8.8% unsampled. Only the comparison with the unsampled model measures the ECSW error.
