# Energy-based POD and CLN in Wolfram Language

Run from the repository root with Wolfram Language 14.2 or a compatible release.

```sh
wolframscript -file research/energy_pod_wls/study.wls results.json
```

In Mathematica, use `Get` on `study.wls`, then evaluate `equivalence[MachinePrecision]` or `equivalence[50]`. Load `passivity.wl` from the same directory and evaluate `passivityStudy[]` for the expansion-point audit.

This folder compares energy-based POD with CLN. For energy-based POD itself, see [radia-mcp](https://github.com/ksugahar/Radia/tree/main/packages/radia-mcp).

## Snapshots and projection

For the slab, NGSolve assembles a 24-cell linear FE pencil `K + s M` and port `b`. For each order from one to three, the Taylor snapshots at zero are successive applications of `-K^-1 M` to `K^-1 b`. With `K = R^T R`, multiplying each snapshot by `R` turns its energy inner product into the ordinary dot product. The snapshot Gram eigendecomposition gives the POD modes in those coordinates. Project both matrices and the port with the same basis and evaluate the reciprocal port compliance. Keeping all the independent modes preserves the snapshot span. CGS2 and Arnoldi give independent bases for that span.

The Cauer recurrence builds magnetic and electric field directions in the same energy coordinates. Their energies give the ladder elements. Evaluating the continued fraction gives a separate impedance calculation. Changing the expansion point changes the snapshots. Multipoint resolvents need not match the same zero-frequency moments.

The cylinder uses a graded 12-cell cubic FE mesh and exports the diagonal stiffness in mass-orthonormal coordinates.

To regenerate the FE inputs and Python reference with NGSolve, NumPy and SciPy, run `python research/energy_pod_wls/export.py`. The slab entries are exact ratios of the assembled binary64 values. The 50-digit run starts with those same entries and increases arithmetic precision on that fixed pencil. The cylinder fixture stores round-trip binary64 values in modal coordinates.

## Python and Wolfram comparison

The maximum differences below cover slab orders 1–3 and all the methods and mutations. Relative differences use Python magnitudes above 1e-10 because several defects are at the floating-point floor.

| Quantity | Maximum absolute difference | Maximum relative difference |
|---|---:|---:|
| Impedance defect vs ladder | 1.78e-15 | 1.51e-15 |
| Taylor moment defect | 5.48e-13 | 5.24e-11 |
| Impedance defect vs full | 2.73e-12 | 9.31e-14 |
| Basis orthogonality defect | 1.01e-12 | 1.24e-16 |

At order three, the Wolfram POD impedance defect versus the ladder was 8.54e-16, and the Arnoldi moment defect was 2.88e-15. At 50-digit working precision on the fixed pencil, these calculated defects fall below 2e-60 and 4e-53, respectively. The order-three impedance defect versus the full model remains about 2.58 over the positive-real comparison band. The three omission/truncation mutations each produce an order-three ladder defect above 1.06. Doubling the mass operator produces a ladder defect of 0.994, and multipoint sampling gives a moment defect of 3.76e-4.

## Passivity in the physical Laplace variable

The audit uses real Galerkin congruence on the unshifted pencil. In energy coordinates the full stiffness is the identity, the mass operator is diagonal, and a reduced model uses Q Q^T, Q A Q^T and Q b for row basis Q. For these full-rank real bases the two energies remain positive for any snapshot shift. The collocated compliance g(s) = b_r^T (K_r + s M_r)^-1 b_r is positive real. Derived port quantities require their own argument. This is the congruence argument used in PRIMA. [Odabasioglu, Celik and Pileggi, IEEE TCAD](https://doi.org/10.1109/43.712097).

The fixed bases use three Krylov directions at zero, a positive shift, and two negative shifts respectively halfway to and halfway beyond the first full-pencil pole. The complex case uses a purely imaginary shift of magnitude equal to that pole, then splits the real and imaginary snapshot parts. The control projects the same three complex Krylov directions by plain transpose, so symmetry can survive while reality and positivity guarantees are lost.

The physical port is reciprocal compliance for the slab and normalized admittance for the cylinder. The slab pole calculation uses the pencil compressed to the nullspace of the projected port, since zeros of compliance are poles of its reciprocal. The cylinder admittance has the projected pencil poles. Its nonnegative feedthrough follows from the full FE floor and the Galerkin bound on the mass-inverse port quadratic form. Each record includes the relative symmetry defects, minimum eigenvalues divided by matrix norm for real bases, the physical poles, and the minimum real part divided by the maximum modulus over DC and 1001 log-spaced imaginary-axis points. The frequency range is 0.001 to 10000 times the magnitude of the first full-pencil pole.

The sign certificates apply throughout the right half-plane. They use the following real rational representations, with coefficients evaluated numerically from the reduced matrices.

- Cylinder: Y(s) = d + sum w_i/(s + r_i), where d = 1 - b_r^T M_r^-1 b_r/volume, r_i > 0 and w_i >= 0. The constant is the feedthrough and the weights are ordinary residues.
- Slab: Z(s) = Z(0) + slope s + sum w_i s/(s + r_i), where Z(0) > 0, slope > 0, r_i > 0 and w_i >= 0. The weights come from squared port couplings in the Schur complement. The ordinary residues are -r_i w_i. Each Foster term has nonnegative real part in the right half-plane.

The record includes all poles, coefficients and ordinary residue signs, and the certificate applies to the real-basis models. The imaginary-axis margins are sampled diagnostics.

The separate Cauer audit uses the shifted compliance pencil at q = s - s0. It records its poles and the signs of each L/R pair from the field recursion for real shifts. A positive pole in q rules out an all-positive Stieltjes ladder in q. For the complex shifts the shifted compliance poles are nonreal and real element signs are inapplicable. This audit concerns the underlying compliance, which determines the slab impedance and enters the affine cylinder admittance.

| Physical-variable audit across real bases | Slab | Cylinder |
|---|---:|---:|
| Models with a positive-real sign certificate | 5 / 5 | 5 / 5 |
| Largest relative matrix symmetry defect | 5.60e-17 | 2.24e-17 |
| Smallest normalized stiffness eigenvalue | 1.00 | 1.00 |
| Smallest normalized mass eigenvalue | 1.31e-3 | 5.76e-3 |
| Smallest sampled real part divided by peak modulus | 7.71e-4 | 2.04e-2 |

The zero, positive and milder negative shifts produced all-positive L/R pairs on both pencils. With the indefinite shift the first L was negative and the remaining L/R signs were positive on both pencils. Their physical poles stayed negative. Both complex plain-transpose controls had nonreal physical poles, including a cylinder pole near -112.99 - 9.17 i. The sampled real-part ratios stayed positive for these controls (8.37e-4 for the slab and 6.22e-2 for the cylinder). The nonreal poles demonstrate loss of the real transfer structure even though this imaginary-axis scan did not find a negative real part.

## Expansion-point CLN = Galerkin projection onto the full shifted-Taylor span

Run `wolframscript -file research/energy_pod_wls/study.wls shifted.json shifted` from the repository root. The study uses 50-digit working arithmetic on the same exported FE pencils. The four shifts are 0, 1, -1/2 and i in units of the magnitude of the first full-pencil pole. The dense comparison uses 401 log-spaced imaginary-axis frequencies in the same units, from 0.001 through 10000.

Set B = K + s0 M and A = B^-1 M. The first three Taylor snapshot directions are B^-1 b, A B^-1 b and A^2 B^-1 b, up to alternating signs. In the shifted CLN field recurrence each new magnetic direction adds the next power of A with nonzero coefficient. This gives the same nested subspaces as the snapshots. Any full-rank basis of that span gives the same Galerkin model, including POD that retains every mode. The energy metric affects mode selection when POD is truncated. Krylov order truncation drops higher Taylor directions, while POD truncation keeps the dominant singular directions. These choices generally give different reduced spaces and transfers. Congruence makes the transfer invariant under an invertible change of basis, and port-started Lanczos on the shifted reduced pencil gives the same continued fraction before breakdown. Inclusion of the first n Taylor directions in the trial space gives n matched Taylor coefficients on each side of the symmetric bilinear transfer, for 2n matching compliance moments. The slab impedance follows by reciprocation and the cylinder admittance by its affine port formula.

For the complex shift, both routes split the real and imaginary parts and keep all six independent real directions. The POD metric for this split is the Hermitian part of B on real vectors. The first three pairs of the six-pair ladder in the complex shifted coordinate agree element by element with the three-stage complex field recursion. The three-stage ladder on its own is the complex plain-transpose model, with the loss of real transfer structure seen in the earlier passivity control. The real split model matches six compliance moments at each of the complex shift and its conjugate. Its formal shifted ladder coefficients can be complex. In the Wolfram record, the largest relative prefix errors were 9.40e-73 for the slab and 2.32e-61 for the cylinder, and conjugate-shift moment defects were below 4e-67. SciPy independently reproduced the cylinder prefix.

Indefinite shifts are outside this equivalence run. An indefinite B defines no energy inner product for POD. For a nonsingular B and a recurrence that reaches the requested rank, the span identity and basis invariance still apply with any positive-definite metric that retains the full span.

| Pencil | Shift | Maximum principal angle (rad) | Transfer difference | Largest L/R difference | Error if ladder uses s in place of s-s0 |
|---|---:|---:|---:|---:|---:|
| Slab | 0 | <1e-30 | <1e-30 | <1e-30 | <1e-30 |
| Slab | 1 | <1e-30 | <1e-30 | <1e-30 | 0.713 |
| Slab | -1/2 | <1e-30 | <1e-30 | <1e-30 | 0.450 |
| Slab | i | <1e-30 | <1e-30 | <1e-30 | 0.803 |
| Cylinder | 0 | <1e-30 | <1e-30 | <1e-30 | <1e-30 |
| Cylinder | 1 | <1e-30 | <1e-30 | <1e-30 | 0.419 |
| Cylinder | -1/2 | <1e-30 | <1e-30 | <1e-30 | 0.294 |
| Cylinder | i | <1e-30 | <1e-30 | <1e-30 | 0.366 |

The largest transfer difference with all Euclidean POD modes retained was 1.56e-59. Across both routes the first six compliance moments matched the full pencil within 1e-30 relative. Dropping a snapshot or truncating the last POD mode changed the transfer in every row, including truncation in the physical Euclidean metric. The largest confluent angle across the cases fell from 1.80e-3 to 1.81e-5 to 1.81e-7 rad as the offset step fell from 1e-2 to 1e-4 to 1e-6. The full angle vectors, elementwise ladder errors, moment defects and mutations are in [the shifted record](data/shifted.json).

Our interpretation is that shifted CLN takes the full shifted-Taylor Galerkin model, which full-rank snapshot-selected POD also represents, and forces its continued fraction in s-s0 into ladder-circuit form. This realizes the same reduced transfer and adds no accuracy. Substituting physical s into the shifted ladder changes the response at each nonzero shift measured here. The indefinite shifts in the preceding audit also yielded a negative first inductance while the physical projection retained its positive-real certificate. Physical passivity follows from the projected pencil and port; the shifted ladder's element signs concern its realization.
