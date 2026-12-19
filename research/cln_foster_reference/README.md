# Continuum Foster references

The Wolfram Language driver reconstructs 40 paired elements from each
positive discrete Foster measure. Run `wolframscript -file reference.wls
results.json`. The intermediate exports share the output filename prefix.
Each element row contains normalized resistance and inductance in that
order. One-based row j contains R_(2j-2) and L_(2j-1).

For normalized admittance Y(s) = sum w/(1+s x), the Jacobi operator
has spectral nodes x, weights w, and total mass M. The implementation
uses squared Givens updates to insert each node into the leading Jacobi
block. An insertion changes only the active leading coefficients plus a
scalar carry, so retaining k stages costs O(k) per node. The first entry
of the squared coupling array stores M. The remaining entries store
the squared off-diagonals b_j^2. With d_j the forward LDL pivots,
R_0 = 1/M, L_(2j-1) = R_(2j-2) d_j, and
R_(2j) = R_(2j-2) d_j^2/b_j^2.

- W. B. Gragg and W. J. Harrod, *The numerically stable reconstruction
  of Jacobi matrices from spectral data*, Numerische Mathematik 44,
  317–335 (1984).
- W. Gautschi, *Algorithm 726: ORTHPOL*, ACM TOMS 20, 21–62 (1994).
  [Preprint](https://arxiv.org/abs/math/9307212)

## Measures and normalization

- Half slab, unit thickness and unit diffusivity parameter. The
  odd-mode nodes are x = 4/[pi^2 (2m-1)^2], with w = 2x.
  The partial fractions sum to tanh(sqrt(s))/sqrt(s). The closed
  forms are R_(2j-2) = 4j-3 and L_(2j-1) = 1/(4j-1).
- Long cylinder, with resistance in units of 1/(pi sigma r^2)
  and inductance in units of mu/pi per unit length. If z_m is a
  positive zero of J0, x = 1/z_m^2 and w = 4x. The continued
  fraction for the Bessel ratio gives R_(2j-2) = 2j-1 and
  L_(2j-1) = 1/(8j).
- Square prism, with resistance in units of 1/(sigma a^2)
  and inductance in units of mu per unit length. Integrating the
  orthonormal Dirichlet sine mode on the unit square gives zero
  for either even index and 8/(pi^2 mn) for odd m and n. Squaring
  the integral gives w = 64/(pi^4 m^2 n^2).
  The Laplacian eigenvalue is pi^2(m^2+n^2), so
  x = 1/[pi^2(m^2+n^2)] in units of mu sigma a^2.
  The script combines repeated eigenvalues and includes the entire
  shell at each cutoff m^2+n^2. For the lab memo, a = 1 mm,
  mu = 100 mu0 and sigma = 1e4 S/m.

## Error budget

The script replaces the omitted positive measure by one node with the
same mass and first moment. The unit mass follows from Parseval. The
normalized first moments are 1/3 and 1/8 for the slab and cylinder. For
the square, summing one index uses
sum_(n odd) 1/(n^2+m^2) = pi tanh(pi m/2)/(4m).
Subtracting the tanh asymptote leaves an exponentially convergent
correction to the odd zeta sums.

`arithmetic_relative` compares 32- and 50-digit evaluations of the
same spectrum. `previous_relative` compares the preceding cutoff to
the current one. `closed_form_relative` compares each analytic case
with its infinite-series answer. The JSON stores rounded display
values and errors calculated before rounding. The square cutoff
differences are empirical truncation estimates. For the first moment
beyond the two matched moments, the leading omitted strip term
scales as cutoff^(-5/2). Subject to that asymptotic model and a locally
linear response of the ladder, the next tail is estimated by the
last-cutoff change divided by 31 for a fourfold cutoff increase.
No interval certificate is computed.

The fixture compares the squared Givens method, moment QD, and plain
Lanczos against exact rational Lanczos. `digits_lost_at_16` records
max(0, 16 + log10(relative error)) for each element.


## Results

The maximum relative errors across all 40 stages at 2048 modes are
4.20e-4 for the slab and 4.47e-4 for the cylinder. The corresponding
maximum arithmetic differences are 1.18e-32 and 3.63e-30. At the
largest square cutoff the arithmetic difference is at most 9.98e-33.

The square run uses cutoffs 8192, 32768, 131072, 524288 and 2097152.
All 18 values covered by equation (17) of the lab memo fall inside
its published intervals at the largest cutoff, with the row-to-index
mapping above. The asymptotic tail estimate stays below 1e-6 through
stage 17 and below 1e-10 through stage 5. At stage 30 it is about
6.0e-5, and at stage 40 it is about 5.4e-4.

| Stage | Slab R, L | Cylinder R, L | Square R, L | Square estimated max tail |
| ---: | --- | --- | --- | ---: |
| 1 | 1, 0.3333333333 | 1, 0.125 | 1, 0.03514425374 | 0 (matched moment) |
| 5 | 17, 0.05263157895 | 9, 0.025 | 6.924473411, 0.01057481650 | 3.20e-11 |
| 10 | 37.00000001, 0.02564102565 | 19, 0.01250000001 | 12.48306491, 0.004841213006 | 8.88e-9 |
| 20 | 77.00002347, 0.01265823283 | 39.00001353, 0.006250002792 | 17.20242692, 0.004533410059 | 2.60e-6 |
| 30 | 117.0023278, 0.008403559314 | 59.00127748, 0.004166773337 | 19.52421192, 0.003639088080 | 6.00e-5 |
| 40 | 157.0581135, 0.006291946841 | 79.03112578, 0.003126394404 | 23.15030362, 0.002441655006 | 5.36e-4 |

In the eight-pole fixture, QD reaches about 1.03e-6 relative error
at 16 digits (about ten digits lost) and 1.47e-62 at 70 digits.
RKPW and plain Lanczos both stay below 1e-16 at 16 digits and
below 1e-69 at 70 digits on this fixture.

All 18 square values lie inside the lab memo intervals. For L1 through
L15 in ladder order, the relative excess above the lower endpoint
ranges from 4.23e-13 to 1.19e-8. R16, L17 and R18 lie progressively
farther inside the intervals. The supplemental result field
`square_memo_endpoints` gives the relative excess and the position in
units of the half-width from the midpoint, where -1 is the lower endpoint.

For the two latest successive-cutoff ratios, the nonzero changes
through stage 10 give ratios of about 30.9–32.0. At stages 30–40
the ratios span about 26–42, and approach 26–28 for the final ratio.
The wider spread and departure from 32 make the stage 30 and 40
tail estimates rougher.

## Verified enclosures

The interval driver encloses 21 square-prism stages with a rectangular
odd-index cutoff of 255. At stage 22 the positivity check stops
the interval recurrence. The 300-digit bounds nest inside the 150-digit
bounds. The square widths are effectively unchanged at the displayed
precision. On the same moments, endpoint intervals gave narrower
bounds than centered intervals at stages 10, 20 and 21.

All 18 enclosures overlap their intervals in equation (17) of the lab
memo. The JSON records each width ratio, both precision runs, checked
analytic cases and exact outward decimal endpoints.
See [the derivation and reproduction command](VERIFIED.md).

| Stage | R enclosure | L enclosure | Upper relative widths R, L |
| ---: | --- | --- | --- |
| 1 | [1.000000000000, 1.000000000000] | [0.035144252110, 0.035144253762] | 0, 4.70E-8 |
| 2 | [2.642574703680, 2.642575608089] | [0.017569649030, 0.017569682965] | 3.43E-7, 1.94E-6 |
| 3 | [4.491099517615, 4.491135439138] | [0.011541442536, 0.011541728522] | 8.00E-6, 2.48E-5 |
| 4 | [6.276934861572, 6.277380138740] | [0.009024847692, 0.009026333262] | 7.10E-5, 1.65E-4 |
| 5 | [6.922589688199, 6.924998709086] | [0.010569730483, 0.010576504084] | 3.48E-4, 6.41E-4 |
| 6 | [5.358970905176, 5.364300208672] | [0.009196047600, 0.009210288451] | 9.95E-4, 1.55E-3 |
| 7 | [8.714364537873, 8.738683215235] | [0.006550509616, 0.006579888079] | 2.80E-3, 4.49E-3 |
| 8 | [8.684138466541, 8.743401430713] | [0.008413027095, 0.008496199171] | 6.83E-3, 9.89E-3 |
| 9 | [8.032597440947, 8.141034144536] | [0.005820185236, 0.005926895841] | 1.35E-2, 1.84E-2 |
| 10 | [12.271504555547, 12.613907172553] | [0.004725826849, 0.004914731464] | 2.80E-2, 4.00E-2 |
| 11 | [11.185755409850, 11.793619318857] | [0.006199082947, 0.006647303708] | 5.44E-2, 7.24E-2 |
| 12 | [9.955927684906, 10.874568481606] | [0.004348621413, 0.004861220065] | 9.23E-2, 1.18E-1 |
| 13 | [13.859264485687, 16.138920946157] | [0.003888290219, 0.004753997758] | 1.65E-1, 2.23E-1 |
| 14 | [10.160621427632, 13.007922049812] | [0.004628577753, 0.006266402431] | 2.81E-1, 3.54E-1 |
| 15 | [11.404469992656, 16.698696685882] | [0.003118125571, 0.005010570967] | 4.65E-1, 6.07E-1 |
| 16 | [9.505514130971, 16.948438811557] | [0.003684592502, 0.007431037726] | 7.84E-1, 1.02E+0 |
| 17 | [9.203101257869, 21.735281511235] | [0.002080933204, 0.005927700381] | 1.37E+0, 1.85E+0 |
| 18 | [8.196172130063, 29.975145928473] | [0.002264284618, 0.011065784037] | 2.66E+0, 3.89E+0 |
| 19 | [5.538635286332, 36.628915146537] | [0.001231754760, 0.011681846733] | 5.62E+0, 8.49E+0 |
| 20 | [4.890287814773, 84.933380764672] | [0.001016089384, 0.035028197167] | 1.64E+1, 3.35E+1 |
| 21 | [2.640439848213, 225.800356588104] | [0.000495761781, 0.118286293646] | 8.46E+1, 2.38E+2 |
