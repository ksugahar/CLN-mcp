# Continuum Foster references

The retired finite-cutoff driver reconstructed 40 paired elements from each
positive discrete Foster measure. Its archived results remain an input to the
verified drivers and the record test. See [VERIFIED.md](VERIFIED.md) for the
maintained drivers.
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

The interval driver encloses all 40 square-prism stages. It sums one
odd index analytically and truncates only the exponential correction
in the other, at cutoff 1023. The 600-digit bounds nest inside the
300-digit bounds. Both precision runs also enclose all 40 analytic
slab and cylinder stages.

All 18 square enclosures lie inside the corresponding intervals in
equation (17) of the lab memo. The JSON records the width ratios and
exact outward decimal endpoints. The table shows selected stages
with outward display rounding and the relative widths of the full
600-digit enclosures.

See [the derivation and reproduction command](VERIFIED.md).

| Stage | R enclosure | L enclosure | Upper relative widths R, L |
| ---: | --- | --- | --- |
| 1 | [1.000000000000000000, 1.000000000000000000] | [0.035144253738788428, 0.035144253738788429] | 0, 1.82E-321 |
| 2 | [2.642575595601115689, 2.642575595601115690] | [0.017569681692496690, 0.017569681692496691] | 1.33E-320, 7.46E-320 |
| 5 | [6.924473411207768022, 6.924473411207768023] | [0.010574816496634523, 0.010574816496634524] | 1.35E-317, 2.48E-317 |
| 10 | [12.483064847091388779, 12.483064847091388780] | [0.004841212963243704, 0.004841212963243705] | 1.05E-315, 1.49E-315 |
| 15 | [14.124961770510796248, 14.124961770510796249] | [0.004058749288275178, 0.004058749288275179] | 1.37E-314, 1.69E-314 |
| 20 | [17.202389699117695225, 17.202389699117695226] | [0.004533398128857312, 0.004533398128857313] | 8.05E-314, 9.51E-314 |
| 30 | [19.523133496239377334, 19.523133496239377335] | [0.003638861101226301, 0.003638861101226302] | 1.18E-312, 1.33E-312 |
| 40 | [23.138050955137829681, 23.138050955137829682] | [0.002440224315158255, 0.002440224315158256] | 1.28E-311, 1.44E-311 |

### Python implementation

Install `python-flint` and run `python verified.py` from this directory
to regenerate `verified_python.json` with Arb ball arithmetic. The
default run uses odd cutoff 1023 and precisions of 300 and 600 decimal
digits. Each square enclosure intersects the corresponding Mathematica
enclosure. The Python driver also checks the full slab and cylinder
ladders against their closed forms.

### 100-stage records

The 100-stage records use 200 moments per geometry. Generate them
with the same odd cutoff and precision pair.

```sh
python verified.py verified_python_100.json 1023 --stages 100 --digits 1000 2000
wolframscript -file verified.wls verified_100.json 1023 100 1000
```

The table rounds the 2000-digit Arb relative width bounds upward.
Both implementations use the cutoff and working precision shown.

| Stage | R relative width | L relative width | Digits | Odd cutoff |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 1.82E-321 | 2000 | 1023 |
| 10 | 1.05E-315 | 1.50E-315 | 2000 | 1023 |
| 20 | 8.06E-314 | 9.52E-314 | 2000 | 1023 |
| 40 | 1.28E-311 | 1.44E-311 | 2000 | 1023 |
| 60 | 1.97E-309 | 2.22E-309 | 2000 | 1023 |
| 80 | 5.89E-307 | 6.76E-307 | 2000 | 1023 |
| 100 | 3.03E-304 | 3.57E-304 | 2000 | 1023 |

The quotient-difference recurrence amplifies the square tail bounds
as the stage increases. At cutoff 1023, doubling working precision
has little effect on the square widths because the tail bound dominates.
In the Arb analytic checks, the observed precision threshold rose from
253 digits at 40 stages to 601 at 80 and 790 at 100. At 790 digits,
cutoff 125 stopped the square at stage 99 and cutoff 127 reached stage
100 with a relative width of about 1.79 for its inductance. The records
use cutoff 1023 to retain narrow enclosures through stage 100.
