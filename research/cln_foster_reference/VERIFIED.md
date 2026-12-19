# Verified continuum Cauer enclosures

Run `wolframscript -file verified.wls verified.json` from this directory.
The driver uses Wolfram Language interval arithmetic. It also evaluates
the slab and cylinder as independent analytic checks of the ladder map.

## Square Foster moments

For odd positive indices m and n, the weight is
`64/(pi^4 m^2 n^2)` and the node is `1/(pi^2 (m^2+n^2))`.
The odd reciprocal-square sum is `pi^2/8`, so the product of two such
sums gives total mass 1. The driver checks this symbolic identity.

For the scaled node `y = 2/(m^2+n^2)`, put `z=m^2(1-t)` and write

```text
F(z) = sum_(n odd) 1/[n^2 (n^2+z)]
     = pi^2/(8z) - pi tanh(pi sqrt(z)/2)/(4 z^(3/2)).
```

Use partial fractions and subtract the even terms from the
positive-integer coth partial fraction
`sum_(n>=1) 1/(n^2+a^2) = (pi a coth(pi a)-1)/(2 a^2)`.
The constant terms cancel and
`coth(x)-coth(x/2)/2=tanh(x/2)/2`.

For k ≥ 1, the scaled moment is `64*2^k/pi^4` times
`sum_(m odd) m^(-2k) [t^(k-1)] F(m^2(1-t))`. The resolvent starts at
the first reciprocal power, so the coefficient index is k−1.
With `A_j=(3/2)_j/j!` and `Z_odd(s)=(1-2^(-s)) zeta(s)`, the
identity `tanh(u/2)=1-2/(1+exp(u))` gives three contributions
before multiplication by `64*2^k/pi^4`.

```text
pi^2/8 Z_odd(2k+2)
- pi/4 A_(k-1) Z_odd(2k+3)
+ pi/2 sum_(m odd) m^(-2k-3) [t^(k-1)]
       (1-t)^(-3/2)/(1+exp(pi m sqrt(1-t))).
```

For the finite correction, expand `E=exp(-pi m sqrt(1-t))` by
matching coefficients in `E'=(-pi m sqrt(1-t))' E`. Compute
`E/(1+E)` by triangular series division and convolve with A.
The driver checks the resulting coefficients against direct
differentiation at three indices.

On `|t|=1/2`, the principal square root obeys
`Re sqrt(1-t) = sqrt((|1-t|+Re(1-t))/2) >= 1/sqrt(2)`.
Thus `|(1-t)^(-3/2)| <= 2 sqrt(2)` and
`|1/(1+exp(pi m sqrt(1-t)))| <= 1/(exp(m)-1) <= 2*2^(-m)`.
The denominator has no zeros on or inside the disk. Cauchy's
estimate multiplies the two bounds by `2^(k-1)` for the
coefficient. For odd cutoff C, the sum of `2^(-m)` over odd m > C
is `2^(-C)/3`. Bounding `m^(-2k-3)` by `(C+2)^(-2k-3)` and
rounding the prefactor up gives the symmetric moment radius
`16 * 4^k * 2^(-C) / (C+2)^(2k+3)`.

For the power sums, apply Euler–Maclaurin at N = 256 through order
2r = 512. Add the integral from N to infinity, half the Nth term
and the Bernoulli corrections to the sum through N−1. The Fourier
series gives `|B_(2r)({x})| <= |B_(2r)|`. Integrating the absolute
`2r`th derivative of `x^(-s)` bounds the remainder by the
magnitude of the last Bernoulli correction,
`|B_(2r)| (s)_(2r-1) / ((2r)! N^(s+2r-1))`. The Bernoulli
corrections and both remainder radii are exact rationals before
conversion to intervals. The scaled ladder uses `2 pi^2` to
convert inductances back to the normalization in the README.

## Moment-to-element map

Write the positive Stieltjes fraction of the scaled admittance with
successive coefficients `q_1,e_1,q_2,e_2,...` and numerator M₀.
The quotient-difference algorithm starts with
`q_1^(n) = M_(n+1)/M_n` and `e_0^(n) = 0`. It uses

```text
e_j^(n) = q_j^(n+1) - q_j^(n) + e_(j-1)^(n+1)
q_(j+1)^(n) = q_j^(n+1) e_j^(n+1) / e_j^(n).
```

The desired coefficients are at n = 0. To see the origin of the
recurrences, let `D_j^(n)` be the j by j determinant with entries
`M_(n+a+b)` for zero-based a and b, and let `D_0^(n)=1`.
Then q is `D_j^(n+1) D_(j-1)^(n)/(D_j^(n) D_(j-1)^(n+1))`
and e is `D_(j+1)^(n) D_(j-1)^(n+1)/(D_j^(n) D_j^(n+1))`.
The first recurrence follows from the Desnanot–Jacobi identity on
these determinants and the second by cancellation. The largest
moment index for q_j^(0) is 2j−1.

Contracting consecutive levels gives Jacobi diagonals q₁ and
`e_(j-1)+q_j` thereafter, with squared off-diagonal `q_j e_j`.
The driver checks the contraction algebra symbolically. The forward
LDL pivot is q₁ initially and then
`e_(j-1)+q_j-q_(j-1) e_(j-1)/q_(j-1)=q_j` by induction.
Thus the README recurrence becomes `R_0=1/M_0`,
`R_(2j)=R_(2j-2) q_j/e_j`, and `L_(2j-1)=R_(2j-2) q_j/scale`.
Rescaling the nodes divides both the pivot and the Jacobi
off-diagonal by the same factor, so resistance is invariant.

## Checks and recorded widths

The analytic checks use exact Taylor coefficients of the slab
admittance and exact series division for the cylinder Bessel ratio.
These coefficients sum each complete measure. The slab mutation
uses eight modes for the first stage, removes the exact residual,
and checks that R₀ fails before restoring the residual.

Intervals are propagated from the moments to the elements. A stage
requires strictly positive divisors and a strictly positive pivot.
The default runs use the same odd-index cutoff and 300 and 600 digits.
The 100-stage records use 1000 and 2000 digits at cutoff 1023. Decimal
endpoints use exact arithmetic on the binary endpoints with floor
for the lower bound and ceiling for the upper bound. Relative width
uses the exported width divided by its positive lower endpoint.
The memo comparison uses the printed endpoints from equation (17).
The archived point comparison covers the 40 archived stages and uses
the stored cutoff-change estimate
divided by 31, the arithmetic estimate, and a relative allowance of
2^(-52) for the machine-rounded archived values.
