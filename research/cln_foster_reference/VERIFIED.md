# Verified continuum Cauer enclosures

Run `wolframscript -file verified.wls verified.json` from this directory.
The driver uses Wolfram Language interval arithmetic. It also evaluates
the slab and cylinder as independent analytic checks of the ladder map.

## Square Foster moments

For odd positive indices m and n, the weight is
`64/(pi^4 m^2 n^2)` and the node is `1/(pi^2 (m^2+n^2))`.
The odd reciprocal-square sum is `pi^2/8`, so the product of two such
sums gives total mass 1. The driver checks this symbolic identity.

Compute moments of the scaled node `y = 2/(m^2+n^2)` before converting
inductances back to the units in the README. Sum the rectangle
`m,n <= C` for odd C. The upper triangle uses multiplicity two off
the diagonal. For k ≥ 1, either omitted index is greater than C. The
sum of the two strips bounds their union, including the corner twice.
In the strip m > C, the factor
`m^-2 (m^2+n^2)^-k` is at most `m^(-2k-2)` by monotonicity in the
positive base. For decreasing positive f, each term f(m) is bounded
by half its integral on [m−2,m]. Hence

```text
sum_(m odd, m>C) m^(-2k-2) <= 1/[2(2k+1) C^(2k+1)].
0 <= omitted scaled moment <= 8*2^k/[pi^2 (2k+1) C^(2k+1)].
```

The second inequality uses the odd reciprocal-square sum for the
unrestricted index and includes both strips. For k = 1 the upper
bound is `16/(3 pi^2 C^3)`. The driver checks the derivative signs,
the antiderivative and its limit, and the k = 1 integral.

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
The two runs use the same rectangle and 150 and 300 digits. Decimal
endpoints use exact arithmetic on the binary endpoints with floor
for the lower bound and ceiling for the upper bound. Relative width
uses the exported width divided by its positive lower endpoint.
The memo comparison uses the printed endpoints from equation (17).
The archived point comparison uses the stored cutoff-change estimate
divided by 31 plus the arithmetic estimate and compares against the
machine-rounded archived values.
