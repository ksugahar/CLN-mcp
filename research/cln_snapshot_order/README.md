# Snapshot order: when energy POD is the CLN

A CLN basis and an energy-based POD basis can come from the same linear
problem. This note separates three choices that decide how close they are:
which snapshots are taken, how they are arranged, and which inner product
is used. It covers linear problems with fixed matrices only.

## Setting

Let $`K`$ be real symmetric positive definite, $`S`$ real symmetric positive
semidefinite, $`b\ne0`$ a single port vector, and $`(K+sS)x(s)=b`$. With
$`A=K^{-1}S`$, $`x_0=K^{-1}b`$ and $`x_{j+1}=Ax_j`$,

```math
 x(j\omega)=x_0-j\omega x_1-\omega^2x_2+j\omega^3x_3+\cdots .
```

$`x_0`$ is the zero-frequency state, and $`(-1)^j\,j!\,x_j`$ is the $`j`$-th
derivative of $`x(s)`$ at $`s=0`$. The series converges only near zero frequency;
the solutions themselves exist at every frequency. The energy product is
$`\langle u,v\rangle=u^TKv`$. For an eddy current problem in conductor
currents, $`K`$ is the resistance matrix and this product is the Joule loss.

Let $`g`$ be the number of independent vectors among $`x_0,x_1,\ldots`$.
All statements concern at most $`g`$ stages. The recursion ends there, and a
program has to stop before it divides by a zero norm. Vectors are compared up
to sign and length. If $`Sx_0=0`$, the response is constant, $`x_0`$ is the
only stage and $`\tau`$ below is zero, so there is nothing to divide.

## Four statements

1. **Derivatives in order give the CLN basis exactly.** Gram–Schmidt of
   $`x_0,x_1,x_2,\ldots`$ in the energy product returns the CLN field
   vectors one by one.
2. **The order matters.** An SVD of the same derivatives, or Gram–Schmidt in
   reverse order, spans the same space once all independent directions are
   used. The single vectors and the truncated spaces generally differ. The
   SVD also depends on how the derivatives are scaled.
3. **Solutions near zero frequency converge to the CLN basis.** Take the
   zero-frequency state and the real and imaginary parts of
   $`x(j\omega_i)`$ at $`\omega_i=\varepsilon a_i`$ with $`r`$ distinct fixed
   positive $`a_i`$ (a frequency and its negative give the same real
   directions). Keep the lengths and apply one SVD in the energy
   product. For $`\varepsilon\to0`$ each of the first
   $`\min(g,2r+1)`$ modes tends to the CLN vector with the same number, with
   an error of $`O(\varepsilon^2)`$. For $`r`$ frequencies there are no
   further independent snapshots, so later modes mean nothing. A greedy choice
   (see below) converges in the same way, vector by vector.
   The first mode is tilted by

```math
 \sin\theta_1=\frac{\sum_i\omega_i^2}{r+1}\,
 \frac{\left\|\,P_\perp\!\left(x_1\frac{\langle x_0,x_1\rangle}{\langle x_0,x_0\rangle}-x_2\right)\right\|}{\|x_0\|}+O(\varepsilon^4),
```

   where $`P_\perp`$ removes the component along $`x_0`$, with all norms and
   products in the energy sense. For $`g\ge2`$ the first mode differs from
   $`x_0`$ at every nonzero frequency, not only near zero (proof below). For
   $`g=1`$, such as $`S`$ proportional to $`K`$, all solutions are parallel and
   there is no tilt.
4. **Keep the snapshot lengths.** If all snapshots are scaled to unit length
   first, the modes mix in the pairs 1–2, 3–4 and so on, and the
   members of a pair do not tend to the CLN vectors for
   $`\varepsilon\to0`$. The space of each complete pair and all before it still
   converges. A last mode without a partner converges on its own, for example
   the third mode with one frequency.

### Why the error is of second order

Expand the snapshots in the orthonormal CLN vectors. Row $`j`$, counted from
zero, starts at order $`\varepsilon^j`$, and only the real or only the
imaginary columns contain this order, depending on whether $`j`$ is even or
odd. With distinct $`a_i`$ the leading coefficients are independent for the
first $`\min(g,2r+1)`$ rows. The squared singular values are therefore
separated as $`\varepsilon^{2j}`$. Neighbouring stages mix with one power from
this grading and one from the opposite parity, and more distant stages have
at least two powers from the grading.

### Why the first mode is never exact

Use the eigenvectors of $`A`$ present in $`x_0`$, with eigenvalues
$`\lambda`$ and $`t=\omega\lambda`$. If $`x_0`$ were a mode, the factor
$`\sum_i(R_i+I_it_i)/(1+t_i^2)`$ would be the same for every $`\lambda`$. Here
$`R=\sum w/(1+t^2)`$ and $`I=\sum wt/(1+t^2)`$ are sums over these eigenvectors
with weights $`w>0`$, so $`I/R`$ is a mean value of $`t`$. For the smallest
$`t_a`$ and the largest $`t_b`$ the two factors differ by a positive multiple of
$`R(t_a+t_b)-I(1-t_at_b)`$, which is positive because $`I/R<t_b`$. Every
frequency contributes with the same sign, so the factors cannot agree when
there are two or more eigenvalues.

## Singular values and energy

In energy coordinates the squared singular value of a mode is the energy it
carries, summed over all snapshots. The energy lost by truncation is the
sum of the dropped squares. This refers to the snapshot set as it was
given: repeating or rescaling snapshots changes the sum. Applying an SVD
to vectors that are already orthonormal returns equal nonzero singular values
and loses the ranking.

Near zero frequency the $`x_j`$ enter with the factor $`\omega^j`$, so the
ranking by energy is the order of the ladder stages. A greedy choice takes the
snapshot with the largest remaining energy, which is a QR factorization with
column pivoting. With the same candidates near zero frequency its spaces also
approach the CLN vectors. With a wide band the ranking belongs to the whole
band and the basis generally leaves the CLN basis. That is the purpose of a
snapshot basis.

## Euclid's algorithm

Write the port admittance as $`Y(s)=b^Tx(s)`$ and, with $`z=s\tau`$,

```math
 \frac{Y(z/\tau)}{Y(0)}=\cfrac{1}{1+\cfrac{c_1z}{1+\cfrac{c_2z}{1+\cdots}}},
 \qquad \tau=\frac{\langle x_0,x_1\rangle}{\langle x_0,x_0\rangle}.
```

Dividing the power series, keeping the remainder and swapping gives the
$`c_k`$ until the remainder is zero, when the leading factor $`c_kz`$ is taken out
of each remainder. This is Euclid's scheme applied to series, also known as
Viscovatov's algorithm. The CLN orthogonalization contains the same
numbers: the diagonal of its tridiagonal matrix is
$`c_{2n-1}+c_{2n-2}`$ with $`c_0=0`$, and the squared off-diagonal is
$`c_{2n-1}c_{2n}`$. In exact arithmetic the first nine agree as fractions, for
example $`c_1=1`$, $`c_2=3213/16384`$ and $`c_3=10021/114688`$. Both programs
use exact numbers here and do not measure floating-point errors.

CLN and greedy POD both take what is not yet represented and continue with
the remainder. CLN uses the derivatives at zero frequency, greedy POD every
candidate. Splitting the solutions into real and imaginary parts is part of the
correspondence. An
SVD instead solves for the best space of the whole set at once. The continued
fraction needs a fixed linear pencil. A saturating material has no single
$`Y(s)`$, whereas solved states can still be collected as snapshots.

## Example

Half slab, eight linear elements, field fixed to zero at the centre and a
unit source at the surface. Frequencies are $`\omega_i\tau=\Omega(i/5)^2`$ for
$`i=1,\ldots,5`$, with $`\tau`$ as above, so $`r=5`$. The
calculation uses 80 digits or more, so the differences are not rounding.

Sine of the angle between SVD mode $`k`$ and CLN vector $`k`$:

| Largest $`\omega\tau`$ | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| 0.001 | 3.35e-8 | 3.37e-8 | 1.08e-8 | 2.35e-9 | 6.81e-10 |
| 0.01 | 3.35e-6 | 3.37e-6 | 1.08e-6 | 2.35e-7 | 6.81e-8 |
| 0.1 | 3.33e-4 | 3.35e-4 | 1.08e-4 | 2.34e-5 | 6.81e-6 |
| 1 | 2.13e-2 | 2.17e-2 | 7.53e-3 | 2.10e-3 | 6.49e-4 |
| 10 | 0.136 | 0.187 | 0.157 | 0.103 | 0.048 |

The formula for the first mode gives 3.3518e-8, 3.3518e-6 and 3.3518e-4 for the
first three rows.

Other choices for the same problem. The derivatives are scaled as
$`x_j/\tau^j`$. "Space" is the sine of the largest
angle between the spaces of the first $`k`$ vectors:

| Arrangement | Measure | 1 | 2 | 3 | 4 | 5 |
|---|---|---:|---:|---:|---:|---:|
| Derivatives, in order | mode | 0 | 0 | 0 | 0 | 0 |
| Derivatives, SVD | mode | 0.393 | 0.395 | 0.052 | 0.018 | 0.006 |
| Derivatives, reverse order | space | 0.432 | 0.731 | 0.806 | 0.568 | 0 |
| Solutions up to 0.001, unit length, SVD | mode | 0.187 | 0.187 | 9.5e-3 | 9.5e-3 | 2.3e-3 |
| Solutions up to 0.001, unit length, SVD | space | 0.187 | 1.2e-8 | 9.5e-3 | 9.7e-10 | 2.3e-3 |
| Solutions up to 0.001, greedy | space | 0 | 8.3e-8 | 2.8e-9 | 6.6e-9 | 2.5e-10 |

Zero means below $`10^{-70}`$. Replacing the energy product by the plain vector
product leaves the second mode 0.75 away from its CLN counterpart at the
lowest band, measured as the sine of the plain angle.

In double precision the frequency cannot be lowered freely. The relative energy of
mode $`k`$ falls as $`\omega^{2(k-1)}`$, about $`10^{-26}`$ for the fourth mode at
0.001. An eigenvalue solution of the snapshot covariance loses it below
about $`10^{-16}`$, and a direct SVD of the snapshots below about $`10^{-32}`$. Use the recursion for a CLN basis and
snapshots for the band where the reduced model is needed.

## Reproduction

```text
python research/cln_snapshot_order/snapshot_order.py
wolframscript -file research/cln_snapshot_order/snapshot_order.wls
```

The Python version builds the CLN vectors with the field recursion and the
$`c_k`$ by division and by Lanczos. The Mathematica version uses the
three-term recursion and moment determinants, and proves the tilt formula for
two frequencies symbolically, with $`x_1`$ and $`x_2`$ in general position. `python.json` and `mathematica.json` hold both
results. The angles do not see the sign of the imaginary part, so the Python
record also contains the residual of $`(K+j\omega S)x=b`$. The general derivation of the shared Krylov space is in
[energy POD–CLN equivalence](../../docs/ENERGY_POD_CLN_EQUIVALENCE.md).
