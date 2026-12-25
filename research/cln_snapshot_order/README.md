# Snapshot order: when energy POD is the CLN

A CLN basis and an energy-based POD basis can come from the same linear
problem. This note separates three choices that decide how close they are:
which snapshots are taken, how they are arranged, and which inner product
is used. It covers linear problems with fixed matrices only.

## Setting

Let $`K`$ be symmetric positive definite, $`S`$ symmetric positive
semidefinite, and $`(K+sS)x(s)=b`$. With $`A=K^{-1}S`$ and $`x_0=K^{-1}b`$,

```math
 x(j\omega)=x_0-j\omega x_1-\omega^2x_2+j\omega^3x_3+\cdots,\qquad x_{j+1}=Ax_j .
```

$`x_0`$ is the zero-frequency state and the $`x_j`$ are the frequency
derivatives at $`s=0`$ up to factors. The energy product is
$`\langle u,v\rangle=u^TKv`$. For an eddy current problem in conductor
currents, $`K`$ is the resistance matrix and this product is the Joule loss.

## Four statements

1. **Derivatives in order give the CLN basis exactly.** Gram–Schmidt of
   $`x_0,x_1,x_2,\ldots`$ in the energy product returns the CLN field
   vectors one by one, up to sign and length.
2. **The order matters.** An SVD of the same derivatives, or Gram–Schmidt in
   reverse order, spans the same space once all vectors are used. The
   single vectors and the truncated spaces differ.
3. **Solutions near zero frequency converge to the CLN basis, and are not
   equal to it.** Take the zero-frequency state and the real and imaginary
   parts of $`x(j\omega_i)`$, keep their lengths, and apply one SVD in the
   energy product. Each mode tends to the CLN vector with the same number,
   with an error proportional to $`\omega^2`$. The first mode is tilted by

```math
 \sin\theta_1=\frac{\sum_i\omega_i^2}{n+1}\,
 \frac{\left\|\,P_\perp\!\left(x_1\frac{\langle x_0,x_1\rangle}{\langle x_0,x_0\rangle}-x_2\right)\right\|}{\|x_0\|}+O(\omega^4),
```

   where $`n`$ is the number of frequencies and $`P_\perp`$ removes the
   component along $`x_0`$. The real part of every solution contains
   $`-\omega^2x_2`$, so the tilt stays at every nonzero frequency.
4. **Keep the snapshot lengths.** If all snapshots are scaled to unit length
   first, single modes do not converge to the CLN vectors at any frequency.
   In the example the spaces of two and four modes still converge.

## Singular values and energy

In energy coordinates the squared singular value of a mode is the energy it
carries, summed over all snapshots. The energy lost by truncation is the
sum of the dropped squares. This refers to the snapshot set as it was
given: repeating or rescaling snapshots changes the sum. Applying an SVD
to vectors that are already orthonormal returns equal singular values
and loses the ranking.

Near zero frequency the $`x_j`$ enter with the factor $`\omega^j`$, so the
ranking by energy is the order of the ladder stages. This is why a greedy
choice, which takes the snapshot with the largest remaining energy, also
approaches the CLN spaces when its candidates stay near zero frequency.
With a wide band the ranking belongs to the whole band and the basis leaves
the CLN basis. That is the purpose of a snapshot basis.

## Euclid's algorithm

Write the port admittance as $`Y(s)=b^Tx(s)`$ and

```math
 \frac{Y(s)}{Y(0)}=\cfrac{1}{1+\cfrac{c_1s}{1+\cfrac{c_2s}{1+\cdots}}} .
```

Dividing the power series, keeping the remainder and swapping gives the
$`c_k`$. The CLN orthogonalization gives the same numbers. In exact
arithmetic the first nine agree as fractions, for example
$`c_2=3213/16384`$ and $`c_3=10021/114688`$, with $`s`$ in units of
$`1/\tau`$. In floating point the division loses digits stage by stage,
while the orthogonalization is stable when it is repeated.

The three procedures share one step, namely to take what is not yet
represented and continue with the remainder. They differ in where the
remainder is examined: CLN at one frequency, greedy POD at every candidate, and
SVD over the whole set at once. The continued fraction needs a fixed
linear pencil. A saturating material has no single $`Y(s)`$, whereas solved
states can still be collected as snapshots.

## Example

Half slab, eight linear elements, field fixed to zero at the centre and a
unit source at the surface. Frequencies are $`\omega_i\tau=\Omega(i/5)^2`$ for
$`i=1,\ldots,5`$, where $`\tau=\langle x_0,x_1\rangle/\langle x_0,x_0\rangle`$. The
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

Other arrangements of the same snapshots. "Space" is the sine of the largest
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
lowest band.

In double precision the frequency cannot be lowered freely. The energy of
mode $`k`$ falls as $`\omega^{2(k-1)}`$, about $`10^{-26}`$ for the fourth mode at
0.001, and soon reaches the rounding level. Use the recursion for a CLN basis and
snapshots for the band where the reduced model is needed.

## Reproduction

```text
python research/cln_snapshot_order/snapshot_order.py
wolframscript -file research/cln_snapshot_order/snapshot_order.wls
```

The Python version builds the CLN vectors with the field recursion and the
$`c_k`$ by division and by Lanczos. The Mathematica version uses the
three-term recursion and moment determinants, and proves the tilt formula for
two frequencies symbolically. `python.json` and `mathematica.json` hold both
results. The general derivation of the shared Krylov space is in
[energy POD–CLN equivalence](../../docs/ENERGY_POD_CLN_EQUIVALENCE.md).
