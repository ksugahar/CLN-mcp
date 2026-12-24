# Conducting sphere in a uniform field

The sphere time-stepping example is credited to A. Kameari's
[CLN demo](https://kamearia.github.io/EMPY_Analysis/) (accessed 24 December 2026)
and its [source repository](https://github.com/kamearia/EMPY_Analysis).
The following construction uses the quasistatic diffusion equation,
with displacement current neglected.

## Interior and exterior matching

Write the azimuthal electric field as a radial amplitude times
$`\sin\theta`$ for the uniform-field mode. In the Laplace domain its
regular part is proportional to $`i_1(zr/a)`$, where
$`z^2=u=sa^2\mu\sigma`$. Faraday's law gives the tangential magnetic
amplitude by applying $`(d/dr+1/r)/(s\mu)`$ to the radial amplitude.
Consequently $`M=Z/(sa\mu_0)=\mu_r i_1(z)/[z i_1(z)]'`$.
The spherical Bessel recurrence gives
$`[z i_n]'=(n+1)i_n+z i_{n+1}`$ and
$`z i_n/i_{n+1}=2n+3+z i_{n+2}/i_{n+1}`$. Substituting successively
produces the continued fraction with coefficients $`2,5,7,9,\ldots`$.
In physical units these alternate between shunt inductances
$`\mu a/\kappa`$ and series resistances $`\kappa/(\sigma a)`$.

For a scalar angular harmonic $`Y_n`$, choose the outside scalar
potential to be
```math
-a H_n(r/a)^nY_n+a Q_n(a/r)^{n+1}Y_n.
```
Here $`H_n`$ multiplies the angular gradient of $`Y_n`$ in the applied
tangential field at the surface. The total tangential coefficient is
$`H_n-Q_n`$ and the radial coefficient is $`nH_n+(n+1)Q_n`$.
Choose the electric toroidal harmonic orientation so that the latter
coefficient equals $`n(n+1)E/(sa\mu_0)`$ by Faraday's law and continuity
of normal induction. Eliminating $`Q_n`$ gives
```math
H_n-Q_n=\frac{2n+1}{n+1}H_n-\frac{nE}{sa\mu_0}.
```
This is a Norton source with shunt inductance $`\mu_0a/n`$. Every
element is positive. In degree one, $`Q_1/H_0=D`$ and the dipole moment
is $`4\pi a^3 H_0D`$.

The volume mean of the axial induction equals the surface radial
coefficient of induction in degree one, by the divergence theorem
applied to the product of position and induction. Thus, writing
$`\psi=z i_1`$ and $`F=\psi'+\mu_r i_1`$, the transfers are
```math
\frac{\langle B_z\rangle}{\mu_0H_0}=\frac{3\mu_r i_1}{F},
\qquad D=\frac{\mu_r i_1-\psi'/2}{F},
\qquad \frac{H_c}{H_0}=\frac{z}{F}.
```
Their static limits follow from $`i_1(z)\sim z/3`$. For $`\mu_r=1`$,
$`F=\sinh z`$. In the ladder the mean uses only the first shunt current
because the surface voltage is its inductance times its derivative.
The centre samples all magnetic stages. In the notation of the
[mode ladder derivation](../cln_mode_ladders/README.md), for stage
$`i\ge1`$ the centre field is the negative integral on $`[0,1]`$ of
$`P_{i-1}^{(0,5/2)}(2y-1)`$. Integrating the Jacobi differentiation
identity gives $`(-1)^i(2/3)(2i+1)!!/(2^i i!)`$. The harmonic stage has
unit centre coefficient. The centre sum has alternating weights that
grow with stage index, and can involve cancellation when the exact
centre field is small. At $`u=60j`$, $`\mu_r=12`$, five shunts give relative
errors of $`2.25\times10^{-5}`$ and $`0.291`$ for mean flux and centre
field respectively. Check centre convergence independently.

## Step and finite ladder

At $`z=iy`$ the denominator becomes $`i f(y)`$, with
$`f(y)=\mu_r j_1(y)+(yj_1(y))'`$. Inverting the step transform,
the pole at zero gives the static value. At a positive root $`y_k`$
the change of variable $`u=-y^2`$ gives the centre and mean residues
$`2/f'(y_k)`$ and $`6\mu_r j_1(y_k)/(y_k f'(y_k))`$ respectively.
Multiply each residue by $`\exp(-y_k^2 t/(a^2\mu\sigma))`$ and over positive roots. The records use the first 256 roots for
$`t/(a^2\mu\sigma)\ge 0.03`$. At earlier times the high modes
decay less over the sampled interval, and cancellations
near zero require checking the number of retained roots.
The first root lies between $`\pi`$ and $`2\pi`$ for $`\mu_r>1`$, at
$`\pi`$ for $`\mu_r=1`$ and below $`\pi`$ for $`\mu_r<1`$.

For a periodic piecewise linear drive the response on each ramp is the
static value times $`H_0`$, plus the first Taylor coefficient of the transfer
at $`u=0`$ times $`H_0'`$, plus a sum of modes $`w_k\exp(-y_k^2t)`$ that
carries the memory of earlier corners. The coefficients are
$`-S_{\rm mean}/(5(\mu_r+2))`$ and $`-S_c(\mu_r+4)/(10(\mu_r+2))`$, with the static
values $`S_{\rm mean}`$ and $`S_c`$. They replace the full sums of $`w_k/y_k^2`$,
whose centre weights $`w_k`$ do not decay: cutting that sum at 256 roots would
leave an error of 1e-5. This solution is the reference for the ladder. A Fourier series is a
poor reference here: the slope jumps leave algebraic tails, and with 512
harmonics its own error in the mean induction reaches 4e-4 at a corner, where
the five-shunt ladder is within 1e-7. The largest ladder error over the period,
3.2e-4, follows shortly after a corner.

Measure time in units of $`a^2\mu\sigma`$ and inductances in units
of $`\mu a`$. Let $`x`$ collect shunt currents, $`e`$ be the vector of ones,
and let row $`j`$ of $`T`$ sum the shunt currents downstream from resistor
$`j`$. The exterior current is $`3H_0/2-e^Tx`$. Kirchhoff's laws give
```math
C x'=-Kx+dH_0',\qquad
C=\operatorname{diag}(L)+ee^T/\mu_r,\quad
K=T^T\operatorname{diag}(R)T,\quad
d=3e/(2\mu_r).
```
Integrating through a jump gives $`C\Delta x=d\Delta H_0`$.
The finite ladder admits impulse voltages, so its current jump is
consistent with flux conservation in the loop equations.

## Energy and thin skin

With normalized shunt inductance matrix $`L`$ and exterior current
$`q=3H_0/2-e^T x`$, the stored energy in normalized units is
```math
U=\tfrac12 x^T Lx+\frac{q^2}{2\mu_r},\qquad
U'+x^TKx=\tfrac32 H_0 L_0 x_0'.
```
Multiplying the loop equations by the currents gives this identity,
using $`q'/\mu_r=L_0x_0'`$ from the common surface voltage. The
right-hand side is the source current times that voltage. In physical units
multiply the circuit power by $`8\pi a^2/3`$, obtained from the integral of
$`\sin^2\theta`$ on the sphere.

$`U`$ is the storage of the circuit. It is not the energy of the scattered
field. The exterior shunt carries $`q=(1/2+D)H_0`$ and stores
$`(4\pi/3)\mu_0a^3q^2`$, whereas the dipole field outside the sphere stores
$`(4\pi/3)\mu_0a^3(DH_0)^2`$. For $`\mu_r=1`$ at DC the dipole vanishes and
the shunt still stores energy. The difference depends only on the
instantaneous values of $`DH_0`$ and $`H_0`$, so it returns to its initial value
after a period. The Joule loss $`x^TKx`$ is the physical one at every instant,
and the work over a period equals the loss. The loss also follows from the
dipole moment $`m`$ as $`-\mu_0\oint m\,dH_0`$, which the contract test uses as
an independent check.

For the planar approximation use $`Z_{\rm plane}=z/(\sigma a)`$
with $`z=(1+j)a/\delta`$. Substituting $`M_{\rm plane}=\mu_r/z`$
in the exterior matching gives its mean and dipole predictions.
The centre transfer requires an interior field solution.

## Independent comparison

Python evaluates spherical Bessel functions, solves loop-current equations
and integrates energy with Gaussian quadrature. The Wolfram script uses
the hyperbolic solution, nodal admittance for frequency, and a matrix
exponential of the quadratic moments for energy.

| Section | Compared values | Maximum relative difference |
| --- | --- | ---: |
| Frequency response | Exact and finite harmonic transfers | 1.56e-13 |
| Step response | First four roots and centre and mean step values | 9.05e-13 |
| Time stepping | Periodic initial state and step jump | 3.06e-13 |
| Time stepping | Exact sphere and finite ladder at the 50 Hz waveform corners | 6.06e-15 |
| Time stepping | Backward Euler and trapezoidal errors | 3.96e-10 |
| Energy | Period source work and Joule loss | 2.02e-14 |
| Thin skin | Planar impedance and mean induction errors | 4.47e-13 |

The maximum individual step energy residual is 5.26e-27 J. Roundoff-size
residuals use absolute units. Paired recurrence checks allow 1e-9
relative tolerance because accumulated roundoff affects the smallest
time-step errors across processors. The two finest grids give measured
orders of 0.93 for backward Euler and 2.03 for trapezoidal integration.
The exponential of the augmented generator integrates a constant slope
exactly. A step across a corner with a single averaged slope gives a
different waveform, so use the corner as a step endpoint.

See W. R. Smythe, [Static and Dynamic Electricity](https://books.google.com/books/about/Static_and_Dynamic_Electricity.html?id=6b7VAAAAMAAJ),
and [Kameari et al., IEEE Transactions on Magnetics 54(3), 7201804
(2018)](https://doi.org/10.1109/TMAG.2017.2743224).

At normalized time 0.03 the five-shunt step calculation illustrates
the truncation error. The harmonic comparison uses $`u=60j`$.

| Observable | Exact | Finite ladder | Absolute difference |
| --- | ---: | ---: | ---: |
| Step mean induction | 2.2332412881 | 2.2329529058 | 2.884e-4 |
| Step centre field | 0.0009776847 | 0.0103633001 | 9.386e-3 |
| Harmonic mean induction | 1.874325 − 0.572696j | 1.874304 − 0.572657j | 4.401e-5 |
| Harmonic centre field | −0.011901 + 0.027437j | −0.012829 + 0.018776j | 8.710e-3 |

For comparison, the maximum time-step errors over a period at 512
steps per ramp are 1.272e-3 and 4.627e-5 for backward Euler and
trapezoidal stepping. These two differences use the finite ladder's
exponential solution as the reference. The paired step truncation
records agree to 3.34e-11 relative.

At high frequency the exact radial solution varies over the skin
depth. Resolving that layer with the global polynomial stages requires
more terms as the depth decreases. At fixed normalized frequency,
permeability also changes the exterior matching and hence the transfer
errors. The planar comparison in the records gives the error of the complex
impedance and of the complex mean induction, each relative to the exact value.
