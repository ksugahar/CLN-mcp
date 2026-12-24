# Analytic mode ladders

Let x=r/a, u=s a² μσ and z=√u. Impedances below are dimensionless. Divide
them by aσ for the surface impedance in physical units.

The regular electric solution of the diffusion equation is proportional to
cosh(zx) or sinh(zx) in a slab, I_n(zx) in a cylinder, and i_n(zx) in a sphere.
Use the even and odd slab solutions for E and H, respectively. Faraday's law
gives the surface magnetic amplitude from the electric radial amplitude by
the derivative, except for the azimuthal cylinder and toroidal sphere where
the tangential component uses the derivative plus E/x. For the cylinder
azimuthal mode the identity I_1' + I_1/z = I_0 gives the stated H-mode ratio.

Define the tail T_b(u) by the ratio of consecutive regular hypergeometric
solutions,

```math
T_b=2b\frac{{}_0F_1(;b;u/4)}{{}_0F_1(;b+1;u/4)}
=2b+\frac{u}{T_{b+1}}.
```

The second equality follows by subtracting the two series coefficient by
coefficient. The six surface impedances then follow.

| Mode | Surface impedance | Tail |
| --- | --- | --- |
| slab E | $`z\coth z`$ | $`T_{1/2}`$ |
| slab H | $`z\tanh z`$ | $`u/T_{1/2}`$ |
| cylinder E | $`z I_0/I_1`$ | $`T_1`$ |
| cylinder H | $`z I_1/I_0`$ | $`u/T_1`$ |
| cylinder Hn | $`z I_n/I_n'`$ | $`u/(n+u/T_{n+1})`$ |
| sphere Hnm | $`u i_n/(z i_{n-1}-n i_n)`$ | $`u/(n+1+u/T_{n+3/2})`$ |

For the last two rows use the derivative recurrence to write the
denominator divided by the regular electric solution as the static
surface derivative term plus the ratio to the next higher order.
Reading the continued fraction alternately as an impedance and an
admittance gives the series resistance and shunt inductance, with
dimensionless values κ and 1/κ, respectively. Each tail step increments
κ by two. In the sphere the angular Laplacian has eigenvalue n(n+1) for
every order m, so m changes the angular field pattern only.

## Polynomial stages and fields

Let p be the exponent in the radial measure x^p dx, and let ℓ be the
regular exponent of the electric solution at the origin. In the slab
ℓ is zero for E and one for H. It is zero for cylinder E, one for
cylinder H and n for the two angular modes. Integrating powers
against the radial measure, the orthogonal electric stages are
x^ℓ times Jacobi polynomials in 2x²−1 with parameters
(0, (p+2ℓ−1)/2). Their surface value is one. Their squared norms are
1/(4j+p+2ℓ+1), so their reciprocal energies give the R stages.

The radial diffusion operator maps x^d to
[d(d+p−1)−ℓ(ℓ+p−1)] x^(d−2). To build a magnetic stage, apply its
zero-surface inverse to each monomial in the preceding electric stage.
For a monomial x^d, this means raising the exponent by two, subtracting
x^ℓ, and dividing by the operator coefficient evaluated at d+2.
Multiply by the stage resistance and add to the preceding potential.
At the first resistive stage start the sum at zero. A leading inductive
stage instead uses the harmonic potential x^ℓ/(ℓ+c), where c is one
for cylinder H and sphere Hnm and zero otherwise.

The tangential magnetic amplitude is (d/dx+c/x) of the potential.
The additional reduced radial amplitude is the potential divided by x.
For cylinder Hn its square is weighted by n² after integrating the
azimuthal harmonic derivative. In the sphere, integration by parts on
the unit sphere gives the squared tangential gradient norm
n(n+1) times the squared scalar harmonic norm. Thus the physical
radial coefficient has weight 1/[n(n+1)] relative to the tangential
harmonic. With the reduced radial amplitude used in the scripts,
the physical radial coefficient includes a factor n(n+1), yielding
the equivalent weight n(n+1) on the reduced amplitude squared.
The integral of the tangential and weighted radial squares gives L.

The energy formula can also be evaluated without expanding individual
monomials. Put y=x² and β=(p+2ℓ−1)/2. For the magnetic potential
after electric stage j, write A=x^ℓ f(y) with f(1)=0. The derivative
identity for Jacobi polynomials gives

```math
\begin{aligned}
D A
 &= 2x^\ell \left[yG'(y)+(\beta+1)G(y)\right],
 &G(y)&=2 f'(y),\\
yG'(y)+(\beta+1)G(y)
 &= (j+\beta+1)P_j^{(1,\beta)}(2y-1),
 &G(y)&=P_j^{(0,\beta+1)}(2y-1).
\end{aligned}
```

The last source equals half the accumulated electric stages weighted
by their resistances, by the Jacobi kernel identity at y=1. In the
magnetic norm the terms in f² cancel the integrated cross term,
using f(1)=0 and regularity at the origin. The remaining integral
has weight x^(p+2ℓ+2) and integrand G(x²)², giving
1/(4j+p+2ℓ+3). For the leading inductive stage the harmonic
potential gives 1/(ℓ+c) directly. These values reproduce the
inductive entries of the continued fraction.

With unit surface voltage, propagate the voltage and current down
the ladder. Weight each electric stage by the voltage drop of its
resistor and each magnetic stage by the current in its inductor.
Use the terminal current or voltage on the next stage to enforce
the surface normalization in the reconstruction. The exact field
normalizes the regular radial electric solution by its surface value
and applies the same curl, divided by u, to recover H.

## Bounds on the real axis

For u>0, a resistor followed by a tail increases with tail impedance.
A shunt inductor in parallel with the tail also increases with tail
impedance. Cutting after a resistor replaces the following contribution
by zero and gives a lower bound. Cutting after the shunt inductor
removes its parallel path and gives an upper bound. Consecutive cuts
therefore bound the exact impedance and their separation bounds either
cut's absolute error.

At u=j in slab E, the first and second cuts undershoot the exact
magnitude by 0.07435 and 0.02026, and both undershoot the real part
by 0.02201. The second and third cuts overshoot the imaginary part
by 0.002095 and 0.0006203. The real-axis rule does not apply to
these observables.

## Expansion about a positive frequency

Write q=u−u₀ and v=1−u₀/u. A complete Bernstein function has a
nonnegative constant and linear term and a positive superposition of
terms y/(y+λ). Its reciprocal is a Stieltjes function. Let F=Z/u.
The three ladder extractions apply to the following complete Bernstein
functions of their respective variable y.

To obtain the Stieltjes form of F, prescribe the surface derivative
plus c times the surface electric field. This is a unit boundary load
for the radial diffusion problem with homogeneous Robin condition
on the operator domain. Green's identity and the regular condition
at the origin give a nonnegative self-adjoint radial operator. Its
boundary compliance is F. Expanding in its modes gives terms
with nonnegative weights equal to squared surface values and poles
at the negatives of the radial eigenvalues. A static harmonic
satisfies the homogeneous condition only in the E modes.

| Form | y | Function to extract | Recover Z |
| --- | --- | --- | --- |
| Type 2 | q | Z(u₀+q) | Use the extracted function directly |
| Type 1, q | q | 1/F(u₀+q) | Divide u by the extracted function |
| Type 1, v | −v | F(u₀/(1−v)) | Multiply the extracted function by u |

If G is the function being extracted, take c=G(0) and replace G with
the reciprocal of (G−c)/y. The quotient is Stieltjes, so its reciprocal
is again a complete Bernstein function. Iteration gives
G=c₀+y/(c₁+y/(c₂+⋯)). The first Type 2 resistance is c₀. For Type 1 in
q, the first shunt impedance is u/c₀ and the next series impedance is
u c₁/q. For Type 1 in v, the first series impedance is u c₀ and the
next shunt impedance is u(−v)/c₁=(1−u/u₀)/c₁.

To see why the last extraction has positive elements, change variables
from u to v in each Stieltjes term in F. The result is

```math
\frac{1}{u+\lambda}=\frac{1}{u_0+\lambda}
+\frac{u_0}{(u_0+\lambda)^2}\frac{-v}{1+(-v)\lambda/(u_0+\lambda)}.
```

The E-mode DC resistance contributes an atom at λ=0, giving a linear
term after transformation. H modes have no DC resistance.

In the positive extraction variable, inserting a positive remainder
changes the fraction by a sign that alternates with depth. Adjacent
truncations therefore bracket the exact response. In the negative
extraction variable, every layer is increasing in its denominator.
All intermediate exact denominators remain positive on the real
interval before the first spectral singularity. Starting from the
innermost layer, replacing the exact tail by its constant increases
that layer, and the increase propagates through the cut. Thus both q
forms bracket above u₀, while the v form brackets below u₀. On the
opposite side the cuts of G lie above it, and recovering Z reverses
that inequality only for Type 1 in q. For example, slab E at u₀=1
and u=10/9 gives F≈1.2109937902 and its first two v cuts are
1.3130352855 and 1.2111804382.

The sequences are credited to A. Kameari, polynomial expansion of eddy
currents in orthogonal curvilinear coordinates (in Japanese), IEE Japan
Technical Meeting SA-15-84 / RM-15-122 (2015), and the
[CLN demo](https://kamearia.github.io/EMPY_Analysis/) (24 December 2026).
The demo also explains the real-axis bounds and finite-element error
split. See [Kameari et al., IEEE Transactions on Magnetics 54(3), 7201804
(2018)](https://doi.org/10.1109/TMAG.2017.2743224) for the CLN formulation.

## Finite-element error split

On the unit disk solve the radial diffusion equation with unit electric
boundary data. For a P1 mesh let K and M be the interior stiffness
and mass matrices. Let b be the interior entries of the full mass
matrix times the vector of ones and let A be the mesh area.
Subtracting the constant extension of the boundary data leaves
the interior system (K+uM)w=−ub. The reciprocal impedance is
A−u bᵀ(K+uM)⁻¹b. Repeated solves with K yield its Taylor moments.
Reciprocal series extraction gives the FE ladder, whose real-axis
bounds enclose the full FE impedance. Subtracting the disk reference
from the full FE result isolates the spatial error. The difference from
the ladder to the full FE value measures the truncation error.

Use concentric rings with 4 nr vertices at each positive radius,
split each annular sector along the same diagonal, and use a fan at
the center. The control uniformly rescales the polygon to restore its
area. This removes the DC area defect while retaining polygonal
boundary and element shape effects.

For 10, 20 and 40 rings the inscribed-mesh crossings occurred near
63,378, 62,904 and 62,785 per second, respectively. The area-restored
controls showed no sign-changing root over 0.01 ≤ u ≤ 200. The
area of an inscribed regular M-gon is (M/2) sin(2π/M), so its
fractional area deficit is 1−M sin(2π/M)/(2π). The 80-edge mesh
loses about 0.103% of the disk area, making the DC resistance too
large. Its first derivative error is −3.70e-5 in normalized
units, obtained from the first FE moment divided by the square
of the mesh area with the sign reversed, then subtracting the
disk derivative 1/(8π). The area-restored
control separates the DC area effect from the remaining spatial
error over the measured interval.

The crossing is a cancellation of two errors of opposite sign. The scalar
impedance agrees there by construction, which says nothing about the fields or
about other frequencies. On these meshes the spatial residual falls by about
four when the element size is halved, and the crossing moves by less than 1 %. On the real axis
the FE ladder brackets the FE impedance, so its width bounds the truncation
error only and the disk value can lie outside.

## Independent comparison

The table compares the independent Python and Mathematica records.
Relative differences use the larger magnitude as denominator.
Both values identically zero contribute zero.

| Item | Comparison | Largest relative difference |
| --- | --- | ---: |
| 1 | Element coefficients, exact and ladder impedance | 0 |
| 2 | Radial energy integrals | 0 |
| 3 | Signed real-axis truncation errors and imaginary-axis counterexamples | 0 |
| 4 | Shifted coefficients and all three shifted cut sequences | 0 |
| 5 | Stage, reconstructed and exact fields | 0 |
| 6 | FE moments | 1.25e-12 |
| 6 | FE ladder coefficients | 6.32e-12 |
| 6 | FE crossing locations | 3.82e-10 |
| 6 | FE impedance samples | 7.41e-14 |

Items 1 to 5 are computed with at least 60 digits in both languages, by
different methods, and stored in double precision, so agreement shows as an
exact zero. Item 6 runs in double precision. Its error-split values are
differences of nearly equal numbers and agree to 1.1e-13 in absolute terms.
