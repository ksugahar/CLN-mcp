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
next shunt impedance is u(−v)/c₁=(u₀−u)/c₁.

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

## From fields to branches on a half-slab

Use the normalized variables above and put $`t=u_0`$. Take the positive
magnetic direction so that $`E'=uH`$ and $`H'=E`$. A prime denotes a
derivative with respect to depth coordinate $`x`$ from centre to surface.
The impedance is surface E divided by surface H. Set H to zero at the
centre for slab E and E to zero there for slab H. Use the same parity
for auxiliary fields. A squared norm integrates the square from zero
to one. In physical units the electric and magnetic integrals carry
conductivity and permeability respectively, and the shift is then
the dimensional Laplace frequency.

Start with all fields zero. At each stage add the increment to the
field two stages back, including any auxiliary. Use the immediately preceding accumulated stage in each source.
Write $`B=H/L`$ after an L stage and $`J=RE`$ after an R stage.
The first source is zero.

* Ordinary slab E starts with R. Slab H starts with L. Integrate
  $`\Delta E'=B`$ at R and $`\Delta H'=J`$ at L. The initial field is
  one everywhere. Integrate the odd field from zero at the centre. Its first
  surface value is one, and its later surface increments are zero. For later
  even fields choose the constant so that the surface increment is zero. Use
  $`1/R=\|E\|^2`$ and $`L=\|H\|^2`$.
* In both shifted circuits set the surface increment of the solved primary
  field to one at stage zero and to zero in later solves. The primary field is
  E in Type 2 and H in Type 1. The other field then gets unit surface value
  from the energy normalization.
* Type 2 starts with R. Solve for $`e=\Delta E`$ and
  $`h=\Delta\bar H`$. Then use the accumulated fields.

```math
e'=t h+B,\qquad h'=e,\qquad
1/R=\|E\|^2+t\|\bar H\|^2,\qquad
\Delta H=R\bar H,\qquad L=\|H\|^2.
```

* Type 1 in q starts with L. Solve for $`e=\Delta\bar E`$ and
  $`h=\Delta H`$. Then use

```math
e'=t h,\qquad h'=e+J,\qquad
L=\|H\|^2+\|\bar E\|^2/t,\qquad
\Delta E=\bar E/(tL),\qquad 1/R=\|E\|^2.
```

The last two operations in each row require no differential solve.
In the usual curl convention the electric source enters Faraday's law
as $`-\mu H/L`$ and the current source enters Ampère's law as
$`+\sigma RE`$. The physical auxiliary terms are
$`s_0\int\mu\bar H^2`$ in conductance and
$`\int\sigma\bar E^2/s_0`$ in inductance, per unit surface area.

For either row set the absent source to zero. Eliminating h gives the
electric equation $`e''-te=B'+tJ`$ (A formulation, with the electric
field proportional to the potential after accounting for the source).
Eliminating e gives $`h''-th=J'+B`$ (T formulation). Recover the
missing component from the first-order equations and impose its original
trace as a derivative condition. These operations are reversible for
positive t. For the homogeneous difference, integrating
$`(eh)'=e^2+t h^2`$ gives zero by the boundary conditions. Thus the
exact solutions agree with the coupled E-H solution. Different finite
element spaces need not preserve this elimination.

### Why the energies give circuit elements

Use a common pair of fields $`(f,g)=(E,\bar H)`$ for Type 2 and
$`(H,\bar E/t)`$ for Type 1. Call the companion field w (H or E).
Within each pair let a and c be the successive fraction coefficients,
$`(R,1/L)`$ or $`(1/L,R)`$, respectively. Here a denotes a coefficient,
independent of the slab thickness. With pair index i starting at zero,

```math
\Delta f_i'=t\Delta g_i+c_{i-1}w_{i-1},\quad
\Delta g_i'= \Delta f_i,\quad
a_i^{-1}=\|f_i\|^2+t\|g_i\|^2,\quad
w_i=w_{i-1}+a_i g_i,\quad c_i^{-1}=\|w_i\|^2 .
```

Omit negative indices. For the first pair integrate the derivative
of the product fg. This gives $`g_0(1)=1/a_0`$, so
$`R_0=Z(t)`$ or $`L_0=Z(t)/t`$. For later pairs,
$`f_i'=tg_i+\sum_{j<i}c_jw_j`$ and $`w_j'=\sum_{k\le j}a_k f_k`$.
Integrating the derivative of $`f_i g_k`$ for k below i shows that
the pairs are orthogonal in the energy inner product. Indeed the
source contributes exactly the surface term, since
$`a_k g_k=w_k-w_{k-1}`$ and earlier companions are orthogonal.
Now integrate the derivative of $`f_k g_i`$ instead. At k zero
orthogonality gives $`g_i(1)=0`$. Increasing k in turn gives
$`\langle w_j,g_i\rangle=0`$ through j equal to i minus two.
Finally integrate the derivative of $`f_i g_i`$. The last source
term must cancel the pair energy. Thus
$`\langle w_{i-1},a_i g_i\rangle=-1/c_{i-1}`$, proving companion
orthogonality and unit trace by induction.

To read the circuit, expand the driven primary field in
$`a_i f_i I_i`$ and its partner in $`w_i(I_i-I_{i+1})`$.
Here I is the current entering each pair in the fraction for f/g.
The second field differentiates to the first by telescoping.
In the first equation equate the coefficients of each companion.
The remaining voltage $`V_{i+1}=\sum_{k>i}a_k I_k`$ satisfies
$`c_i V_{i+1}=(u-t)(I_i-I_{i+1})`$. Thus the fraction has series
a and shunt $`(u-t)/c`$. Type 2 gives Z directly. Type 1 gives
$`u/Z`$, so inversion and scaling give a shunt $`uL`$ and series
$`R/(1-t/u)`$. The ordinary circuit follows from the same derivative
identities with zero shift and the initial parity chosen as above.

### Reading the tiles

Use unit input current. Multiply each branch current by its voltage.
Kirchhoff's laws make the sum equal to the input impedance. Positive
rectangles require positive real u for the ordinary ladder and u above
t for these shifted circuits. Use limits at the shift. At fixed input
current the derivative of impedance is the sum of squared branch
currents times branch impedance derivatives. The current variation
drops out because its net injection is zero and voltages are potential
differences. Hence the magnetic share $`u Z'(u)`$ is exactly the
shunt area for the ordinary ladder. The remaining area is dissipation.
For the continuum the same identity follows by differentiating
$`E'=uH`$ and $`H'=E`$ at fixed surface H and integrating
$`(H\partial_u E-E\partial_u H)'=H^2`$. A finite circuit gives
the shares of its own response.

In Type 2 multiply shunt area by $`u/(u-t)`$ for the derivative
share. In Type 1 subtract $`t/(u-t)`$ times series area from shunt
area. Thus even positive shifted tiles generally mix the two shares.

### Example in physical units

Take half thickness 10 mm, conductivity 1 MS/m, vacuum permeability,
expansion point $`s_0=2\pi\cdot 10`$ kHz and five elements. The impedances
at $`s=2s_0`$, in units of $`10^{-4}`$ ohm, are:

| Mode | Ordinary | Type 1 in q | Type 2 | Exact |
| --- | --- | --- | --- | --- |
| Slab E | 3.9678 | 3.9776 | 3.9765 | 3.9766 |
| Slab H | 3.9799 | 3.9712 | 3.9701 | 3.9710 |

The demo gives the same values. To use the normalized formulas set
$`u=s\mu\sigma a^2`$ and divide the normalized impedance by $`\sigma a`$.
The normalized resistance and inductance become $`R/(\sigma a)`$ and
$`\mu a L`$. In this paragraph a is the half thickness.

### A mesh can move the minimum

For four equal linear elements in slab E use the full stiffness K,
consistent mass M and unit surface load d. Solve
$`(K+uM)y=d`$. Then $`Z_h=u d^T y`$ and symmetry gives
$`Z_h'=d^T y-u y^T M y`$. The first two Type 2 cuts about t = 4 are the
constant $`Z_h(4)`$ and the tangent there.

| u | Mesh value | Constant cut | Tangent cut | Continuum value |
| --- | --- | --- | --- | --- |
| 2 | 1.58088 | 2.05020 | 1.62244 | 1.59189 |
| 4 | 2.05020 | 2.05020 | 2.05020 | 2.07463 |
| 8 | 2.78842 | 2.05020 | 2.90571 | 2.84826 |

Above the shift the cuts enclose the mesh value. Below it both lie above the
mesh value. At the shift the truncation error is zero and the mesh error
remains. The constant cut crosses the continuum near u = 3.89008, where the
truncation error cancels the mesh error. The zero there does not show that
the ladder is accurate nearby or that other cuts are.
This example does not predict the location for another mesh or cut.

Run stages.py and stages.wls for the paired records. Each field row
holds a, c and the midpoint values of f, g and w. Tile rows give
series area, shunt area and derivative share at 8. Mesh rows give u,
full response and the two cuts. Taylor shooting and a Legendre residual
projection agree at stored double precision for both parities at shift 4.

The stage construction and tile questions come from A. Kameari's
[demo](https://kamearia.github.io/EMPY_Analysis/) (27 December 2026).
See also [Kameari et al. (2018)](https://doi.org/10.1109/TMAG.2017.2743224).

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
