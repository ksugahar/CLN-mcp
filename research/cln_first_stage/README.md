# First stage and inner product, with convection and radiation

A reduced basis from snapshots depends on two choices: the first stage, and
the product used to measure and orthogonalize the rest. This page uses heat
conduction to show which choices give a circuit with a physical meaning. It then
connects convection and radiation to that circuit.

The thermal ladder driven by a heat source is from N. Tanimoto, K. Sugahara,
Y. Takahashi and T. Matsuo, "A Fundamental Study of the Formulation of a CLN Method
with a Clear Physical Interpretation for Heat Conduction Analysis", IEEJ
SA-25-014/RM-25-014 (2025). That paper fixes the surface temperature.
The [energy page](../../docs/physical_diffusion_cln.md) gives the
recursion and its circuit.

## Setting

```math
KT+M\dot T=\ell F,\qquad y=\ell^TT,\qquad
T^TKT=\int k|\nabla T|^2,\qquad T^TMT=\int\rho c\,T^2 .
```

$`T`$ is the temperature above the surroundings, $`F`$ the heating power and
$`y`$ the temperature weighted with the heat source. $`K`$ and $`M`$ are symmetric,
$`M`$ is positive definite, and $`K`$ is positive definite unless the body is
insulated.

## What the product with the first stage means

Let $`K`$ be positive definite, and take the steady temperature of unit heating
as the first stage, $`Kx_0=\ell`$. For every temperature $`T`$

```math
x_0^TKT=\ell^TT=y .
```

| Product of $`x_0`$ with | Result |
| --- | --- |
| itself | steady thermal resistance $`R_0`$ |
| any temperature $`T`$ | port temperature $`y`$ |
| the next Krylov vector $`K^{-1}Mx_0`$ | storage $`x_0^TMx_0=R_0^2C_1`$ |

A temperature orthogonal to $`x_0`$ is invisible at the port. Heat therefore enters
only the first mode, and the other modes describe the delay inside the body.

**No other product does this for every heat source.** Let a basis start with $`x_0`$
and be orthogonal in one fixed product $`W`$, symmetric and positive definite. The port vector lies in the first mode for
every completion of the basis only if $`Wx_0`$ is parallel to $`\ell`$. If this
holds for every vector $`\ell`$, then $`WK^{-1}`$ maps every vector to a multiple of
itself, so $`W`$ is a multiple of $`K`$. Another product can work for one
particular heat source.

**The first stage and $`K`$ belong together.** Both must use the same
conductivity and the same boundary terms. $`T`$ may come from another
material or a nonlinear problem. In the example below, changing the conductivity
in $`K`$ alone gives 1.60 times the port temperature, and changing it in
$`x_0`$ alone gives 0.80 times.

### Which quantity is it?

$`T^TKT`$ is the dissipation of conduction. Its unit is W K. Near a uniform
absolute temperature $`T_0`$ it is approximately $`T_0^2`$ times the entropy production
rate. Division by $`T_0`$ then gives the lost exergy in W, with surroundings at
$`T_0`$. $`T^TMT/2`$ is the corresponding
storage in J K. Neither is the heat content in J.

The name of the matrix does not decide the meaning. For eddy currents, the
form of the resistivity in the current density or $`T`$ is the Joule loss. The usual
stiffness form of $`A`$ is twice the magnetic energy of a linear material.

## From snapshots to a ladder

1. Keep $`x_0`$.
2. Remove its part from the snapshots in the $`K`$ product, and take their
   SVD in the same product.
3. Apply the CLN recursion to the reduced matrices.

The recursion returns positive $`R`$ and $`C`$ until it ends. $`R_0`$ is the exact
steady resistance, and the ladder has the impedance of the reduced model.
Elements are integrals of the reconstructed temperature and heat flux.
With the vectors $`x_0,K^{-1}Mx_0,\ldots`$ as snapshots the ladder is the CLN.

Example: a cylinder of radius 1 with 17 nodes, a well conducting core, heating near
the surface and convection included in $`K`$. The entries show how much of the port
vector lies outside the first of four modes, in the coordinates of that basis.

| Product | $`x_0`$ kept | Plain SVD |
| --- | ---: | ---: |
| $`K`$, dissipation | 0 | 17% |
| $`M`$, storage | 86% | 86% |
| nodal values | 93% | 93% |

At nine frequencies from $`\omega\tau=0.1`$ to 1000, with $`\tau=R_0C_1`$, the largest
impedance error of four stages is 0.22% for the CLN and 0.14% for the ladder from snapshots.
The plain SVD has the same error as the latter. The first stage gives
the circuit its meaning here, not a smaller error.

## Convection inside K

Convection $`-k\,\partial_nT=hT`$ adds $`\int_\Gamma hT^2`$ to $`T^TKT`$. Written with
the heat flux $`Q`$, the resistance needs both parts:

```math
R=\int_\Omega\frac{|Q|^2}{k}+\int_\Gamma\frac{(Q\cdot n)^2}{h}.
```

For a uniformly heated uniform cylinder of radius $`a`$ let $`g=k/(ha)`$. The volume
part alone is $`R_0/(1+4g)`$. With both parts the ladder per unit length is

```math
R_{2n}=\frac{p_np_{n+1}}{8\pi k(n+1)^5\,b_n^2},\qquad
C_{2n+1}=\pi\rho ca^2\,\frac{(n+1)^2(n+2)^2\,b_nb_{n+1}}{(2n+3)\,p_{n+1}^2},
```
```math
p_n=1+2n(n+1)g,\qquad b_n=1+2x+\tfrac43x^2,\quad x=n(n+2)g .
```

$`g=0`$ gives the elements of Tanimoto et al. for a fixed surface temperature.
The formulas hold for every $`n`$, as shown at the end of this page. Mathematica also
finds them for $`n=0,\ldots,5`$ from the Bessel series. Every element contains $`h`$, so
another coefficient needs another ladder.

## Convection and radiation outside the body

Keep the body insulated. Then $`K`$ contains conduction only and a uniform
temperature has no dissipation, so the $`K`$ product cannot measure it. The first
stage is this uniform temperature, measured with $`M`$. Its mean value
$`\theta`$ carries the real heat content:

```math
T=\theta\,1+w,\qquad 1^TMw=0,\qquad C_{tot}\,\dot\theta=F-\int_\Gamma q,
\qquad C_{tot}=\int\rho c .
```

The next stages are the temperature shapes caused by the heating and by the surface
flux, each after subtracting uniform heating so that its mean in $`M`$ is zero.
Shapes that depend on the others are dropped, and the rest are then
orthogonalized in the $`K`$ product. With $`B`$ the surface temperatures of the reduced basis $`V`$, the
model is

```math
V^TKV\,v+V^TMV\,\dot v=V^T\ell\,F-B^T\!A\,q(Bv),\qquad
q(T)=hT+\varepsilon\sigma_{SB}\left[(T+T_a)^4-T_a^4\right],
```

where $`A`$ holds the surface areas. Convection and radiation are resistors connected
at the surface. The reduced body does not change with $`h`$,
$`\varepsilon`$ or time.

For the uniform cylinder this separation is exact with one resistor
$`1/(2\pi ah)`$ for convection. It is in series with an internal ladder with

```math
R_j=\frac{1}{8\pi k(j+1)},\qquad C_j=\frac{\pi\rho ca^2}{2j+3},
```

and this branch is parallel to the whole capacity $`\pi\rho ca^2`$.
The internal ladder has a shunt $`R_j`$, then $`C_j`$ in series with the next
stage. No internal element contains $`h`$.

With $`q^2=s\rho ca^2/k`$ and $`I_0-I_2=2I_1/q`$ the impedance satisfies

```math
\frac{1}{\pi kZ}=q^2+\frac{1}{\dfrac g2+\dfrac{I_2(q)}{2qI_1(q)}},\qquad
\frac{I_m}{qI_{m-1}}=\frac{1}{2m+q^2\,\dfrac{I_{m+1}}{qI_m}} .
```

The recurrence, started at $`m=2`$, gives the internal ladder.

In the 17-node example one body with five shapes is used for $`h=0.1,1,10,100`$ and 1000.
The steady resistance is exact for every positive $`h`$, because the steady solution
is a sum of three of the shapes. The largest impedance error is 2.2% at the same nine
frequencies. A denser sweep found 2.25%.

### The same view as an energy-based POD

Multiply the heat equation by $`T`$ and integrate:

```math
F\,y=\underbrace{\int_\Omega k|\nabla T|^2}_{\text{conduction}}
+\underbrace{\int_\Gamma T\,q(T)}_{\text{surface}}
+\frac{d}{dt}\,\frac12\int_\Omega\rho c\,T^2 .
```

| Choice | Here | Meaning |
| --- | --- | --- |
| First stage | uniform temperature, measured with $`M`$ | heat content of the body |
| Other shapes | orthogonal in $`K`$, or an SVD in $`K`$ | dissipation of conduction |
| Convection and radiation | not in the product | surface term of the balance |

The product stays fixed because it contains only the linear conduction. The effective
conductance of radiation changes with temperature, so a linear ladder with constant elements
cannot contain it. The reduced equations can: the reduced model obeys the same balance in
continuous time, with its own temperature in every term.

For absolute surface temperatures of zero or more, $`q(T)`$ has the sign of $`T`$ and the
surface term is not negative. It never adds storage. The heat itself flows inward where
the surface is colder than the surroundings. The balance does not limit the reduced
temperature, so check that it stays physical.

The relation to the CLN depends on where convection is placed. With linear convection inside
$`K`$ and the snapshots of the recursion for the same $`h`$, the reduced model is the CLN. The
insulated body with convection outside is another reduced model. It starts with the uniform
temperature instead of $`K^{-1}\ell`$, and with a finite number of shapes its response generally
differs from that CLN. For the uniform cylinder the two complete ladders have the same impedance.

This is a port-Hamiltonian form without an oscillating part. The storage function is
$`\mathcal H=T^TMT/2`$, conduction is the internal resistive part, and heating and surface are
ports with the pairs $`(F,y)`$ and $`(-Aq,\,T|_\Gamma)`$. Convection and radiation are a
passive element at the surface port. Galerkin projection in $`T`$ keeps the storage positive
and the resistance nonnegative. $`\mathcal H`$ has the unit J K: it is a
mathematical storage function, not the heat content $`\int\rho c\,T`$, whose balance is kept by
the uniform temperature in the basis. Structure-preserving reduction of
port-Hamiltonian systems is known: S. Gugercin, R. V. Polyuga, C. Beattie and A. van der
Schaft, Automatica 48(9), 1963–1974 (2012),
[doi:10.1016/j.automatica.2012.05.052](https://doi.org/10.1016/j.automatica.2012.05.052), and
for nonlinear systems S. Chaturantabut, C. Beattie and S. Gugercin, SIAM J. Sci. Comput.
38(5), B837–B865 (2016), [doi:10.1137/15M1055085](https://doi.org/10.1137/15M1055085).

### Heated steel cylinders

The first test is a long cylinder of radius 25 mm, heated near the surface with
190 kW/m for 40 s and then left to cool. The largest surface temperature error of
the reduced body, for $`h=15`$ W/(m² K) and emissivity 0.8, is:

| Shapes | 1 | 3 | 5 | 7 |
| --- | ---: | ---: | ---: | ---: |
| Error in K | 169 | 7.4 | 0.25 | 0.12 |

The surface reaches 924 °C. The full model agrees with a separate control volume
solution within 0.02 K at four times.

The second test is a cylinder of length 100 mm, heated near its middle with pulsed
power for 60 s. The surface temperature is not uniform: it differs by up to 1081 K, and
reaches 1204 °C. Radiation carries 75% of the lost heat. The snapshots come from two
**linear** convection runs with constant power for 60 s and cooling until 120 s.
Radiation does not appear in them.
The surface law is evaluated at the 61 surface nodes.

| Shapes | 5 | 9 | 13 | 17 |
| --- | ---: | ---: | ---: | ---: |
| Largest temperature error in K | 14 | 2.6 | 1.0 | 0.6 |

These are differences from the full model with the same mesh and time step. Half the
time step gives 14, 2.8, 1.0 and 0.6 K. The full model itself was compared with a separate
solution by ring cells at three surface points, at 60 s and 120 s. They agree within 0.7 K.

The uniform temperature belongs to the basis. Supplied heat therefore equals stored
heat plus lost heat to rounding for every number of shapes.

## Limits

- Material properties are constant, also in the steel examples. Real steel changes its
  conductivity and heat capacity strongly in this temperature range.
- Radiation goes to surroundings at one temperature. Surfaces do not see each other.
- The errors are for the surface laws and mesh stated here. The body matrices can be reused
  for another law, but the accuracy must then be checked again.
- There is no comparison with a measurement.
- A ladder with separate surface resistors needs one port per surface shape. The
  finite cylinder uses the reduced equations, not a ladder.

## Earlier work

Reduced thermal models that keep the convection coefficient as a parameter are
known. L. Feng, E. B. Rudnyi and J. G. Korvink, "Preserving the film coefficient as a
parameter in the compact thermal model for fast electrothermal simulation", IEEE
Trans. CAD 24(12), 1838–1847 (2005),
[doi:10.1109/TCAD.2005.852660](https://doi.org/10.1109/TCAD.2005.852660), expand in the
coefficient and the frequency. Compact models that do not depend on the boundary
condition are also established in electronics cooling, for example L. Codecasa,
D. D'Amore and P. Maffezzoni, "Boundary condition independent compact models of dynamic
thermal networks with many heat sources", ITHERM 2006, 685–689,
[doi:10.1109/ITHERM.2006.1645412](https://doi.org/10.1109/ITHERM.2006.1645412).
This page presents the choice of the first stage and product, the elements of the
cylinder, and the examples. It makes no claim of priority.

## Proof of the cylinder elements

Use $`x=(r/a)^2`$ and units with $`k=\rho c=a=1`$, and divide out $`\pi`$. The product
$`\langle u,v\rangle`$ is the integral over $`0\le x\le1`$. The equation $`Kv=f`$ becomes
$`-4(xv')'=f`$ with $`L(v)=v(1)+2g\,v'(1)=0`$.

Shifted Legendre polynomials $`P_j(x)`$ have $`P_j(1)=1`$, $`P_j'(1)=j(j+1)`$ and
$`\langle P_j,P_j\rangle=1/(2j+1)`$, so $`L(P_j)=p_j`$. The polynomial

```math
J_n=\sum_{j=0}^{n}(2j+1)\,p_jP_j
```

therefore gives $`\langle J_n,v\rangle=L(v)`$ for every polynomial $`v`$ of degree $`n`$ or
less. Also $`S_n=L(J_n)=\sum_{j\le n}(2j+1)p_j^2=(n+1)^2b_n`$.

The recursion starts with the heat source $`f_0=1`$:

```math
v_n=K^{-1}f_n,\quad r_n=\langle f_n,v_n\rangle,\quad H_n=\sum_{j\le n}\frac{v_j}{r_j},\quad
c_n=\langle H_n,H_n\rangle,\quad f_{n+1}=f_n-\frac{H_n}{c_n}.
```

1. Each step raises the degree by one. By induction the $`v_j`$ are orthogonal in $`K`$: if
   this holds up to $`n`$, then $`\langle f_j,H_n\rangle=1`$ for $`j\le n`$, so $`H_n`$ is
   orthogonal to $`H_j`$ and $`v_j`$ for $`j<n`$, and $`\langle H_n,v_n\rangle=r_nc_n`$.
   Then $`f_{n+1}`$ is orthogonal to $`v_0,\ldots,v_n`$. These vectors for $`f_n`$ span all polynomials of degree $`n`$ or less with
   $`L(v)=0`$. Since $`L(H_n)=0`$, $`L(f_n)=L(f_0)=1`$. Hence $`f_n=J_n/S_n`$.
2. The leading coefficients of $`Kv_n=f_n`$ give the $`P_{n+1}`$ part of $`v_n`$ as
   $`-p_n/[8(n+1)S_n]`$. Since $`L(v_n)=0`$, the rest of $`v_n`$ has
   $`L=p_np_{n+1}/[8(n+1)S_n]`$, and $`r_n`$ is this value divided by $`S_n`$.
3. $`1/c_n=\langle f_n-f_{n+1},f_n-f_{n+1}\rangle=1/S_n-1/S_{n+1}`$, because
   $`\langle f_n,f_{n+1}\rangle=1/S_{n+1}`$.

With $`R_{2n}=r_n/(\pi k)`$ and $`C_{2n+1}=\pi\rho ca^2c_n`$ these are the formulas above.
`first_stage.wls` checks the algebra with symbolic $`n`$ and $`g`$.

## Run

```text
python first_stage.py
python radiation.py
wolframscript -file first_stage.wls
wolframscript -file radiation.wls
wolframscript -file billet.wls
```

`first_stage.wls` uses rational matrices and obtains the ladders from the continued
fraction of the impedance. `radiation.wls` uses control volumes and an adaptive time
integration. `billet.wls` solves the finite cylinder with ring cells. The JSON files hold the results of both languages.
