# Parallel round wires as coupled mode ladders

Each wire of a bundle has one ladder for its net current and one ladder for
every angular mode. Inductances join the ladders of different wires. This
covers skin and proximity effects of long parallel round wires with a linear,
uniform material in each wire. Displacement current and end effects are
neglected.

I. Nakaya and K. Sugahara, "Numerical calculation of composite wire using
integral equation and CLN method", IEEJ Joint Technical Meeting,
SA-20-050 / RM-20-074 (2020), describes ladders per wire and mode coupled by
current-controlled voltage sources. The elements, the general angular mode and
the coupling of magnetic wires below are derived again here. Several printed
formulas of that paper are wrong. The [corrections](#corrections-to-sa-20-050)
list them.

## One wire

Take a wire of radius $`a`$, conductivity $`\sigma`$ and relative permeability
$`\mu_r`$. An applied axial vector potential $`b(r/a)^m\cos m\theta`$ drives
the angular mode $`m\ge1`$. A static field inside the wire is
$`g\,b(r/a)^m\cos m\theta`$ with $`g=2\mu_r/(\mu_r+1)`$. Let $`q`$ be the
integral of the current density times $`g(r/a)^m\cos m\theta`$ over the
cross-section. Then $`-sb=Zq`$ with
```math
Z=\frac{\mu_r m I_m(z)+z I_m'(z)}{\pi m(\mu_r+1)g^2\sigma a^2\,I_{m+1}(z)/z},
\qquad z^2=s\mu_0\mu_r\sigma a^2.
```
The numerator comes from continuity with a decaying outside field, which gives
$`m\mu_rA+a\,\partial_rA=0`$ for the reaction field at $`r=a`$.

$`Z`$ is a ladder of series resistances and shunt inductances. With
$`p_n=\mu_r+1+2n(n+m+1)/m`$,
```math
R_{2n}=\frac{(m+1+2n)\,p_n^2}{2\mu_r^2\,\pi\sigma a^2},\qquad
L_{2n+1}=\frac{\mu_0\,p_n\,p_{n+1}}{8\pi\mu_r(2n+m+2)}.
```
For the net current, $`Z=zI_0(z)/(2\pi\sigma a^2I_1(z))`$ and
```math
R_{2n}=\frac{2n+1}{\pi\sigma a^2},\qquad
L_{2n+1}=\frac{\mu_0\mu_r}{8\pi(n+1)}.
```
The outside inductance $`-\mu_0\ln(a/r_0)/(2\pi)`$ then belongs to the coupling
matrix. The potential of a net current is zero at the reference distance
$`r_0`$. Including the outside inductance in the ladder instead gives, with
$`q_n=\mu_r-2n(n+1)\ln(a/r_0)`$,
```math
R_{2n}=\frac{(2n+1)\,q_n^2}{\mu_r^2\,\pi\sigma a^2},\qquad
L_{2n+1}=\frac{\mu_0\,q_n\,q_{n+1}}{8\pi\mu_r(n+1)}.
```
That form depends on $`r_0`$, and an inductance can become negative.

The elements hold for every stage. Set $`u=z^2`$ and
$`F_k=zI_k(z)/I_{k+1}(z)`$, which obeys $`F_k=2(k+1)+u/F_{k+1}`$. Both
impedances have the form $`d(F_k+u/h)`$. The angular mode starts with
$`k=m`$, $`h=m(\mu_r+1)`$ and $`d=1/(\pi g^2\sigma a^2)`$. The net current starts
with $`k=0`$, $`h=\infty`$ and $`d=1/(2\pi\sigma a^2)`$. With $`B=2(k+2)`$,
removing the series resistance and the shunt inductance
```math
R=2(k+1)d,\qquad L=\mu_0\mu_r\sigma a^2\,d\left(\frac1B+\frac1h\right)
```
leaves the same form with $`k+2`$, $`h+B`$ and $`d(1+B/h)^2`$. Summing $`B`$ gives
$`h=mp_n`$ for the angular modes. For the net current $`h`$ stays infinite. With
the outside inductance in the ladder it starts at $`-\mu_r/\ln(a/r_0)`$ and gives
$`h=-q_n/\ln(a/r_0)`$. Mathematica checks this step
and also derives the first four resistances and inductances directly from the
Bessel series, with $`m`$ and $`\mu_r`$ symbolic. This identifies the elements;
it does not bound the error of a truncated ladder. The [mode ladders](../cln_mode_ladders/README.md)
describe the interior impedance alone. The formulas above also contain the
outside region of the wire.

## Coupling

Outside wire $`j`$, its vector potential is $`-c_0\ln(r/r_0)`$ plus
$`(a_j/r)^n`$ times $`c_n\cos n\theta+d_n\sin n\theta`$. A current $`q`$ gives
$`c_0=\mu_0q/(2\pi)`$ or $`c_n=\mu_0q/(2\pi n)`$. Let $`\delta`$ be the complex
vector from wire $`j`$ to wire $`i`$. Expanding about wire $`i`$ gives the
complex factors
```math
K_{mn}=\binom{n+m-1}{m}\frac{(-1)^m a_i^m a_j^n}{\delta^{\,n+m}},\qquad
K_{m0}=\frac{(-a_i/\delta)^m}{m},\qquad K_{00}=-\ln\frac{|\delta|}{r_0}.
```
For a cosine source the cosine amplitude at wire $`i`$ is $`\mathrm{Re}\,K`$
and the sine amplitude is $`-\mathrm{Im}\,K`$. For a sine source replace
$`K`$ by $`\mathrm iK`$ first. Collect these numbers in the real matrix $`T`$. Its
blocks for $`i=j`$ are zero.

A magnetic wire also answers an applied static field without any conduction
current. The answer has the amplitude $`P=(\mu_r-1)/(\mu_r+1)`$ times the
applied one for every $`m\ge1`$. With $`c=Cq+Pb`$ and $`b=Tc`$,
```math
b=(I-TP)^{-1}TC\,q.
```
The coupling matrix is $`L_c=(I-TP)^{-1}TC`$ plus the diagonal outside
inductance $`-\mu_0\ln(a/r_0)/(2\pi)`$ of each net-current mode.
$`L_c`$ is symmetric, so mutual inductances or current-controlled voltage
sources of gain $`sL_c`$ represent it. When every wire has $`\mu_r=1`$ the
first term is $`TC`$, and modes of the same wire stay uncoupled. Otherwise $`L_c`$
also couples the modes of one wire through its neighbours.

With incidence $`S`$ from ladder branches to mode currents, the bundle obeys
```math
(sL+R)\,i=S^TV,\qquad L=\mathrm{diag}\,(L_{2n+1})+S^TL_cS,\qquad q=Si.
```
Only the net-current modes have an external voltage per unit length. A change
of $`r_0`$ changes nothing when the net currents sum to zero. In the tested
bundles the stored energy is then positive. Without that condition the
inductance depends on $`r_0`$ and $`L`$ can have a negative eigenvalue, so a
passive network needs a return conductor in the model.

## Checks

[wire_bundle.wls](wire_bundle.wls) solves the same bundles by matching
$`A`$ and $`\mu_r^{-1}\partial_rA`$ on every surface. It uses no ladder, mode
impedance or translation formula. [wire_bundle.py](wire_bundle.py) contains
the ladder network and a second matching solution. Units are
$`\mu_0=1`$. The bundles have three unequal wires without a symmetry plane
($`\mu_r=1`$, or $`\mu_r=10,1,50`$) and four wires with $`\mu_r=10`$ on a
square whose side is 2.2 radii. The frequencies are 0.1, 1 and 10.
The table gives the relative Frobenius error of the admittance matrix at frequency 10,
with exact mode impedances unless stages are stated.

| Bundle | net current only | modes to 1 | modes to 2 | modes to 4 | 4 stages, modes to 12 | magnetization left out |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| three, μr = 1 | 17% | 1.6% | 0.2% | 0.005% | < 0.001% | none present |
| three, μr = 10, 1, 50 | 14% | 1.2% | 0.17% | 0.005% | 5.1% | 16% |
| four, μr = 10 | 11% | 1.6% | 0.32% | 0.013% | 0.31% | 20% |

Leaving out $`P`$ gives an error that more modes do not remove. The largest one
is 22% for the four wires at frequency 1. The number of stages needed grows with
$`\omega\mu_0\mu_r\sigma a^2`$, and the number of modes grows as the wires
approach each other.

## Corrections to SA-20-050

The following concerns the printed formulas of the paper cited above. Its
numerical results were not recomputed. $`J_0=\sigma`$ for the net current
($`E_0`$) and $`J_0=\sigma(r/a)\cos\theta`$ for $`H_1`$, as in the paper, and
$`\ell=\ln a`$ with $`r_0=1`$ in the unit of $`a`$. The index printed as
$`L_{2N+1}`$ in (39) is written $`L_{2n+1}`$ here.

| Equation | Printed | Correct |
| --- | --- | --- |
| (28) $`A_1`$, $`E_0`$ | $`\mu(a^2-r^2)/(4\pi a^2)`$ | $`\mu(a^2-r^2)/(4\pi a^2)-\mu_0\ell/(2\pi)`$ |
| (29) $`L_1`$, $`E_0`$ | $`\mu_0(\mu_r-4\ell)(\mu_r-12\ell)/(16\pi\mu_r)`$ | $`\mu_0(\mu_r-4\ell)/(8\pi)`$ |
| (30) $`J_2`$, $`E_0`$ | $`-\mu_r\sigma(a^4+6r^4-6a^2r^2)/(a^4(\mu_r-12\ell))`$ | $`-\mu_r\sigma(a^2-2r^2)/(a^2(\mu_r-4\ell))`$ |
| (31) $`R_2`$, $`E_0`$ | $`(5(\mu_r-12\ell))^2/(\pi\sigma a^2\mu_r^2)`$ | $`3(\mu_r-4\ell)^2/(\pi\sigma a^2\mu_r^2)`$ |
| (32) $`R_{2n}`$, $`E_0`$ | $`((2n+1)(\mu_r-4n\ell))^2/(\pi\sigma a^2\mu_r^2)`$ | $`(2n+1)(\mu_r-2n(n+1)\ell)^2/(\pi\sigma a^2\mu_r^2)`$ |
| (33) $`L_{2n+1}`$, $`E_0`$ | $`\mu_0(\mu_r^2-4n^2\mu_r+4n(n^3+4n^2+5n+2)\ell)/(8\pi(n+1))`$ | $`\mu_0(\mu_r-2n(n+1)\ell)(\mu_r-2(n+1)(n+2)\ell)/(8\pi\mu_r(n+1))`$ |
| (37) boundary, mode $`m`$ | $`\mu_rA_m+a\,\partial_rA_m=0`$ | $`m\mu_rA_m+a\,\partial_rA_m=0`$ |
| (38) $`R_{2n}`$, $`H_1`$ | $`(n+1)s_n/(\pi\sigma a^4\mu_r^2)`$ | $`4(n+1)s_n^2/(\pi\sigma a^2(\mu_r+1)^2)`$ |
| (39) $`L_{2n+1}`$, $`H_1`$ | $`\mu_0s_ns_{n+1}/(8\pi\sigma(2n+3)a^4\mu_r^2)`$ | $`\mu_0\mu_rs_ns_{n+1}/(2\pi(2n+3)(\mu_r+1)^2)`$ |

Here $`s_n=\mu_r+2n^2+4n+1`$. Equation (32) is right for $`n=0`$, and (37) for
$`m=1`$. The boundary condition in Algorithm 2, $`m\mu_r\tilde A+\partial_r\tilde A=0`$,
lacks the factor $`a`$ before the derivative.

The size chosen for $`J_0`$ does not explain the difference in (38), because it
cancels from $`R_{2n}/R_0`$. For $`\mu_r=1`$ and $`n=1`$ the printed ratio is 8 and the correct
one is 32. Equation (39) contains $`\sigma`$, which an inductance cannot.
With $`g`$ included in $`J_0`$, the correct (38) and (39) become the formulas
for $`m=1`$ in [One wire](#one-wire).

Run `python research/cln_wire_bundle/wire_bundle.py` and
`wolframscript -file research/cln_wire_bundle/wire_bundle.wls` to write the
two records. The [notebook](../../docs/33_round_wire_bundle.ipynb) shows the
errors, a seven-strand bundle and a current map.
