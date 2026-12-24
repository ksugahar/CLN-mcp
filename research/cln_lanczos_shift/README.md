# Expansion points as shifts of Lanczos

Let $`K,N`$ be real symmetric positive definite and set $`B=K+s_0N`$,
$`q=s-s_0`$. Assume $`B`$ is invertible. For the shifted port vector $`u`$,
solve $`(B+qN)a=Nu`$. Every transpose below is bilinear, including at a
complex shift.

## From the recursion to the circuit

Number stages by $`k=0,\ldots,m-1`$, and write $`a_k,j_k,R_k,L_k`$ for
$`a_{2k+1},j_{2k},R_{2k},L_{2k+1}`$, respectively. With $`a_{-1}=0`$,
$`L_{-1}=0`$ and $`j_0=u`$, define

```math
 R_k^{-1}=j_k^T N j_k,\qquad
 d_k=R_k B^{-1}Nj_k,\qquad a_k=a_{k-1}+d_k,\qquad
 L_k=a_k^T B a_k,\qquad j_{k+1}=j_k-a_k/L_k.
```

The $`a_k`$ are mutually $`B`$-orthogonal and the $`j_k`$ are mutually
$`N`$-orthogonal. For the induction, write $`a_i=L_i(j_i-j_{i+1})`$
and use $`Ba_k=Ba_{k-1}+R_kNj_k`$. When $`i<k-1`$ both terms
in $`a_i^TBa_k`$ vanish by the previous orthogonality. For $`i=k-1`$,
the two terms are $`L_{k-1}`$ and $`-L_{k-1}`$. Then
$`Nj_i=Bd_i/R_i`$ gives $`a_k^TNj_i=0`$ for $`i<k`$ and
$`a_k^TNj_k=L_k/R_k`$. The next current update preserves
$`N`$-orthogonality.
Equivalently the $`a_k`$ are unnormalized Lanczos vectors for $`T=B^{-1}N`$:

```math
 T a_k=L_k\{(a_k-a_{k-1})/R_k-(a_{k+1}-a_k)/R_{k+1}\}.
```

Here $`T^TB=BT`$. If $`S=B^{1/2}`$ is the symmetric square root obtained
in generalized mass-normalized coordinates, the corresponding
transpose-based operator is complex symmetric. More directly, in
$`N`$-orthonormal coordinates $`T`$ is the symmetric inverse of the
shifted stiffness. Hermitian Arnoldi generally produces a Hessenberg
matrix with entries above the first superdiagonal. The exact example
checks one such entry using unnormalized Hermitian orthogonalization.

Let $`\widetilde A=[d_k]`$ and $`\widetilde J=[R_kj_k]`$. Then
$`\widetilde J^TB\widetilde A=R=\operatorname{diag}(R_k)`$. From
$`a_k=L_k(j_k-j_{k+1})`$, the matrix
$`D=\widetilde J^TN\widetilde A`$ has diagonal $`L_k+L_{k-1}`$ and
off-diagonal $`-L_k`$ between stages $`k`$ and $`k+1`$.
The projected equations are $`(R+qD)i=e_1`$.
They are also the mesh-current equations of a ladder with series
$`R_k`$ and shared shunt impedances $`qL_k`$. Its input current for
unit input voltage is $`i_0`$, with $`Z_m=1/i_0`$.
Indeed $`u^TN\widetilde A=e_1^TD/R_0`$, so the projected admittance
from the next section reduces to $`e_1^Ti`$.

## Moments and physical frequency

The recurrence spans $`\mathcal K_m(T,Tu)`$ until a pivot vanishes.
The admittance of the full shifted system is

```math
 Y(q)=Z(q)^{-1}=u^TNu-q\,u^TN(B+qN)^{-1}Nu .
```

Equivalently $`Y(q)=u^TN(I+qT)^{-1}u`$. Here
$`D=\widetilde J^TNT\widetilde J`$ and
$`R=\widetilde J^TN\widetilde J`$, so the ladder is the Galerkin
model of this admittance in $`\mathcal K_m(T,u)`$. For
$`M(q)=N(I+qT)`$ and right-hand side $`Nu`$, the leading $`m`$
solution coefficients lie in this space. The Galerkin error
$`e=O(q^m)`$ gives the output error $`u^TNe=e^TM(q)e=O(q^{2m})`$.
Thus both $`Y`$ and $`Z`$ match through degree $`2m-1`$ when
$`Y(0)\ne0`$. For the real projection below the same error identity
applies with $`M(s)=K+sN`$.

To shift one fixed physical transfer, express its port and constant term
at the new center. For example $`Y_{\rm phys}(s)=f^T(K+sN)^{-1}f`$
has the displayed shifted form in mass-normalized coordinates when
$`u=B^{-1/2}f`$, by the resolvent identity. In those coordinates $`B^{-1/2}`$
commutes with $`T`$, which is why the ladder and a projection using the
original drive can be constructed from related, but different, vectors.
Holding the shifted port $`u`$ fixed while changing $`B`$ would generally
change the physical transfer. With consistent ports the exact transfer
is invariant under re-expansion and the finite ladder depends on the shift.

Each $`qL_k`$ equals $`sL_k-s_0L_k`$. A positive real shift adds a
negative series resistance in this branch and a complex shift generally
makes both terms complex. Element positivity in $`q`$ alone gives
no passivity guarantee in $`s`$. A single complex shift generally
gives a finite ladder with $`Z_m(\bar s)\ne\overline{Z_m(s)}`$.

For the real resolvent transfer use $`v_r=(B^{-1}N)^r B^{-1}f`$,
$`r=0,\ldots,m-1`$, and project the original $`K+sN`$ onto the real
span of their real and imaginary parts. This costs the same $`m`$
complex solves and at most $`2m`$ real states. For a real full-rank
basis $`V`$, $`V^TKV`$ and $`V^TNV`$ are positive definite, so the
reduced resolvent poles are real and negative. Its complexified span
contains both moment sequences. The same Galerkin argument gives
contact through degree $`2m-1`$ for $`Y_{\rm phys}`$ at both centers,
also for $`Z_{\rm phys}`$ when its admittance is nonzero there.

A real model that interpolates at $`s_0`$ also interpolates at $`\bar s_0`$.
Matching both by projection takes both snapshots in the complexified span of
the real basis, but only one of them is solved. For real $`K,N,f`$ the solution at $`\bar s_0`$ is the
conjugate $`\bar x`$ of the solution $`x`$ at $`s_0`$, and

```math
 \operatorname{span}\{x,\bar x\}=\operatorname{span}\{\operatorname{Re}x,\operatorname{Im}x\},
 \qquad
 x\bar x^T+\bar x x^T=2\left(\operatorname{Re}x\operatorname{Re}x^T+\operatorname{Im}x\operatorname{Im}x^T\right).
```

The spans are over the complex numbers. The two real vectors are independent
unless $`x`$ is a complex multiple of a real vector, as for a single mode or for
$`K`$ proportional to $`N`$; then the pair adds one real state.

The second identity says that a POD of the pair of snapshots and a POD of the
two real vectors have the same modes. The real model has
$`Y(s)=f^Tf-s\,g^T(K_r+sN_r)^{-1}g`$ with $`N=I`$ and $`g=V^Tf`$. Its poles
$`-p_i`$ are negative and
$`Y=(f^Tf-g^Tg)+\sum_i w_ip_i/(s+p_i)`$ with $`w_i\ge0`$ and
$`f^Tf\ge g^Tg`$, so its Cauer expansion at $`s=0`$ has positive elements
only, once modes with $`w_i=0`$ are left out and the expansion stops when the
remaining modes are used up. The drivers extract that ladder for an exact five-mode example and for
the wire at $`s_0=100j`$.

In the lossless wave pencil the shift enters as $`s_0^2=-\omega_0^2`$, which
is real and equal for both signs. One real snapshot is then sufficient.

## Zero pivots and waves

For a real positive shift and real drive, $`B`$ and $`N`$ are positive
definite. If $`j_k\ne0`$, then $`R_k>0`$. The identity
$`Ba_k=\sum_{h\le k}R_hNj_h`$ shows $`a_k\ne0`$ because the
nonzero $`j_h`$ are mutually $`N`$-orthogonal. Hence $`L_k>0`$.
A vanished $`j_{k+1}`$
makes the current span $`T`$-invariant by the recurrence and means
the Krylov space is exhausted. In the complex case the bilinear
norm can vanish for a nonzero vector. For $`K=\operatorname{diag}(1,2,3)`$,
$`N=I`$, $`u=(1,1,1)^T`$, and $`s_0=-2+i/\sqrt3`$, let
$`w=B^{-1}u`$. Then $`w^Tw=(\sum_i w_i)^2/3`$, $`L_0=(\sum_i w_i)/9`$,
and $`j_1=u-3w/\sum_i w_i`$ is nonzero with $`j_1^Tj_1=0`$.
This example has $`\operatorname{Re}s_0<0`$. It gives no
conclusion about breakdown when $`\operatorname{Re}s_0>0`$.

In a lossless wave pencil use $`\xi=s^2`$ and $`q=\xi-\xi_0`$.
For $`s_0=i\omega_0`$, $`B=K-\omega_0^2N`$ is indefinite when
$`\omega_0^2`$ is between the extreme generalized eigenvalues and
away from an eigenvalue. In the same three-mode example $`L_0`$ is
$`\sum_{k=1}^3(k-\omega_0^2)^{-1}/9`$, with zeros
$`\omega_0^2=2\pm1/\sqrt3`$.

For spatial proportionality write conductivity and permittivity as
$`\sigma(x)=\sigma_*g(x)`$, $`\epsilon(x)=\epsilon_*g(x)`$, with
the common spatial weight included in $`N`$. The scalar factor is
$`\xi=s(\sigma_*+s\epsilon_*)`$, from the conducting and displacement
current terms in the wave equation. The branch becomes
$`L_k\epsilon_*s^2+L_k\sigma_*s-L_k\xi_0`$.
Here $`[\xi]=\mathrm{S}/(\mathrm{m}\,\mathrm{s})`$ and if $`R_k`$
is in ohms then $`[L_k]=\Omega/[\xi]`$. Thus $`L_k\sigma_*`$ is
in henries, $`L_k\epsilon_*`$ is in $`\Omega\,\mathrm{s}^2`$ and
the offset is in ohms. The quadratic term is a second-derivative
impedance, which differs from the impedance of an ordinary capacitor.
Without spatial proportionality the two terms generally multiply
different matrices and this scalar substitution does not apply.

## Round wire and reproducibility

For normalized radius, conductivity and permeability equal to one,
the internal impedance per unit length under current drive is
$`Z=xJ_0(x)/(2\pi J_1(x))`$ with $`x=\sqrt{-s}`$. Its normalized
admittance $`y=1/(\pi Z)`$ obeys $`s y'=1-y-s y^2/4`$ by the
Bessel derivative identities. The ratio recurrence for $`J_n`$
gives the zero-shift series resistances $`R_{2n}=(2n+1)/\pi`$
and shunt coefficients $`L_{2n+1}=1/[8\pi(n+1)]`$. In fact, if
$`g_n=xJ_{n+1}(x)/J_n(x)`$, then $`g_n=-s/[2(n+1)-g_{n+1}]`$.
Starting with $`\pi Z=(2-g_1)/2`$ and eliminating successive ratios
gives the normalized ladder $`\pi Z=1+s/(8+s/(3+s/(16+\cdots)))`$.
The Bessel product also gives
$`Y(s)=4\pi\sum_{\ell\ge1}(\lambda_\ell+s)^{-1}`$, with
$`\lambda_\ell`$ the squared positive zeros of $`J_0`$.
Use the full Bessel admittance for the four-stage ladder, and
the 400-mode sum as the full-order reference for the real
projection. In the latter, write the finite sum in fixed real port form
$`Y(s)=f^Tf-sf^T(K+sI)^{-1}f`$, with
$`K=\operatorname{diag}(\lambda_\ell)`$ and $`f_\ell=\sqrt{4\pi/\lambda_\ell}`$.
The band uses 501 equally spaced logarithmic points between
$`\omega=10^{-2}`$ and $`10^{2.5}`$.

For the ladder, let $`F_k`$ be the impedance of the subladder
starting at $`R_k`$. Read $`R_k=F_k(0)`$ and $`L_k=F'_k(0)`$.
The series for the next subladder follows from
$`F_{k+1}^{-1}=1/(F_k-R_k)-1/(qL_k)`$.
After four stages terminate with $`F_3=R_3+qL_3`$. Both drivers
derive the coefficients from the Bessel model. The Python driver
uses Bessel derivatives, and the Wolfram driver uses the admittance
differential equation. Run from any directory with
`python research/cln_lanczos_shift/shift.py` (NumPy, SciPy and mpmath),
or `wolframscript -file research/cln_lanczos_shift/shift.wls`.
Each writes its own record beside the driver. The contract compares
exact rational strings, element values to relative tolerance $`10^{-11}`$
and the two response diagnostics to relative tolerance $`10^{-9}`$,
with absolute tolerances $`10^{-13}`$ and $`10^{-12}`$, respectively.

## References

The expansion-point interpretation, complex shift and wave extension
are due to K. Sugahara and T. Mifune, *Parameter Shift in Lanczos
Algorithm*, IEE Japan SA-19-067 / RM-19-087, 2019 (Japanese), and
*Cauer Ladder Network Method Related With Lanczos Algorithm*, IEE
Japan EMT-19-147, 2019 (Japanese), and *Cauer Ladder Network Method
with Expansion Points Related with Parameter Shift in Lanczos Algorithm*,
CEFC 2020 digest. The numerical realness, projection and breakdown
examples above are checks of this formulation.
[Author bibliography](https://research.kindai.ac.jp/search/detail.html?lang=en&systemId=d925d6db10a01a1e)

- A. Kameari et al., *Cauer Ladder Network Representation of Eddy-Current
  Fields for Model Order Reduction Using Finite-Element Method*,
  IEEE Trans. Magn. 54(3), 7201804, 2018.
  [Bibliographic record](https://www.ele.kindai.ac.jp/laboratory/sugahara/research/publications.html)
- K. Kuriyama et al., *Cauer Ladder Network With Multiple Expansion Points
  for Efficient Model Order Reduction of Eddy-Current Field*, IEEE Trans.
  Magn. 55(6), 7203404, 2019. [DOI](https://doi.org/10.1109/TMAG.2019.2900766)
- S. Hiruma and H. Igarashi, *Model Order Reduction for Linear Time-Invariant
  System With Symmetric Positive-Definite Matrices: Synthesis of
  Cauer-Equivalent Circuit*, IEEE Trans. Magn. 56(3), 7400608, 2020.
  [Repository record](https://hdl.handle.net/2115/77540)
- P. Feldmann and R. W. Freund, *Efficient Linear Circuit Analysis by Padé
  Approximation via the Lanczos Process*, IEEE Trans. CAD 14(5), 639–649,
  1995. [DOI](https://doi.org/10.1109/43.384428)
- R. W. Freund, *Conjugate Gradient-Type Methods for Linear Systems with
  Complex Symmetric Coefficient Matrices*, SIAM J. Sci. Stat. Comput.
  13(1), 425–448, 1992. [DOI](https://doi.org/10.1137/0913023)
