# Reorthogonalized Lanczos for a physical RC ladder

For symmetric positive definite field matrices $K,M$ and collocated load $b$,
the transfer is $Z(s)=b^T(K+sM)^{-1}b$. Let $K=U^TU$ and run symmetric Lanczos
on $U^{-T}MU^{-1}$ from $U^{-T}b/\sqrt{c_0}$, where $c_0=b^TK^{-1}b$.
Two sweeps over every retained vector implement full reorthogonalization.
Mapping the Lanczos vectors back with $U^{-1}$ gives the columns of $Q$.
In exact arithmetic $Q^TKQ=I$, $Q^TMQ=T$, and $Q^Tb=\sqrt{c_0}e_1$.
The reduced transfer is $c_0 e_1^T(I+sT)^{-1}e_1$.

## From the Jacobi matrix to elements and modes

Use indices $i=1,\ldots,n$ for the paired ladder elements $R_{2i-2},C_{2i-1}$.
Write $\alpha_i=T_{ii}$ and $\beta_i=T_{i,i+1}>0$. The forward LDL pivots are
$d_1=\alpha_1$ and $d_{i+1}=\alpha_{i+1}-\beta_i^2/d_i$. Set

$$
R_1=c_0,\qquad C_i=d_i/R_i,\qquad R_{i+1}=R_i(\beta_i/d_i)^2.
$$

Here $R_i,C_i$ denote the paired arrays in the Python energy model.
The pivots are positive for SPD $T$. With $S=\operatorname{diag}(1,-1,1,\ldots)$,
$D=\operatorname{diag}(\sqrt{R_i})$, and $B=I-\operatorname{diag}(1,\ldots,1;1)$
(unit diagonal, negative unit superdiagonal), the factorization gives

$$
STS=D B^T\operatorname{diag}(C_i) B D.
$$

The even field columns are $E=QSD^{-1}$ and the odd columns are $H=EB^{-1}$.
Thus $h_i=\sum_{j\le i}e_j$, $E^TKE=G=\operatorname{diag}(1/R_i)$,
$E^TME=M_c=B^T\operatorname{diag}(C_i)B$, $H^TMH=\operatorname{diag}(C_i)$,
and $E^Tb=e_1$. The port transfer $e_1^T(G+sM_c)^{-1}e_1$ has the scalar
continued fraction obtained by starting at $z_{n+1}=0$ and evaluating
$z_i=[1/R_i+(1/(sC_i)+z_{i+1})^{-1}]^{-1}$ backwards. Reciprocating the
transfer gives the series-resistance convention of `cln.ladder` with the
series resistances $1/R_i$ and shunt impedances $s C_i$.

## Experiments

The seed-1 fixture uses the two NumPy QR frames, spectra and load of
`test_reorthogonalization_restores_ladder_accuracy`. All three routes load the
same stored matrices. The slab uses 80 quadratic elements on the normalized
half thickness. Its magnetic field solves $-H''+sH=0$, with $H(0)=0$ and
$H'(1)=1$. The weak form has the stiffness and mass integrals on $[0,1]$ and
the surface evaluation load. Its port transfer is $H(1)=\tanh(\sqrt{s})/\sqrt{s}$.
Taking the reciprocal gives the normalized sheet impedance
$Z/Z_{dc}=\sqrt{s}\coth(\sqrt{s})$. The record includes the full FE error against
this analytic result, and each ladder's errors against both references.

The JSON includes every requested dimension for the physical recursion,
plain Lanczos, and fully reorthogonalized Lanczos. Physical recursion includes
both the requested candidate and the largest certified prefix. The Wolfram
Language physical route records a non-positive element without raising. The four audit
residuals use the entrywise scalings of `cln.energy` and its $10^{-8}$ tolerance.
The `close_ritz_pairs_global` count uses adjacent Ritz gaps below $10^{-6}$ times the largest
absolute Ritz value. This threshold also counts distinct small eigenvalues.
The `local_ghost_count` uses $10^{-6}$ times the larger absolute value of each pair.

## Results

On the seed pencil, the physical recursion kept five certified stages, with
maximum relative impedance error about 1. At 30 stages, plain Lanczos measured
about 0.62 and failed the audit. Machine-precision reorthogonalization measured
about 8.32e-10 and passed the audit, with dissipation and capacity residuals of
4.24e-10 and 1.08e-9. All elements stayed positive through 40 stages. At 35
and 40 stages the machine capacity residual exceeded the 1e-8 certificate
tolerance, reaching 1.44e-8 and 7.12e-8.

The float64 dense reference and float64 ladder share an accuracy floor of
about 8e-10, consistent with the scale of cond(K) times machine epsilon.
The seed record retains the full machine scan and also
reports a 110-digit rerun of the reorthogonalized route on the same input
values. The latter measured a 30-stage error of about 2.66e-42, independently
checked with NumPy object arrays using Decimal arithmetic. The high-precision
error measures the approximation to the stored pencil.

On the slab, the physical recursion kept four certified stages. At 30 stages,
plain and reorthogonalized Lanczos had comparable sheet-impedance error
(about 1.68e-3 against the analytic reference, set by the FE error). Against
the full FE solution their errors were about 1.84e-6 and 3.78e-12,
respectively. Reorthogonalization passed the certificate at every measured
slab dimension through 40. Plain Lanczos failed it from 10 stages onward.

## Reproduce

Run from this directory with a Wolfram kernel available. Supply the version
reported by `wolframscript -version` as the second script argument.

```sh
wolframscript -file reorth_cln.wls results.json 1.13.0
```

The script verifies the rational identities at three through five stages before
running the numerical scans. Timings in the record are elapsed seconds for
individual fits and for the two scans. The NumPy record tests run without Wolfram.
