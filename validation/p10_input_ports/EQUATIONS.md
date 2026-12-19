# Exact ports on a finite pencil

Inputs are symmetric positive-definite matrices K and N and a rational,
nonzero Laplace frequency s. Write A(s) = K + s N. For a prescribed
unit boundary degree of freedom b, the interior is free with zero load.
The dynamic boundary reaction is the Schur complement S(s). The conjugate
admittance is S(s)/s, with an excitation term S(0)/s. Their difference is
the matched response admittance. The unit boundary load H-input impedance
is s times the (b,b) entry of the inverse pencil. The product of the
matched B-admittance and H-impedance is one.

For a current driven with columns P in the full space and outputs paired
with those columns, the transfer is s P^T A(s)^(-1) P. This definition
uses the exact ordered normalization of each input vector. It applies
to two independent columns even when the physical interpretation of
the columns differs.

For K = diag(2, 3), N = diag(1, 2), and the ordered columns
p = (1, 0)^T, q = (1, 2)^T, the entries at s = 1 are 1/3, 1/3,
1/3, and 17/15 in row-major order. Substituting (0, 1)^T for q
changes the cross entry to zero.
