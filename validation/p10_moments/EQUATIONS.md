# Positive measures, ladder realization and reorthogonalization

For positive masses w_i and times tau_i, the scalar transfer is
F(s)=sum_i w_i/(1+s tau_i). Its alternating Taylor moments are
m_k=sum_i w_i tau_i^k. Start symmetric Lanczos on diag(tau) with
sqrt(w)/sqrt(sum(w)) to obtain a Jacobi matrix J. The mass scale
c0=sum(w) gives F(s)=c0 e1^T (I+s J)^(-1) e1.

For the physical RC realization, apply the tridiagonal LDL recurrence
d1=J11 and d_i=J_ii-J_(i-1,i)^2/d_(i-1).
Set R1=c0, C_i=d_i/R_i, R_(i+1)=R_i (J_(i,i+1)/d_i)^2.
For the reciprocal series-first convention, use 1/R_i as the series resistance and C_i as the coefficient of s in each shunt impedance.
Stop when the residual norm vanishes or once all independent modes
have been retained. Two reorthogonalization sweeps project the tentative
next vector against the full retained basis before normalizing it.

Use masses 1, 3 and times 1, 2 for a positive finite measure.
The exact F is (4+5s)/((1+s)(1+2s)). The RC element arrays follow
from the Jacobi diagonal 7/4, 5/4 and off-diagonal sqrt(3)/4.
Compare their values and reconstructed transfer against the rational
form. Separately evaluate a clustered diagonal pencil in floating
point, comparing the Gram defect with one and two projection sweeps.
