# Matrix energy reduction and shifted ladder recursion

Use real SPD matrices K and M and a collocated load f. The full scalar
response is G(s) = f^T (K+s M)^(-1) f. For the physical RC convention
G is impedance. Starting with q=f and H=0, solve K t=q, set R=t^T K t,
and update H=H+t/R. Record C=H^T M H and set q=q-M H/C. Zero energy
ends the recursion. The full-order comparison uses every capacitor.

For the shifted RL convention G is admittance and Z=1/G is impedance.
Set A=K+s0 M, solve A j=f and initialize X=0. At each stage record
Rhat=1/(j^T A j), set X=X+Rhat j, record L=X^T M X and update
j=j-A^(-1) M X/L. Use physical q=s-s0 in the ladder. If a norm
vanishes, terminate before dividing by it. The full-size prefix retains
the final inductor.

Use two stages of K={{4,1},{1,3}}, M={{3,0},{0,2}}, f=(1,2)^T
and shift s0=1/2. The exact full response is
(15+14s)/(11+17s+6s^2). Admittance moments of degree k at s0 are
the coefficients of G(s0+q), or equivalently (-1)^k f^T
(A^(-1) M)^k A^(-1) f. Compare impedance and moments against the
full pencil. Omitting s0 in the shifted stage metric changes the first
resistance and fails the exact impedance at the expansion point.
