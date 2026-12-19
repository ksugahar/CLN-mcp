# One-state exports and metric projection

Use `xdot = A x + B u` and `y = C x + D u`. The one-node RC
current-driven model with full capacitance termination has node voltage
as its state and output. Conservation gives C0 xdot = u - x/R0,
so (A, B, C, D) = (-1/(R0 C0), 1/C0, 1, 0).
At physical Laplace frequency s its impedance is R0/(1+s R0 C0).

For one series resistance and an inductance termination, the total
port voltage is u, and the state and output are the inductor current.
The shifted element law is vL = L0 (xdot - s0 x).
Conservation gives (A, B, C, D) = (s0 - R0/L0, 1/L0, 1, 0).
The physical admittance is 1/(R0+(s-s0)L0). Resistance and
inductance are for total circuit length in the formulas.

For a retained field basis E, a positive metric M, and full initial
field u0, form G=E^T M E and m=E^T M u0. Obtain x0 by solving G x0=m.
Full, retained, and residual norms are respectively u0^T M u0,
x0^T G x0 and (u0-E x0)^T M (u0-E x0). The retained circuit metric
must agree with G. Linear storage, if needed, is a separate quantity.

Use E columns (1,1,0)^T and (0,1,1)^T, M=diag(2,3,5) and
u0=(1,2,4)^T. Direct elimination gives x0=(-14,106)/31,
full norm 94, retained norm 2644/31 and residual norm 270/31.
