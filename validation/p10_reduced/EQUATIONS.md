# Small energy POD and nonlinear decay kernels

For symmetric positive-definite K and S and load b, use the first two
Taylor snapshots v0=K^(-1)b and v1=-K^(-1)S v0. In whitened energy
coordinates K=U^T U, compute an orthonormal basis for U[v0,v1].
Map the basis back by U^(-1) to a field basis V. The reduced transfer
is (V^T b)^T [V^T(K+s S)V]^(-1) (V^T b).
Use K={{4,1},{1,3}}, S=diag(3,2), b=(1,2)^T and s=2.
The two snapshots span the full two-dimensional space and the exact
full value is 43/69. Removing the second independent snapshot changes it.

One nonlinear coordinate has the restoring force 2 x + x^3.
For a transient with no applied load, mass m=2 and initial x=1,
the scalar equation is m xdot=-(2 x+x^3). Separation gives
x(t)=exp(-t)/sqrt(1+(1-exp(-2t))/2). Compare an independent
time integrator at t=1/2. Doubling m changes the transient.
