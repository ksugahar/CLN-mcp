# T-Omega solver selection

T-Omega defaults to `solver="ams"`. At zero shift, the coupled equations have a
block triangular structure. The T block uses CG with compact AMS in beta-zero
mode on the curl-curl operator. The Omega correction uses CG with compact AMG.
At positive shift, the T block includes the mass term and uses full compact AMS.
For small problems, select `solver="direct"` to use sparse Cholesky. Both routes
check the final original-system residual and raise on failure.

The former zero-shift ICCG backend was removed.
