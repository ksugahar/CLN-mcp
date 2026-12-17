# T-Omega solver selection

T-Omega defaults to `solver="direct"` at zero and positive real expansion
points. At zero shift, sparse Cholesky factors the mass-regularized operator
and refinement targets the original consistent singular system. At positive
shift, sparse Cholesky factors the original operator directly. Both routes
check the final original-system residual and raise on failure.

The former zero-shift ICCG backend was removed.
