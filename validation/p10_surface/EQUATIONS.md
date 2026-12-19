# Circular transfer and isolated Dirichlet tile weight

The regular circular conductor solution is expressed by modified Bessel
functions. With z=s mu sigma a^2 and Rdc=1/(pi a^2 sigma),
the internal impedance is Rdc sqrt(z) I0(sqrt(z))/(2 I1(sqrt(z))).
The normalized reciprocal admittance is its reciprocal after
removing Rdc. It has limit one at zero. The circular surface driver returns this normalized admittance multiplied by z, giving unit low-frequency slope.

For Dirichlet diffusion on the disk of radius a, radial modes contribute
eigenvalues lambda_k=(j_0k/a)^2 and constant-drive weights
g_k=4 pi a^2/j_0k^2. The k-th heat content term is g_k exp(-t lambda_k).
A finite truncation is compared at equal mode count.

For a right-isosceles tile 0<y<x<a with Dirichlet edges, the normalized
mode for (m,n)=(1,2) is (2/a) times the difference of the two square
sine products with exchanged indices. Its eigenvalue is 5 pi^2/a^2;
integrating the mode over the tile gives 16a/(3 pi^2). The squared
constant-drive weight is 256a^2/(9 pi^4). Removing that weight changes
positive-time heat content while preserving the eigenvalue.
