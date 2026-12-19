# Series impedance of a perfectly conducting coaxial enclosure

Inputs are the round conductor radius a, wall radius b > a, axial length h,
conductivity sigma, permeability mu and physical Laplace frequency s.
Assume an axially invariant conductor, zero conductivity in the annulus,
a perfectly conducting outer wall and a unit total current. Define
kappa^2 = mu sigma s and x = kappa a. The regular conductor solution
has axial current density J(r) = kappa I0(kappa r)/(2 pi a I1(x))
and azimuthal magnetic field H(r) = I1(kappa r)/(2 pi a I1(x)).
For a < r < b, H(r) = 1/(2 pi r). Integrating this last field from
a to the wall gives Lwall = mu h log(b/a)/(2 pi).

The conductor impedance is h J(a)/sigma and the total impedance adds
s Lwall. At s = 0 the current is uniform, giving Rdc = h/(pi a^2 sigma).
The derivative at zero is mu h/(8 pi) + Lwall, from the first regular
Bessel coefficient or from the magnetic energy at unit DC current.

For s = i omega, the real part of the total impedance is the conductor
loss h integral_0^a |J(r)|^2 2 pi r dr / sigma. The imaginary part is
omega times the sum of conductor and annular inductances. Those
inductances are mu h times the integral of |H(r)|^2 2 pi r dr
over each region. The annular integral supplies an independent check
of the sign of the wall contribution.
