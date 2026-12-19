# Round-wire impedance and zero-shift ladder

Inputs are physical radius a, conductivity sigma, permeability mu, Laplace
frequency s and the zero-shift ladder truncation index. Elements and impedance
are per unit axial length. Let z = s mu sigma a^2 and Rdc = 1/(pi sigma a^2).
The analytic impedance is Rdc times sqrt(z) I0(sqrt(z))/(2 I1(sqrt(z))),
where I is the modified Bessel function. The value at z = 0 is Rdc by
analytic continuation. The ratio is even in sqrt(z).

The zero-shift ladder starts with R0 and includes each consecutive index up to
the truncation index, inclusive. For k >= 0, R[2k] = (2k+1) Rdc and
L[2k+1] = mu/(8 pi (k+1)).

For a low-frequency check, the normalized Bessel series is the ratio of
the sums of (z/4)^m/(m!)^2 and (z/4)^m/(m! (m+1)!), for m >= 0.
The exact first three coefficients, starting with degree zero, are
1, 1/8 and -1/192. Evaluate this polynomial on a small nonzero z
to check both the physical normalization and the Bessel limit.
