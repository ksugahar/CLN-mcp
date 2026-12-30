"""BEM-CLN knowledge base.

Per-element multipole CLN with Schur-F termination, assembled into
multi-conductor systems via integral-equation Green's function coupling.

The framework extends single-conductor Schur-F augmentation to multi-
conductor systems with:
  - Polarizability alpha(s) = volume - Y_cln(s) / sigma as the natural
    per-element variable (DC limit alpha=0; alpha -> V at high frequency
    in the simple 3D element, see the 3D topic for the shape factor)
  - 1/D^2 (2D) or 1/(4 pi D^3) (3D, separation across the moment) coupling
  - No phenomenological saturation factor (the exact alpha is bounded)
"""

BEM_CLN_OVERVIEW = """
# BEM-CLN: Per-Element Multipole CLN with Schur-F Termination

## What this is

A multi-element extension of the single-conductor Schur-F augmented
Cauer Ladder Network (CLN), suitable for assembling fast eddy-current
reduced-order models (ROMs) of small clusters of conductors using
natural open-boundary integral-equation coupling.

For a system of N conductors:

  Per-element DOF = N_Cauer + 1   (Cauer rungs + 1 Schur-F sqrt(s) block)
  Total DOF       = N (N_Cauer + 1)
  Coupling matrix = N x N (dense within element list, sparse overall)

Compare with FEM-element CLN (Takahashi 2024): ~60 N_Cauer DOFs per element
and bounded-domain only.  Compare with high-order curved FEM (p=3): ~60+
DOFs per element plus Kelvin/PML for open boundary.  BEM-CLN delivers
natural open boundary + the leading SIBC asymptote at modest DOF cost, if the
rational part of each element is strictly proper (it tends to zero as 1/s).

## Mathematical structure

### Per-element building block (whole-conductor CLN + Schur-F)

For a single isolated conductor in applied transverse B_0:

  Y_cyl(s) = pi a^2 sigma * 2 I_1(gamma a) / (gamma a I_0(gamma a))     (2D cyl)
  Y_cuboid(s) = sigma * Sum_{m,n,p odd} g^2_mnp / (1 + s tau_mnp)        (3D cuboid)
  Y_cyl_S(s) = Y_CLN_N(s) + K_SIBC^(cyl) sqrt(s) / (s + d)              (Schur-F)

The Schur-F form needs a strictly proper Y_CLN_N. A constant part D of the
rational model at high frequency would stay in the sum. Near DC the term adds
(K_SIBC/d) sqrt(s) for d > 0, which the exact response does not have: choose d by the
error in the band used.

### Polarizability (the right BEM variable)

  alpha(s) = "conductor volume" - Y_cln(s) / sigma   (per-element)
           = a^2 - Y_cyl(s)/(pi sigma)   (2D)
           = V   - Y_cuboid(s)/sigma     (3D)

Limits built in:
  alpha(0)        = 0           (no eddy current at DC)
  alpha(infinity) = a^2 (2D cylinder, exact) or V (simple 3D element,
                    which leaves out the shape factor: a sphere has 3V/2)
  |alpha(s)|     <= a^2 or V   (exact alpha on the imaginary axis; no saturation
                    factor needed. Check it for a truncated or augmented model.)

### Assembly (N elements)

  c_n = alpha(s) * B^local_n       (induced dipole strength)
  B^local_n = B_0 + sum_{m != n} (Green's function kernel) * c_m

In matrix form:
  (I - alpha(s) G) c = alpha(s) B_0 1_vec

with, for conductors separated across the applied field:
  2D coupling:  G_ij = 1 / D_ij^2
  3D coupling:  G_ij = 1 / (4 pi D_ij^3)
For conductors in line along the field G changes sign in 2D (-1/D_ij^2),
and is -2/(4 pi D_ij^3) in 3D.

System size: N x N.  Total polarizability: alpha_total = sum_n c_n / B_0.

## Limits

  DC:                alpha_total(0, D) = 0
  Far field:         alpha_total(s, D -> infty) = N alpha_single(s)
  PEC + coupling:    solve the matrix equation with alpha = alpha(infinity)
  SIBC tail:         The K_SIBC sqrt(s) block in each per-element Schur-F
                     gives the 1/sqrt(s) approach to the PEC limit
                     when the rational part is strictly proper; the
                     assembled system then has the same limit.

## Coupling models

  Phenomenological saturating coupling (2D, early form)  -> superseded
  Rigorous 2D polarizability coupling (1/D^2)           -> canonical for 2D
  3D quadrupole applied field (inhomogeneous drive)      -> same Schur block
  3D BEM-CLN with 3D dipole coupling                     -> dipole order only

  Open items: NGSolve A-formulation full-FEM cross-check of the 3D
  coupling, a real induction-heating workpiece with N >= 5 elements,
  and a SPICE realisation of the sqrt(s) block.

## Key result

The Schur block construction is *structurally invariant* across
single-conductor (vector decomposition), inhomogeneous applied field,
and multi-conductor BEM assembly: only the
scalar K_SIBC (or polarizability tensor) rescales.  This is what makes
the framework a candidate BEM-CLN solver kernel rather than just a
single-conductor ROM technique.
"""

BEM_CLN_2D_RIGOROUS = """
# Rigorous 2D BEM-CLN (canonical)

## Setup

Two parallel infinite Cu cylinders, radius a, separated by D along x,
applied uniform transverse B_0 in y direction.

  alpha(s) = a^2 [1 - 2 I_1(gamma a) / (gamma a I_0(gamma a))]
          = a^2 - Y_cyl(s)/(pi sigma)
  alpha(0) = 0,  alpha(infinity) = a^2

## 2D dipole-dipole coupling

A 2D dipole c cos(theta)/r at origin produces:

  Delta B_y(D, 0) = c / D^2     (along the applied field, for a separation
                                 perpendicular to it)

## 2-cylinder system (by symmetry m_1 = m_2 = m)

  m (1 - alpha(s)/D^2) = alpha(s) B_0
  alpha_total = 2 m / B_0 = 2 alpha(s) / (1 - alpha(s)/D^2)

  Solvability: |alpha(j omega)|/D^2 <= a^2/D^2 < 1 for D > a (exact alpha).
  Separate cylinders need D > 2a, which gives a^2/D^2 < 1/4.

  This is the dipole approximation. A neighbour's field is not uniform over a
  cylinder and also excites the higher multipoles, which are left out. The
  error grows as D approaches 2a: compare with a field solution there.

## N-cylinder linear chain (D_nm = |n-m| D)

  (I - alpha(s) G_2D) c = alpha(s) B_0 1
  (G_2D)_ij = 1 / (|i-j| D)^2 for i != j

  Solve N x N system at each frequency s, compute
  alpha_total = sum c / B_0.

## Limits to check (exact alpha, cylinders of radius a)

  - DC:           alpha_total(0) = 0
  - Far field:    alpha_total/(N alpha) - 1 = O(alpha/D^2), s != 0. For N = 2 it is
                  alpha/D^2 / (1 - alpha/D^2), about 2.5e-11 in the PEC limit
                  for a = 1 mm and D = 200 m. A smaller deviation at that distance needs a
                  smaller |alpha|, that is, a lower frequency.
  - Solvability:  a^2 lambda_max(G) < 1
  - PEC limit:    solve the N x N system with alpha = a^2

The rigorous 1/D^2 coupling on alpha (which has DC limit alpha=0 built
in) requires no phenomenological saturation factor: the earlier
g(s,D) = mu_0/(2 pi D^2) * s/(s + s_sat) is superseded.
"""

BEM_CLN_3D = """
# 3D BEM-CLN with dipole coupling

## Setup

Finite conductors of volume V, separated by D, in an applied uniform B_0.

  alpha_3D(s) = V - Y(s) / sigma
  alpha_3D(0) = 0

alpha is defined by the induced moment m = -alpha B_0 / mu_0.  The limit
alpha(infinity) = V in this formula leaves out the shape factor of the
exterior field.  A perfectly conducting sphere has alpha = 3 V / 2.  Use an
element response that includes the exterior when that difference matters.

## Dipole-dipole coupling

  B(r) = mu_0/(4 pi r^3) (3 (m.e) e - m),   e = r/|r|

With the separation across the applied field, m.e = 0 and

  Delta B / B_0 = +alpha / (4 pi D^3).

The induced moment opposes B_0, so its field at the side adds to B_0, as in
2D.  With the separation along the field the factor is -2 alpha / (4 pi D^3).

## N-conductor system (separation across the field)

  (I - alpha(s) G) c = alpha(s) B_0 1,   G_ij = 1 / (4 pi |r_i - r_j|^3)

c is alpha times the local field, in T m^3.  mu_0 has already cancelled.

## Practical magnitude

  5 x 2 x 1 mm (V = 1e-8 m^3), D = 15 mm:  V / (4 pi D^3) = 2.4e-4

The coupling grows as (size/D)^3.  It reaches percent level when the distance
is a few times the conductor size, where the dipole approximation itself also
needs a check against a field solution.
"""

BEM_CLN_NOTEBOOK_INDEX = """
# BEM-CLN verification cases (what to reproduce)

  2D, 2 cylinders, rigorous polarizability coupling (1/D^2)
  2D, N-cylinder linear chain, same coupling (N = 2, 3, 5, 10)
  3D, 2 cuboids, dipole coupling 1/(4 pi D^3)
  Quadrupole drive u_ext = (y^2 - x^2)/2 (2D long cuboid) and u_ext = xy (3D cuboid)
  Polarisation-resolved K_SIBC (vector decomposition of the applied field)

Each case checks the DC, far-field and PEC limits listed above against the
closed-form single-element polarizability.
"""


def get_bem_cln_documentation(topic: str = "all") -> str:
    """Return the full BEM-CLN documentation."""
    sections = {"overview": BEM_CLN_OVERVIEW, "2d": BEM_CLN_2D_RIGOROUS,
                "3d": BEM_CLN_3D, "notebooks": BEM_CLN_NOTEBOOK_INDEX}
    if topic == "all":
        return "\n\n".join(sections.values())
    if topic not in sections:
        raise ValueError(f"Unknown BEM topic '{topic}'. Available: all, " + ", ".join(sections))
    return sections[topic]
