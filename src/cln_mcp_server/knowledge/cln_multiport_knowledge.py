"""CLN multi-port / multi-expansion / 3D extensions.

Source-side and structural extensions of the basic single-port linear
CLN: vector port impedance Z_ij, multi-expansion-point convergence
acceleration (Kuriyama 2019), the tile picture, and the 3D extension.

See `cln_knowledge.py` for the canonical single-port background (Kameari-
Ebrahimi-Sugahara-Shindo-Matsuo 2018 base paper, basic recursion,
Cauer ladder topology, single-expansion convergence).  The topics here
turn the textbook single-port CLN into a tool that handles real
engineering systems (transformers, multi-conductor coils, Litz wires,
WPT, 3D iron).
"""

OVERVIEW = """


# CLN extensions: multi-port, multi-expansion, tiled, 3D

The vanilla CLN of Kameari et al. 2018 builds a SCALAR ladder that
matches a single-port impedance Z(jw) of an eddy-current FEM problem.
That is enough for a one-winding inductor on a textbook geometry.
Real engineering systems require four extensions that this module
covers:

  1. MULTI-PORT
     -- N-conductor windings, transformers, multi-source coils
     -- Output: a Y_ij(jw) (or Z_ij(jw)) MATRIX, not a scalar
     -- Two formulations exist: "voltage-controlled-current-source"
        coupled CLNs (EMT2017-65) and "matrix-form Kameari"
        (Matsuo et al. 2018); the matrix form converges at lower
        ladder order so it is the preferred choice.

  2. MULTI-EXPANSION POINT
     -- Add s_0 != 0 (typically s_0 = j*omega_0 of the operating
        frequency) so the same ladder works DC -> high-f with few
        stages.
     -- Replace the static operator C^T nu C by K = C^T nu C + s_0
        sigma (or K = C rho C^T + s_0 mu for T-formulation).  Same
        recursion, K^{-1} replaces (C^T nu C)^{-1}.
     -- Variants: 2D A-formulation, 3D A-formulation, T-formulation,
        and an A-K hybrid.
     -- Published as Kuriyama-Kameari-Ebrahimi-Fujiwara-Sugahara-
        Shindo-Matsuo 2019.
     -- In this repository: docs/expansion_point_validation.md.

  3. TILE PICTURE
     -- A graphical representation of ladder networks where each
        circuit element becomes a rectangular tile; total impedance
        = aspect ratio of the assembled tile pattern.
     -- A pedagogical / debugging tool, NOT a separate solver --
        helps visualize convergence and termination at a glance,
        especially for multi-port (multi-color-tile) cases.
        Implemented in cln.tiles (src/cln/tiles.py) and the MCP tool
        cln_tiles.

  4. 3D EXTENSION
     -- Vector A-phi formulation with HCurl/Nedelec edge elements
        + H1 nodal Lagrange multiplier (gauge).
     -- The dominant blocker historically has been HCurl gauge
        treatment (kernel of curl, ungauged null space) and 3D mesh
        density vs. 2D-axisym alternatives; the pragmatic choice is
        often 2D axisym when the device admits it, and 3D CLN is held
        in reserve.

Together these four turn CLN from a 2D textbook demo into a tool
that produces SPICE-compatible N-port equivalent circuits for
induction-heating coils, multi-turn air-core inductors, Litz
wires, transformers, and WPT pads -- all from one FEM solve.
"""

MULTIPORT_THEORY = """
# Multi-port CLN: theory

## From scalar Z to matrix Y_ij

The single-port CLN of Kameari 2018 produces one ladder generating
the scalar impedance Z(jw) seen at one terminal pair.  For an
N-port device (transformer, multi-coil WPT, multi-turn winding
with several externally addressable taps) the analog is a Y matrix:

    [ I_1 ]   [ Y_11 Y_12 ... Y_1N ] [ V_1 ]
    [ I_2 ] = [ Y_21 Y_22 ... Y_2N ] [ V_2 ]
    [ ... ]   [   ...              ] [ ... ]
    [ I_N ]   [ Y_N1 ...      Y_NN ] [ V_N ]

There are TWO derivations.

## Path A: coupled CLNs with voltage-controlled current sources
(EMT2017-65; see the multiport_y_vccs topic)

Idea: build ONE single-port CLN per port with the ordinary Kameari
recursion -- short all other ports, apply 1 V at port j.  CLN_j gives the
whole column j of Y.  Its input admittance is Y_jj.  The off-diagonal
Y_ij is a side-channel reading: the current that the electric modes of
CLN_j drive through the shorted port i.  The recursion already has these
fields, so this adds no extra solve.

Let v_2n be the voltage across the series resistor R_2n of CLN_j, and let
G_ij_2n (in siemens) be the current that the electric mode 2n of CLN_j
drives through port i per volt of v_2n.  In the circuit, port i gets a
voltage-controlled current source G_ij_2n that senses R_2n of CLN_j.

Y-parameter formulae:

    Y_11 = input admittance of CLN_1 (1 V at port 1, port 2 shorted)
    Y_22 = input admittance of CLN_2 (1 V at port 2, port 1 shorted)
    Y_21 = sum_n G_21_2n * v_2n / V_1     (in CLN_1, V_2 = 0)
    Y_12 = sum_n G_12_2n * v_2n / V_2     (in CLN_2, V_1 = 0)

For a reciprocal device Y_12 = Y_21, which checks the two ladders.

With one port driven and the others shorted, the resistors of that ladder
give the Joule loss of the field problem.  With several ports driven they
do NOT: the cross terms are missing.  Example: a real Y = [[2, 1], [1, 2]] S
with 1 V rms on both ports takes 6 W, and the resistors of the two ladders
take 4 W.  Use P = Re(sum_ij conj(V_i) Y_ij V_j), or rebuild the total
field before integrating the loss.

Once generated, the two-port CLN drops into LTspice and any external
circuit can be attached to either port without a new CLN.  A one-port CLN
also accepts any circuit at its own port, but what is connected to the
other ports is fixed inside it.

## Path B: matrix-form Kameari (Matsuo et al., IEEE TMAG 54(11) 2018)

For low-frequency power-electronics problems the two ports often
have ISOLATED grounds; the natural network description is the
INDUCTANCE MATRIX, not Z (which forces a common ground for a T
equivalent).  The matrix-form Kameari produces accurate results with
fewer ladder stages than the controlled-source two-port CLN, so it is
the preferred choice.

The matrix form generalizes equations (11)-(13) of the A-form
Kameari recursion (single port):

    C^T nu C (a_{n+1} - a_n) = (1/lambda_{2n}) sigma e_{2n}    (11)
    C (e_{2n+2} - e_{2n})    = -(1/lambda_{2n+1}) C a_{n+1}    (12)
    lambda_{2n}   = e_{2n}^T sigma e_{2n}                       (13a)
    lambda_{2n+1} = a_{n+1}^T C^T nu C a_{n+1}                  (13b)

into a MATRIX recursion where a_n and e_n carry one column per port
(so a_n is N_dof x N_port, not N_dof x 1), and lambda becomes an
N_port x N_port symmetric matrix.  See section MULTIPORT_CODE
for the recursion in pseudocode.

## Practical lessons

- For N ports the matrix lambda has N(N+1)/2 independent entries
  per stage.  For a 1-source two-port, a 5-stage matrix CLN matches
  FEM from DC to 1 MHz.

- Termination choice (R_terminate vs L_terminate, n even vs n odd)
  matters at higher frequency; a useful convention is L-termination
  with odd n=N (=2k+1) for best mid-band fit, R-termination with
  even n=N for best DC fit.

- The grounding topology (T equivalent vs PI equivalent vs raw
  matrix) is dictated by the application: PI equivalent works when
  port grounds are isolated (Y matrix), T equivalent forces common
  ground (Z matrix), inductance matrix works either way.
"""

MULTIPORT_CODE = """
# Multi-port CLN: algorithm

## Reference geometry

Two-port, parallel round-trip conductors:
- conductor radius a = 0.5 mm
- conductor spacing d = 0.1 mm
- conductivity sigma = 5.76e7 S/m (copper)
- region: x in [0, 15 mm], y in [-8 mm, 8 mm] for the small case,
  x in [0, 50 mm], y in [-25 mm, 25 mm] for the multi-turn case

## Recursion with multi-turn series connection (axisymmetric A-form)

    # First stage, n = 0: per-turn unit voltage, normalised for series
    for each turn i:
        j0n[i] = integral_{turn i} sigma * e0 / r
        vn[i]  = 1 / j0n[i]
    V = sum_i vn[i];   vn[i] /= V
    E[0]      = sum_i indicator(turn i) * e0 * vn[i]
    lambda[0] = 2 pi * integral sigma * E[0]^2 / r
    R0 = 1 / lambda[0]

    # magnetic stage n (even -> odd):
    J = sigma * E[n-1] / lambda[n-1]
    solve  integral (1/mu) grad(w) . grad(rA) / r  =  integral w J / r,
           rA = 0 on the outer boundary
    A = rA  (+ A[n-2] if n > 1)                 # accumulate
    lambda[n] = 2 pi * integral (1/mu) |grad A|^2 / r

    # electric stage n+1:
    E[n+1] = E[n-1]
    for each turn i:
        E[n+1] -= A[n] / lambda[n] * indicator(turn i)
        h       = integral_{turn i} sigma E[n+1] E[0] / r  / norm[i]
        E[n+1] -= h * E[0] * indicator(turn i)   # zero added net current per turn
    lambda[n+1] = 2 pi * integral sigma E[n+1]^2 / r

Notes:
- The `2*pi` factor and division by r are the axisymmetric volume
  integration measure dV = 2*pi*r*dr*dz.
- The step `E -= h * E[0] * (turn indicator)` makes the correction orthogonal
  to E[0] in every turn, so the turn currents stay as prescribed. It does not
  enforce orthogonality to the later modes: check those products separately.
- The lambda alternation (even = R-stage, odd = L-stage) is the
  same as the single-port recursion.

## Impedance reconstruction (continued fraction)

After lambda[0..N] are computed, the impedance at any frequency is
a closed-form continued fraction (no extra FEM solve):

    # lambda[even] = 1/R,  lambda[odd] = L
    s = j * 2 pi f
    if s == 0:
        Z = 1 / lambda[0]                      # every shunt inductor is a short
    else:
        n = N
        if n % 2:                              # last element is an inductor
            Z = s * lambda[n] + 1 / lambda[n-1];  n = n - 1
        else:                                  # last element is a resistor
            Z = 1 / lambda[n]
        while n > 0:
            Y = 1 / Z + 1 / (s * lambda[n-1])  # shunt inductor
            Z = 1 / Y + 1 / lambda[n-2]        # series resistor
            n = n - 2
    # Z is the port impedance at frequency f

## LTspice integration

Each two-port CLN can be exported as a SPICE netlist:

    R{port}_{n} n{port}_{n} n{port}_{n+2} {R(stage)}
    L{port}_{n} n{port}_{n+1} g{port} {L(stage)} Rser=0
    G{port}_{mport}_{n} n{port}_0 g{port} n{mport}_{n} n{mport}_{n+2}
                                              {coupling_gain}

with each port group sharing its own ground node g{port}.  LTspice
.ac sweep then reproduces the FEM impedance across the band.  The
single-port export of this repository is in src/cln/spice.py.
"""

MULTI_EXPANSION_THEORY = """
# Multi-expansion-point CLN: theory

## Why one expansion point hits a wall

Kameari 2018 expands around s = 0 (DC, the static magnetic
operator C^T nu C).  Each stage is a STATIC FEM solve.  The series

    e_2n+2 = e_2n - (1/lambda_{2n+1}) a_{n+1}                  (Kameari eq. 15)
    a_{n+1} = a_n + (1/lambda_{2n}) (C^T nu C)^{-1} sigma e_2n

matches the Taylor coefficients of the response at the expansion point,
so the accuracy is local.  For s_0 = 0 the distance to a target operating
frequency omega_op is |omega_op|, which can be large -- 85 kHz WPT,
500 kHz IH, MHz-band converters -- and many stages may be needed.

## The trick (Kuriyama 2019)

Introduce a NON-ZERO expansion point s_0 = j*omega_0.  Replace the
static operator C^T nu C by the COMPLEX-SHIFTED operator

    K = C^T nu C + s_0 sigma                                    (17)

and keep the recursion structure intact:

    K (a_{n+1} - a_n) = (1/lambda_{2n}) sigma e_2n              (14)
    e_{2n+2} - e_{2n} = -(1/lambda_{2n+1}) a_{n+1}              (15)
    lambda_{2n}   = e_{2n}^T sigma e_{2n}                       (16a)
    lambda_{2n+1} = a_{n+1}^T K a_{n+1}                         (16b)

K is invertible when s_0 is not a pole of the discrete problem.  The
poles are real and negative, so s_0 > 0 and s_0 = j omega_0 are safe on a
gauged space.  K^{-1} replaces (C^T nu C)^{-1}: one factorization for a
fixed shift, reused by every stage. A complex shift costs more arithmetic
per entry.  Boundary conditions and forcing terms are absorbed into a_0 / e_0 (the static seed) and the recursion ignores
them after stage 0.

The price: a_n and e_n become COMPLEX vectors (since K is complex),
lambda is complex, and the resulting ladder has complex L and R
elements.  Dropping the imaginary parts to keep the elements real is not a
small correction: for the scalar case C^T nu C = sigma = 1 at s_0 = j it
changes 1/(1 + j) into 1/2, a relative error of 0.71.
With a REAL shift s_0 > 0 (as in cln.TOmegaCLN) all elements stay real, the
factorization is real, and the distance to the point j*omega_op is
sqrt(s_0^2 + omega_op^2).

## What changes vs. single-expansion

| Aspect                  | s_0 = 0 (Kameari)   | s_0 = j omega_0        |
|-------------------------|---------------------|------------------------|
| LHS operator            | C^T nu C            | C^T nu C + s_0 sigma   |
| Cost per stage          | one static FEM      | one COMPLEX FEM (same  |
|                         |                     | sparsity)              |
| LU re-use across stages | yes (one factor)    | yes (one COMPLEX       |
|                         |                     | factor)                |
| Distance to the target  | |omega_op|          | |omega_op - omega_0|   |
| Reported for one 85 kHz | not accurate with   | few stages near 85 kHz |
| WPT case (Kuriyama 2019)| 100 stages          |                        |

## Multi-stage expansion (switch s_0 mid-way)

The most powerful variant: use s_0 = 0 for the first M stages
(captures the DC limit exactly), then SWITCH to s_0 = j*omega_op for
stages M+1..N (captures operating frequency exactly).  The
orthogonality auxiliary `p_{2i-1}` terms (Kuriyama eq. 11-12)
and one extra inductor L* appear at the switch point, but no
re-factorization of the FIRST M stages is needed.

The best switch stage depends on the problem: compare a few against a
reference.

## T-formulation variant

The T-formulation (current vector potential T, scalar magnetic
potential omega) admits the same expansion-point trick with

    K_T = C rho C^T + s_0 mu                                    (17, T-form)

where rho = 1/sigma is the resistivity matrix and mu the
permeability matrix.  Boundary handling is cleaner (no Coulomb
gauge needed) but the formulation is restricted to conductor-only
domain, so air must be handled externally.  This is the formulation
of cln.TOmegaCLN (src/cln/t_omega.py).

## 3D variant

The 3D case has the same K = C^T nu C + s_0 sigma form with
Whitney 1-form (edge) elements and Whitney 2-form (face) elements.
The added complication is the kernel of curl (Coulomb gauge or
tree-cotree decomposition) -- a Lagrange multiplier in H1 is one
choice (see THREE_D_EXTENSION below).

## A-K formulation

An "A and K" hybrid exists at research stage; the A-form 3D is the
default.
"""

MULTI_EXPANSION_CODE = """
# Multi-expansion-point CLN: algorithm

## Reference geometry

A simplest possible test: ONE circular conductor of radius a inside
a circular air bubble of radius b = 1.1*a.  Skin depth at f_0 = 100 kHz
for copper (sigma = 5.76e7, mu_0) is delta ~ 0.21 mm -- the conductor
radius 0.5 mm is ~ 2.4 delta, deep into eddy-current regime.

    f0 = 1e5          # expansion-point frequency (Hz)
    s0 = 2 pi f0      # expansion-point angular frequency
    N  = 8            # ladder stages

The expansion-point operator is the shifted weak form

    find Az:  integral (1/mu) grad(Az) . grad(w) + s0 sigma Az w
              = integral w J,          Az = 0 on the outer boundary

which replaces the static `integral (1/mu) grad(Az) . grad(w)` of the
vanilla CLN.  For n = 1 (the bootstrap stage) the same operator is
used with the boundary condition Az = -V on the outer boundary (V = 1
unit voltage drive) instead of an interior J forcing:

    E = Az
    lambda[1] = 1 / integral( (1/mu) |grad E|^2 + s0 sigma E^2 )
    A[1] = lambda[1] * E

## Impedance reconstruction with non-zero s_0

The continued fraction has a factor `s/(s - s_0)` on every R stage.
The recursion gives a ladder in q = s - s_0; the port impedance is that
ladder times s/q, which turns q L into s L and R into R s/q:

    s = j 2 pi f
    if s == 0:
        Z = 0                                  # L_1 is a shunt
    elif s == s0:
        Z = s0 * Ls[1]                         # limit, see below
    else:
        Z = 0;  n = N
        if n % 2:                              # odd termination = L
            Z = s * Ls[n];  n = n - 1
        while n >= 2:
            Z = Z + s / (s - s0) * Rs[n]       # R stage with correction
            Z = 1 / (1 / Z + 1 / (s * Ls[n-1]))   # shunt L stage
            n = n - 2
    # Z is the port impedance at frequency f

The `s/(s - s_0)` factor reduces to 1 when s_0 = 0 (recovering the
vanilla CLN reconstruction).

This is the Type 1 port: the ladder starts with the shunt inductor L_1 and
has no series R_0. The factor diverges when s -> s_0, so the tail branch
opens there and Z(s_0) = s_0 L_1 is exact. Here s is the Laplace variable
and s_0 = 2 pi f0 is real, so this point is not on the axis s = j 2 pi f.
A port that starts with a series R_0 has another topology, and this code
does not cover it.

## Three-term recurrence verification

Sanity-check orthogonality by re-deriving the three-term recurrence
from the recursion equations:

    lambda_{2n+1} e_{2n+2}
    + [(1/lambda_{2n}) K^{-1} sigma - (lambda_{2n+1} + lambda_{2n-1}) I] e_{2n}
    + lambda_{2n-1} e_{2n-2}                                  = 0

    lambda_{2n+2} a_{n+2}
    + [(1/lambda_{2n+1}) K^{-1} sigma - (lambda_{2n+2} + lambda_{2n}) I] a_{n+1}
    + lambda_{2n} a_n                                          = 0

Compute and print

    e_{2k}^T sigma e_{2n+2}    for all k <= n         (should be 0)
    a_{k+1}^T K a_{n+2}        for all k <= n         (should be 0)

at the end of the recursion, each divided by the norms of its two vectors.
Without this division a change of units changes the number. Normalized
magnitudes well above roundoff (about 1e-12) are a warning of a bug in the K^{-1} sparse-solve precision,
a Dirichlet BC leak, or a numerical instability in the
Gram-Schmidt step.
"""

PERIODIC_TILED = """
# Tile representation and periodic-cell CLN

## What the "tile" representation is

A graphical convention for ladder networks: each circuit element
becomes a rectangle whose

  - horizontal extent represents current,
  - vertical extent represents voltage,
  - aspect ratio (height/width) = impedance,
  - area = power.

A pure RESISTOR is a fixed-aspect-ratio tile (Ohm's law independent
of frequency).  A pure INDUCTOR is a tile whose horizontal extent
scales with 1/s at a fixed voltage, for real s > 0: the aspect ratio is
s L.  At large s it becomes tall and thin (looks like a high-Z element),
at small s it becomes wide and short (low-Z, "shorted out").  At s = j*omega
the impedance is complex and is not the aspect ratio of a rectangle.
A resistor tile has height R times its width: V/I = 2 gives a tile twice as
tall as wide, and only R = 1 gives a square.
SERIES connection of two elements = stack the tiles vertically.
PARALLEL connection = lay them side by side.  Total impedance =
aspect ratio of the assembled rectangle.

For an unshifted ladder that starts with R_0

    R_0 - L_0 - R_1 - L_1 - ... - termination (R_n or L_n)

the tile diagram is a sequence of tall thin L tiles inter-leaved
with R tiles of aspect ratio R_n, with termination as a final tile (R or L
depending on parity).

## Why use it

The tile picture makes three things instantly visible:

  1. WHERE the ladder converges:  far past the point where each
     L_k tile becomes much wider than its corresponding R_k tile
     (or vice versa), the remaining stages contribute negligible
     area -- this is the visual analog of the
     |Z_n - Z_{n-1}|/|Z_n| < tol termination criterion.

  2. TERMINATION choice (R vs L):  in this unshifted ladder every shunt
     inductor is a short at DC, so Z(0) = R_0 for both choices.  They differ at high frequency:
     a final R gives a finite limit, a final L grows as s L.

  3. MODE INSPECTION:  in multi-port plots each ladder stage is drawn
     as a tile of a different color -- it is immediately obvious which
     mode dominates the response at which frequency.

## How it appears in practice

Stage-by-stage tile diagrams (e.g. 49 stages of a multi-turn air-core
coil at f = 100 kHz and 1 MHz) are pedagogical / debugging artifacts,
not solver inputs.  Generate them with cln.tiles / the cln_tiles MCP
tool.

## Relation to Bloch / Floquet periodic CLN

NOTE: the "tile" is the GRAPHICAL tile, NOT a Bloch-Floquet
periodic-structure CLN.  A true periodic-cell CLN (unit cell + Bloch
phase) is the homogenization idea below.  These are distinct concepts.

## Homogenization by Biot-Savart CLN

A spiritually-similar but technically different idea: a unit cell
of a multi-conductor structure (e.g. a Litz wire bundle) is solved
ONCE with a Biot-Savart-derived boundary A condition, replacing
the full air-region mesh:

  - B_1 = 1 T uniform inside the cell (no mesh needed for L_1). With the
    average flux density as the coordinate its energy form is
    integral B_1^2/mu_0 = V_cell/mu_0, which is 1/L_1, not L_1. With the
    flux through an area S as the coordinate, divide it by S^2.
  - E_2 = electric mode induced by B_1, solved on the conductors only:
    curl E_2 = -B_1 (per unit s), div(sigma E_2) = 0, no normal current through
    the conductor surface, and zero net current in each isolated conductor.
    A conductor that continues into the next cell needs its own current
    condition on the cut faces. curl H is zero for the uniform B_1, so it
    cannot serve as the source.
  - B_3 (next magnetic mode) requires A_3 on a surface surrounding
    the conductors; A_3 from Biot-Savart over the known J_2 = sigma E_2:

        A_3(r) = mu_0/(4 pi) * integral over conductors of
                 J_2(r') / |r - r'| dV'                          (eq. 7)

    The periodic repetition of the cell is handled by SUMMING the
    Biot-Savart contributions of images displaced by lattice vectors
    d_k = (kx*dx, ky*dy, kz*dz), kx, ky, kz integers. Equal images mean zero
    phase shift between the cells. A finite set of images is a truncation.
    For closed currents with a net magnetic moment the B of a cell decays as
    1/r^3, so the 3-D sum of B converges only conditionally: its value depends
    on the shape of the summed region. Prescribe the average field, sum
    symmetric shells and check the cutoff. A decays more slowly and also needs
    a fixed gauge. A net current in a cell makes A decay only as 1/r, and this
    summation does not apply.

This is a path to "homogenized periodic CLN" -- a cousin to but not
the same as the graphical tiles (cf. Hiruma-Igarashi 2017, macroscopic
permeability).
"""

THREE_D_EXTENSION = """
# 3D CLN extension

## A-phi formulation

The continuous problem:

    curl(nu * curl A) + sigma*(j*omega*A + grad V) = J   in Omega
    div(sigma*(j*omega*A + grad V)) = 0                  in conductor
    n x A = 0                                            on S_boundary

V is the electric potential in volts.  The static magnetic step of the recursion
contains no V.  Its saddle-point form has another scalar, the Lagrange
multiplier phi in H1, which imposes the Coulomb gauge div A = 0 weakly.
This gauge does not impose div(sigma E) = 0: where sigma jumps or at the
conductor surface, sigma A . n is not continuous even if div A = 0.  The
electric step therefore needs its own scalar solve in the conductor.  The discrete spaces of the magnetic step are:

    V_curl = Nedelec (HCurl) space, n x A = 0 on S_boundary
    V_H1   = Lagrange (H1) space,   phi = 0 on S_boundary
    X      = V_curl x V_H1

The CLN recursion is the standard A-form one (Kameari eq. 11-13),
but assembled in 3D.  Each stage is a saddle-point solve:

    a((a, phi), (a', phi')) =
        int( (1/mu)*curl(a) . curl(a') ) dOmega
      + int( grad(phi) . a' ) dOmega
      + int( a . grad(phi') ) dOmega
    b((a', phi')) = int( a' . J ) dOmega

After stage `nStage` (Ao = the solved A):

    if nStage == 1:    A = R * Ao
    else:              A = A + R * Ao
    L = sum( int(R*J*A) dOmega )
    find psi:  int( sigma * (A - grad(psi)) . grad(psi') ) dOmega_c = 0,
               psi = 0 on the port terminals
    J = J - sigma * (A - grad(psi)) / L    # next-stage electric mode

Per-stage fields (Ao, A, B = curl(A), phi, J) can be written as Gmsh
`.msh v4.1` views for inspection of each ladder mode.

## What works, what doesn't

WORKS:
- Order-1 Nedelec + order-1 H1 multiplier on tetrahedral meshes
  (e.g. an extruded 2.5D cylinder, true 3D code).
- Direct solver for small N_dof (<~50k).  Memory blows up around
  100-200k DOF on a desktop machine -- larger problems need an
  iterative solver (BiCGStab or COCG/COCR with an AMS/HX-type
  preconditioner).

DOES NOT WORK / known issues:
- Boundary tags must match the mesh; hard-coding a single Dirichlet
  tag name breaks on a mesh with different boundary names.
- Multi-expansion-point + 3D is NOT yet combined: the A-form 3D
  recursion uses s_0 = 0.  Promoting Kuriyama 2019's
  K = C^T nu C + s_0 sigma to the saddle-point 3D form is open
  research.  (For conductor-only T-Omega with a real shift, see
  cln.TOmegaCLN.)

## Why 3D is held in reserve

For typical devices (axisymmetric coils, IH workpieces, WPT pads)
the 2D-axisymmetric path with the multi-port 2D Kameari recursion is
FASTER, BETTER VALIDATED, and produces the same Z_ij(jw) to
engineering accuracy.  3D is reserved for non-axisymmetric geometries
(transformers with asymmetric windings, motor rotors, fully 3D iron
yokes).
"""

LAB_LESSONS = """
# Hard-won lessons (multi-port / multi-expansion specific)

## L1. Always verify orthogonality at the end (every multi-port run)

After the recursion, compute the matrix

    M_ik = e_{2i}^T sigma e_{2k} / sqrt(m_i m_k),   m_i = e_{2i}^T sigma e_{2i}

for all i <= k (real fields with nonzero m_i) and print it.  Off-diagonal
entries with a magnitude above about 1e-10 are a warning that the
Gram-Schmidt step lost orthogonality -- usually a sign that K^{-1}
was solved with insufficient precision (single-precision direct
solver, or an iterative tolerance > 1e-12).  The stage count alone does
not decide the precision: let the measured M_ik and the solve residual decide.

## L2. Port-current normalization matters for multi-conductor series

In a multi-turn coil where all turns are connected in series
externally, `vn[i]` is, before the last line, the voltage that drives 1 A
through turn i:

    for each turn i:
        j0n   = integral_{turn i} e0 * sigma / r
        vn[i] = 1 / j0n          # per-turn unit-current voltage
    V = sum_i vn[i]              # sum of per-turn voltages = port V
    vn[i] /= V   for every i     # port voltage 1, current 1/V in every turn

The last line only scales the excitation to a port voltage of 1; leaving it out
changes the scale, not the connection. The per-turn voltages make the series
connection: they give every turn the same current, and the port voltage is
their sum. In the PARALLEL connection all turns share the two terminals, so
the voltage is common and the currents add. For N equal turns without mutual coupling
the two impedances differ by the factor N^2.

## L3. Matrix-form lambda is symmetric and never negative

In the matrix form the per-stage lambda is an N_port x N_port Gram matrix,
U^T W U, of real fields U with a positive material weight W. Then
x^T lambda x = (U x)^T W (U x) >= 0 for every x. Dependent ports make it
singular, not negative: two equal unit ports give the eigenvalues 2 and 0.

  - A small eigenvalue alone does not show dependence: with W = I the
    independent fields (1, 0) and (0, 1e-8) give 1 and 1e-16. Scale every
    nonzero column u by 1/sqrt(u^T W u) first, then compare the eigenvalues with a stated tolerance. Combine
    columns only if the kept ones reproduce the others, and keep the map from
    the kept columns to the original ports.
  - An eigenvalue that is negative beyond roundoff: an error in the assembly,
    the weight or the quadrature. Lost orthogonality cannot cause it, because
    x^T lambda x is a squared norm for any U, and changing the ports does not
    cure it.
  - Complex fields (s_0 = j omega_0) with a plain transpose: lambda is complex
    symmetric and this statement does not apply.

## L4. Termination parity changes the high-frequency limit, not DC

In the ladder R_0 in series, L_1 shunt, R_2 in series, ... every shunt
inductor is a short at DC, so Z(0) = R_0 for any number of stages.

    last element R  -> Z tends to a finite value as s -> infinity
    last element L  -> Z grows as s L as s -> infinity

The exact eddy-current impedance grows as sqrt(s) between the two.  A device
that is open at DC needs a different port or circuit, not another parity.

## L5. PI vs T equivalent has GROUNDING implications

PI equivalent (Y matrix) works for isolated grounds (transformer,
optocoupler, isolation amplifier).  T equivalent (Z matrix)
FORCES a common ground.  If your two ports have isolated grounds,
do NOT use a T equivalent -- use the inductance matrix directly (or
convert to PI).

## L6. K = C^T nu C + s_0 sigma is COMPLEX -- watch arithmetic precision

The expansion-point operator K (imaginary s_0) is a COMPLEX symmetric
(NOT Hermitian) sparse matrix.  A complex-symmetric LU factorization
is the natural fit; COCG / COCR (conjugate orthogonal methods) are the
natural iterative backends.  Casual use of CG (which assumes
Hermitian SPD) gives wrong answers on K -- check the matrix type
before choosing a solver.

## L7. The shifted ladder is a ladder in q = s - s_0

In single-expansion (s_0 = 0), the static seed a_0 satisfies
C^T nu C a_0 = j_0 exactly, so the stage-0 residual is exactly
zero.  At s_0 != 0, the seed satisfies K a_0 = j_0 BUT
K = C^T nu C + s_0 sigma INCLUDES the conductive term -- so the
residual at frequency s != s_0 is sigma * (s - s_0) * a_0 which is
zero only at s = s_0.  The recursion therefore expands in q = s - s_0, and
the port impedance is s/q times that ladder (MULTI_EXPANSION_CODE).
Without the factor s/(s - s_0) the two-element Type 1 admittance is wrong by
s_0/(s R_2): the error is largest at low frequency and vanishes at high
frequency.

## L8. Tile diagrams are pedagogy, not solver state

Tile diagrams are OUTPUT of a post-processing step -- they are not
consumed by any solver.  Their value is for write-ups and reviewer
explanations.  Do not try to "import" them into the recursion;
their information is already implicit in the lambda array.

## L9. 3D + multi-expansion + multi-port is unsolved (research-grade)

The triple combination (3D HCurl + s_0 != 0 + N port matrix) is
NOT yet validated.  A 3D A-phi prototype handles 3D + 1 port +
s_0 = 0.  For now, use the 2D axisym matrix CLN for multi-port +
multi-expansion; hold 3D in reserve for asymmetric geometries.

## L10. PEEC + CLN is a natural hybrid

PEEC (with PRIMA reduction) and CLN are both Krylov-based MOR
methods.  PEEC excels at filament-coil + air (no iron); CLN excels
at FEM-mesh + iron + eddy current.  A hybrid -- PEEC for the coil
L/R, CLN for the workpiece impedance delta-L -- is natural.  Treat
them as complementary, not competing.
"""


CITATIONS = """
# Citations

Published references for the extensions covered here.  The base
papers are listed by cln_references_and_docs.

## Multi-port CLN

@inproceedings{Sugahara2017EMT,
  author    = {Sugahara, K. and Kameari, A. and Shindo, Y. and
               Tokumasu, T. and Matsuo, T.},
  title     = {CLN method for multiple sources: extension to
               open-region problems},
  booktitle = {IEICE/IEEJ EMT technical meeting (Tendo)},
  number    = {EMT2017-65},
  year      = {2017},
}

@article{Matsuo2017MatrixCLN,
  author  = {Matsuo, T. and Kameari, A. and Sugahara, K. and Shindo, Y.},
  title   = {Matrix Formulation of the Cauer Ladder Network Method
             for Efficient Eddy-Current Analysis},
  journal = {IEEE Trans. Magn.},
  volume  = {54},
  number  = {11},
  pages   = {7205805},
  year    = {2018},
  doi     = {10.1109/TMAG.2018.2839768},
}

## Multi-expansion point CLN

@article{Kuriyama2019MultiExpansion,
  author  = {Kuriyama, S. and Kameari, A. and Ebrahimi, H. and
             Fujiwara, K. and Sugahara, K. and Shindo, Y. and
             Matsuo, T.},
  title   = {Cauer Ladder Network With Multiple Expansion Points for
             Efficient Model Order Reduction of Eddy-Current Field},
  journal = {IEEE Trans. Magn.},
  volume  = {55},
  number  = {6},
  pages   = {7203404},
  year    = {2019},
  doi     = {10.1109/TMAG.2019.2900766},
}

## Homogenization / periodic (relevant to TILED section)

@article{HirumaIgarashi2017Macroperm,
  author  = {Hiruma, S. and Igarashi, H.},
  title   = {Macro Toujiritsu wo Fukumu Kei no Toukai Kaeshi Goushin
             (Equivalent Circuit Synthesis of Systems with Macroscopic
             Permeability)},
  journal = {IEEJ Joint Technical Meeting on Static Apparatus and
             Rotating Machinery},
  number  = {SA-17-64, RM-17-95},
  year    = {2017},
}

## Background sibling MOR -- PRIMA (PEEC)

@article{Odabasioglu1998PRIMA,
  author  = {Odabasioglu, A. and Celik, M. and Pileggi, L. T.},
  title   = {PRIMA: Passive Reduced-Order Interconnect
             Macromodeling Algorithm},
  journal = {IEEE Trans. CAD},
  volume  = {17},
  number  = {8},
  pages   = {645--654},
  year    = {1998},
  doi     = {10.1109/43.712097},
  note    = {Cousin of CLN -- both use Krylov/Cauer expansion but
             PRIMA targets circuit-level PEEC matrices while CLN
             targets eddy-current FEM.},
}
"""


EUCLID_TILES = """
# Euclid's algorithm, continued fractions and the tile picture (EMT2017-65)

Source: K. Sugahara, A. Kameari, Y. Shindo, T. Tokumasu, T. Matsuo, "CLN method for multiple sources:
extension to open-region problems", IEICE/IEEJ EMT2017-65 (Tendo, 2017-11-10).

Euclid's algorithm on (22, 16): (22,16) -> (16,6) -> (6,4) -> (4,2) -> (2); gcd = 2.  Read as a continued
fraction it is
    16/22 = 1/(1 + 1/(2 + 1/(1 + 1/2)))
which is also the MINIMAL series-parallel realisation of 16/22 ohm with integer resistors:
    1 ohm in parallel with ( 2 ohm in series with ( 1 ohm || 2 ohm ) ).

Tile representation: a resistor carrying current I at voltage E is a rectangle of width I and height E,
so E : I = R : 1.  Series = stack vertically (common current), parallel = side by side (common voltage).
The network is one E x I rectangle; unit resistors are squares, and tiling the 22 x 16 rectangle by
squares (16, 6, 6, 4, 2, 2) IS Euclid's algorithm.  Tiles and Euclid correspond one to one.
A Cauer ladder at a real s (s > s0) is a resistive network ((s - s0) L acts as a resistance), so the
same picture applies: the CLN impedance map (R tiles split into Joule and s0*Wm parts).  Implemented
in cln.tiles (SVG, no plotting library) and the MCP tool cln_tiles.

Infinite rational functions: the same continued-fraction step applies to transfer functions.  Plate
E-mode (thickness d):  (1/z) tan z = 1/(1 - z^2/(3 - z^2/(5 - z^2/(7 - ...)))), giving the ladder
L_c, 3R_c, L_c/5, 7R_c, L_c/9, 11R_c, L_c/13, ...  with L_c = mu d, R_c = 4/(sigma d)
(flux through the thickness d per unit width, z^2 = -s sigma mu d^2/4).
Cauer continued fractions and Foster partial fractions are different finite
representations of the same analytic response. Compare their measured complex
error over a declared band at stated retained order and information budget;
this topic does not establish a universal convergence or speed ranking.
CLN = the field version: the FE modes are what the Euclidean step produces for the operator.
"""


MULTIPORT_Y_VCCS = """
# Multiport CLN through Y parameters (EMT2017-65)

For N ports, build one CLN per port with all OTHER ports SHORTED:
  Y11 : CLN at port 1 with port 2 shorted;  Y22 : CLN at port 2 with port 1 shorted;
  Y12 : the short-circuit current at port 1 mode by mode, from the port-2 CLN (and vice versa).
Circuit: each port is its own ladder R^(k)_0, L^(k)_1, R^(k)_2, ...; the port-to-port interaction is a
set of voltage-controlled current sources G_{i-j,2n} driven by the even-stage (resistor) voltages of the
other port's ladder.  Cost: N single-port CLN analyses.
Benchmark (2-D, two round conductors phi 0.45 and phi 0.85 with a 0.10 mm gap, open region by an
infinite-element-like shell, circuit check in LTspice): 6-stage CLN reproduces Y and Z parameters and the
series / parallel connections of the two conductors.
Open-region problems are handled by the exterior (here an absorbing shell; in CLN-mcp the static air is
condensed exactly onto the conductor surface).
Saturation-generated harmonics need extra surface ports, which is the same multiport mechanism.
"""




WIRE_BUNDLE = """
# Parallel round wires as coupled mode ladders

One ladder per wire and mode: the net current and each cos/sin(m theta).
Per unit length, with p_n = mu_r + 1 + 2 n (n + m + 1)/m and m >= 1:

  R_2n     = (m + 1 + 2n) p_n^2 / (2 mu_r^2 pi sigma a^2)
  L_(2n+1) = mu0 p_n p_(n+1) / (8 pi mu_r (2n + m + 2))

Net current: R_2n = (2n+1)/(pi sigma a^2), L_(2n+1) = mu0 mu_r/(8 pi (n+1)),
with -mu0 ln(a/r0)/(2 pi) kept in the coupling matrix (r0: reference distance).

Coupling matrix: L_c = (I - T P)^-1 T C, plus the logarithm above on the
diagonal of the net-current modes. T holds the outside fields translated from other wires, C is
mu0/(2 pi) or mu0/(2 pi m), and P = (mu_r - 1)/(mu_r + 1) is the static
magnetization response of each mode m >= 1 (zero for the net current).
The matrix is symmetric: use mutual inductances or current-controlled
voltage sources of gain s times the matrix.

- Nonmagnetic wires have P = 0, and modes of one wire stay uncoupled.
- Magnetic wires need P. Without it the admittance matrix of four wires with
  mu_r = 10 at frequency 1 had a relative Frobenius error of 22 %, and more
  modes did not help.
- The response is independent of r0 when the net currents sum to zero. The
  stored energy was positive for such currents in the tested bundles. Without
  a return conductor L can have a negative eigenvalue.
- Closer wires need more modes. A larger omega mu0 mu_r sigma a^2 needs more
  stages.
- Linear uniform material and long parallel wires only.

Source of the ladder and controlled-source scheme: Nakaya and Sugahara,
IEEJ SA-20-050 / RM-20-074 (2020). Its printed equations (28)-(33) and
(37)-(39) contain errors. Do not copy them; the README lists the corrections.
See docs/33_round_wire_bundle.ipynb and research/cln_wire_bundle/README.md.
"""

_TOPICS = {
    "overview": OVERVIEW,
    "multiport_theory": MULTIPORT_THEORY,
    "multiport_code": MULTIPORT_CODE,
    "multi_expansion_theory": MULTI_EXPANSION_THEORY,
    "multi_expansion_code": MULTI_EXPANSION_CODE,
    "periodic_tiled": PERIODIC_TILED,
    "three_d": THREE_D_EXTENSION,
    "euclid_tiles": EUCLID_TILES,
    "multiport_y_vccs": MULTIPORT_Y_VCCS,
    "lab_lessons": LAB_LESSONS,
    "wire_bundle": WIRE_BUNDLE,
    "citations": CITATIONS,
    "all": "",
}
_TOPICS["all"] = "\n\n".join(v for k, v in _TOPICS.items() if k != "all")


def get_cln_multiport_documentation(topic: str = "all") -> str:
    """Dispatch by topic.

    Topics:
      "all"
      "overview"               - Big picture: four extensions and
                                 why they exist
      "multiport_theory"       - N-port Y_ij matrix,
                                 voltage-controlled CS form vs
                                 matrix-form Kameari
      "multiport_code"         - multi-turn recursion pseudocode,
                                 SPICE export, impedance
                                 reconstruction
      "multi_expansion_theory" - K = C^T nu C + s_0 sigma,
                                 single vs multi expansion, A/T/3D
                                 variants
      "multi_expansion_code"   - shifted weak form, impedance
                                 reconstruction with
                                 s/(s-s_0) correction
      "periodic_tiled"         - tile-graphical
                                 representation + Biot-Savart unit-
                                 cell homogenization
      "three_d"                - A-phi saddle-point 3D CLN
      "euclid_tiles"           - EMT2017-65: Euclid / continued fraction / tile picture,
                                 Cauer vs Foster convergence
      "multiport_y_vccs"       - EMT2017-65: Y-parameter multiport CLN with VCCS coupling
      "wire_bundle"            - parallel round wires: mode ladders
                                 coupled by inductances
      "lab_lessons"            - 10 hard-won pitfalls (orthogonality,
                                 normalization, K-complex, etc.)
      "citations"              - BibTeX-ish reference list
    """
    t = topic.lower().strip()
    if t in _TOPICS:
        return _TOPICS[t]
    raise ValueError("Unknown topic '" + topic + "'. Available: "
            + ", ".join(sorted(_TOPICS.keys())))
