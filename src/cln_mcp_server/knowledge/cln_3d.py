"""3D Cauer Ladder Network (CLN) knowledge base.

Captures Tanimoto-Kameari iterative CLN methods for 3D eddy current
analysis on NGSolve: A-T, T-Omega and A-Phi formulations, a 2D
reference, gauge/penalty variants, and solver variants.

Each formulation produces a Cauer-II ladder {R_n, L_n} via Kameari's
iterative orthogonalization on impressed J source.
"""

CLN_3D_OVERVIEW = """
# 3D Cauer Ladder Network (CLN) — Tanimoto-Kameari Methods

## Mathematical Foundation

The Cauer Ladder Network reduces a 3D eddy current problem to a series
of (R_n, L_n) circuit elements via iterative orthogonalization in the
resistive inner product on the conductor (⟨a, b⟩ = ∫ a · b dx, unweighted):

  R_n = 1 / ⟨J_n, J_n/σ⟩_cond
  L_n = R_n × ⟨J_n, A_pot_n⟩_cond     (accumulated potential)
  J_{n+1} = J_n - σ·P(A_pot_n) / L_n  (Schmidt orthogonalization)

P removes the gradient part, so that div J_{n+1} = 0 and J·n = 0 on the
insulated surface (see the iterative algorithm below).

The ladder gives the driving-point admittance Y(s) = Σ g_k²/(1+sτ_k), with
Y(0) = 1/R_0. The magnetic-moment response to an applied field is another
function: it is proportional to -s·Σ g_k²/(1+sτ_k) and is zero at DC. Foster
modes τ_k correspond to physical eddy current decay times.

## Three Equivalent Formulations (equal in physics, differ in FE space)

### (1) A-T Formulation — Most Common
Two HCurl spaces:
  fesA = HCurl(mesh, order, nograds=True, dirichlet="<conductor BCs>")
  fesT = HCurl(mesh, order, nograds=True)         # auxiliary T field

Curl-curl in conductor with boundary E source:
  a(T,W) = ∫_cond (1/σ) curl T · curl W dx
  f(W) = ∫_∂cond (E_s × n) · W ds                 # = -∫ (E_s × W) · n ds
  J = curl T          # current via curl of auxiliary

Then iterate Kameari on (R_n, L_n) using J and A:
  a(A,N) = ∫ (1/μ) curl A · curl N dx
  f(N) = ∫ J · N dx in conductor                  # R_n multiplies A_n afterwards

### (2) T-Ω Formulation
Hybrid HCurl × H1(conductor-only):
  fesT = HCurl(mesh, order, nograds=True)
  fesΩ = H1(mesh, order, definedon=mesh.Materials("conductor"))

Scalar potential Ω confines current source to conductor; coupled
solve for (T, Ω) with Lagrange multiplier or coupled bilinear form.

Distinctive feature: Ω is conductor-only, reducing global DoF.  The
conductor-only T-Omega CLN with an expansion point is implemented in
this repository as cln.TOmegaCLN (src/cln/t_omega.py).

### (3) A-Φ Formulation
HCurl + H1 with Φ in conductor:
  fesA = HCurl(mesh, order, dirichlet=...)
  fesΦ = H1(mesh, order, definedon="conductor",
            dirichlet="in|out")

Body current J = σ∇Φ (implicitly through weak form).  A higher-order
variant (order=3) uses the mixed space `V = HCurl × H1`.

## Iterative Algorithm (Common to All Formulations)

```python
# Initial impressed J_0 from boundary E or applied A_ext
J = sigma * project(A_ext)    # or: J from boundary integral
# project(A) = A - grad(psi) with <sigma (A - grad psi), grad psi'> = 0 in the
# conductor and psi = 0 on the terminals: J stays divergence-free and has no
# normal component on the insulated surface.
Apot = 0
for n in range(N_STAGES):
    # Solve curl-curl A_n = J_n with chosen formulation
    solve(a, f_with_J_source, gfA_n)
    # R_n = 1 / <J, J/sigma>
    R_n = 1 / Integrate(J*J/sigma * dx, mesh)
    Apot += R_n * gfA_n
    # L_n = R_n × <J, Apot>
    L_n = R_n * Integrate(J * Apot * dx("conductor"), mesh)
    # Schmidt-orthogonalize J for next stage
    J = J - sigma * project(Apot) / L_n
```

## Validation Cases (Cylinder, r×h)

For a cylindrical conductor with TM modes, analytical formulas exist:
  R_theory[n] = (2n+1) / (π·r²·σ·h)
  L_theory[n] = μ_0 / (8·(n+1)·π·h)

(Continued fraction of the Bessel-function impedance, with a unit axial E of
1 V/m and integrals over the volume π·r²·h. Multiply R and L by h for values
per unit length, and by h² for the terminal values of a bar of length h.)

## Constraint/Gauge Variants

### A-Penalty
Add small penalty term to stabilize near-singular curl-curl:
  a_penalty(A, N) = (1/μ) curl A · curl N + ε/μ A · N    # ε ~ 1e-6
Avoids explicit gauge correction; loses ∇·A=0 exactly but in practice
gives same Cauer ladder values within tolerance.

### A-Gauge (Coulomb explicit)
Two-step:
  1. Solve A via HCurl(nograds=True): gives A with arbitrary gradient
  2. Project to Coulomb gauge: solve H1 problem ∇²φ = ∇·A, then A := A - ∇φ
Makes A orthogonal to the discrete gradients to solver precision. This is
a weak divergence condition: it does not guarantee a zero pointwise
divergence, and it does not replace the σ-weighted projection of J. Adds one H1 solve per stage.

## Solver Variants

| Solver | Distinctive |
|---|---|
| Direct sparse | Reference baseline |
| NGSolve CG + local preconditioner | Standard Krylov |

Recommendation: A with compact AMS and compact AMG with an inline gauge correction.

## Common Boilerplate

```python
from math import pi
from netgen.occ import Cylinder, Z, OCCGeometry, Pnt
from ngsolve import (Mesh, HCurl, H1, BilinearForm, LinearForm,
                     GridFunction, CoefficientFunction, curl, dx, ds,
                     Integrate, TaskManager, Cross, specialcf)
import scipy.sparse as sp

# Geometry
cyl = Cylinder((0,0,0), Z, r=0.01, h=0.01)
cyl.faces.name = "conductorBND"      # name all faces first, then the ends
cyl.faces.Max(Z).name = "out"
cyl.faces.Min(Z).name = "in"
cyl.mat("sig")
cyl.maxh = 0.001
mesh = Mesh(OCCGeometry(cyl).GenerateMesh(maxh=0.001)).Curve(3)

sigma = 1e6   # or 5.8e7 for Cu
mu = 4*pi*1e-7

# Per-stage solve (A-T form)
fesA = HCurl(mesh, order=1, nograds=True, dirichlet="in|out|conductorBND")
fesT = HCurl(mesh, order=1, nograds=True)
A, N = fesA.TnT()
T, W = fesT.TnT()

Es = (0, 0, 1)  # impressed E along z
n = specialcf.normal(mesh.dim)
a_T = BilinearForm(fesT)
a_T += 1/sigma * curl(T) * curl(W) * dx
f_T = LinearForm(fesT)
f_T += -Cross(Es, W.Trace()) * n * ds("conductorBND")
```
"""


CLN_3D_NOTEBOOK_INDEX = """
## Example scripts shipped with this package (cln_notebook tool; by N. Tanimoto)

- AT          : A-T formulation, primary 3D Kameari (10-stage)
- T_Omega     : T-Ω with H1 confined to conductor
- APhi        : A-Φ with HCurl + H1(conductor)
- 2D          : 2D scalar reference for validation
- production  : A with compact AMS and compact AMG with inline gauge correction

Variants worth reproducing when testing a new implementation:
penalty stabilization (single stage), explicit Coulomb gauge (4 stages),
gauge-fix diagnostics, nograds=True without penalty, penalty 1e-6,
solver comparisons, order / stage / type-1 sweeps, a
TEAM-28-size mesh, a mixed HCurl×H1 order-3 A-Φ, and the T-from-A
(curl T = A) reconstruction check.

## CLN + Kelvin transformation

Kelvin transformation in NGSolve is an accurate open-boundary technique
when properly formulated (accuracy independent of the Kelvin radius
with adaptive refinement).

**Canonical reductions**:

| Method      | Inner          | Outer (Kelvin)          | Use case         |
|-------------|----------------|-------------------------|------------------|
| Omega-Omega_r | H=-grad(Omega_t) | H=-grad(Omega_r)+H_s | Linear magnetic |
| A-Omega_r   | B=curl(A_t)    | H=-grad(Omega_r)+H_s    | Recommended      |
| A-A_r       | B=curl(A_t)    | B=curl(A_r+A_s)         | Vector source    |
| A-phi-A_r   | A,phi in cond  | A_r in Kelvin           | Eddy (TEAM7)     |

**Source injection**: the source field enters via a BOUNDARY INTEGRAL at
the inner-Kelvin interface (dOmega), NOT via a (nu - nu_0) bulk volume
term.  The bulk form is a common pitfall.

**Implication for CLN + Kelvin**:
- A-T or A-Phi: use A-Omega_r boundary-integral coupling, NOT bulk
- T-Omega: structurally cleanest (T in conductor only, Omega_r outside;
  no A_s pullback required in the conductor region). RECOMMENDED.
- A-phi-A_r: appropriate for eddy current with applied A_s from coil

**Recommended path** for applied uniform B + CLN:
- Omega-Omega_r or A-Omega_r with boundary-integral source
- H_s enters at dOmega interface: f += -omega * (B_s.n) * ds("kelvin_int")

**Recommended path** for PEEC coil source + CLN:
- A-formulation with A-A_r (decaying coil field, no singularity issue)
- Direct boundary form, NOT (nu - nu_0) bulk
"""


CLN_3D_KEY_FORMULAS = """
## Key Formulas Quick Reference

### Ladder admittance (from Kameari iteration)
After N stages, the admittance Y(s) = Σ g_k²/(1+sτ_k) is reconstructed
from {R_n, L_n}. Resistors are in series and inductors are shunts:
  Y(s) = 1/(R_0 + 1/(1/(s·L_0) + 1/(R_1 + 1/(1/(s·L_1) + ...))))

### Foster Pole Identification
The Foster time constants are -1/s at the poles of Y(s), the zeros of Z(s).
Find them from the whole ladder. All stages share every pole, so a ratio
L_n/R_n of one Cauer stage is not a Foster time constant.
Example: R = (2, 3), L = (0.5, 0.2) has the slowest time constant 0.446,
while the largest stage ratio is 0.25.
For closed PEC cuboid 5×2×1 the analytical value is
  TE_z(1,1,0) τ = μ_0·σ·a²·b² / (π²·(a²+b²)) = 25.46 μs

### Schmidt Orthogonality Drift Diagnostic
  drift_n = max_{m<n} |⟨J_n, J_m/σ⟩_cond| / ⟨J_n, J_n/σ⟩_cond

For 3D HCurl order=3 with bonus_intorder=8 (closed PEC):
  N ≤ 11: drift ≤ 1e-12 (machine precision)
  N = 12: drift = 3e-12 (exponential growth onset, ~×6/stage)
  N = 25: drift = 5.5% (1% breakdown threshold)
  N ≥ 26: corrupted regime

### CRITICAL LINT: NGSolve GridFunction is mutable — snapshot before
### embedding in CoefficientFunction expressions across iteration stages

In the Kameari accumulation iteration (and any 3D CLN iterative scheme),
the accumulator `Apot_acc` is a GridFunction whose `.vec.data` is updated
each stage. If you build a CoefficientFunction that *references*
Apot_acc (e.g., `A_acc_proj_cf = Apot_acc - grad(gf_phi_acc)`), then store
that CF inside `J_n_cf` (`J_n_cf = J_n_cf - sigma_cf * A_acc_proj_cf / L_n`),
the CF holds a *reference* — not a copy — to Apot_acc. When Apot_acc is
updated next stage, every previous J_n_cf silently re-evaluates with the
new (wrong) accumulator value.

Symptom: stage 0 matches the analytical Cauer-I to 0.027 %,
but stage 1 returns the wrong sign (e.g. τ_1 = −796 μs
when the analytical Stoll χ-Foster gives +154.6 μs), then stages 2+
diverge. H-H projection of A_acc, ORDER_PHI matching, ORDER bumps,
Schmidt orthogonalization — all fail to fix the symptom because they
all keep the mutable-Apot_acc reference alive across stages.

Fix (checked on a Cu sphere a=10mm, B0=1T): snapshot Apot_acc
into a fresh GridFunction *each stage* and reference the snapshot in
the CF expression:

    Apot_acc.vec.data += R_n * gfAphi.vec
    snap_acc = GridFunction(fesA, name=f"snap_acc_{nStage}")
    snap_acc.vec.data = Apot_acc.vec       # explicit copy
    snap_phi = GridFunction(fesPhi, name=f"snap_phi_{nStage}")   # space of gf_phi_acc
    snap_phi.vec.data = gf_phi_acc.vec     # the scalar changes each stage too
    A_acc_proj_cf = snap_acc - grad(snap_phi)     # frozen refs
    J_n_cf = J_n_cf - sigma_cf * A_acc_proj_cf / L_n

After this fix the sphere 3D Kameari + Kelvin gives stage 0/1/2/3 with
−0.03 / −0.09 / −1.0 / −4.1 % gap vs the analytical Stoll Cauer-I ladder
(vs a 7-stage axisym H1 run reaching machine precision).  The FP64
precision wall remains (~k = 4 onwards).

### bonus_intorder Critical Setting
For order ≥ 3 HCurl with quadratic A_ext source, default integration
order is too low. Use `bonus_intorder=8` in all `dx()` calls to keep
Schmidt drift at machine precision through 11+ stages.

### IMPORTANT: Hiruma 3-term Lanczos vs Kameari accumulation —
### they extract DIFFERENT Cauer-I sequences

Hiruma & Igarashi (IEEE TMag 56(3) 2020) and the Kameari accumulation
BOTH produce Cauer-I ladders {R_n, L_n, τ_n} from the same FE matrices
(K, M, b), but they expand DIFFERENT generating functions, so the
resulting τ_n sequences are MATHEMATICALLY DIFFERENT (typically 5–12%
offset in low stages):

- Hiruma 3-term Lanczos: Cauer-I of f_H(s) = bᵀ·(K + sM)⁻¹·b
  (Krylov-Padé impedance representation, Lanczos-style three-term
   recurrence on (K, M))
- Kameari accumulation: Cauer-I of f_K(s) = uᵀ·M·(I + s·K⁻¹M)⁻¹·u,
  with u = M⁻¹·b   (susceptibility-like representation).
  The two obey f_K(s) = uᵀMu - s·f_H(s).

Sphere (Cu a=10 mm, B₀=1 T uniform) comparison vs the analytical Stoll
Bessel Cauer-I (240-digit Hankel-Padé):

  k │ Stoll χ-Foster Cauer-I │ Hiruma 3-term  │ gap
 ───┼───────────────────────┼────────────────┼────────
  0 │      694.142 μs        │   728.85       │ +5.0%
  1 │      154.604 μs        │   171.51       │ +10.9%
  2 │       64.075 μs        │    71.68       │ +11.9%

  k │ Stoll Cauer-I │ Kameari accumulation NGSolve │ gap
 ───┼──────────────┼──────────────────────────────┼────────
  0 │  694.142 μs   │           694.142            │  0.000%
  1 │  154.604 μs   │           154.604            │  0.000%
  2 │   64.075 μs   │            64.075            │ −0.000%
  4 │   21.400 μs   │            21.398            │ −0.014%

Conclusion: Kameari accumulation converges to the analytical Cauer-I
(susceptibility). Hiruma 3-term = a different Cauer-I convention
(Krylov-Padé impedance) which is not directly comparable to
Stoll/χ-Foster spectra. To convert Hiruma matrices to the
Kameari/Stoll Cauer-I, use:
  α_n = uᵀ M (K⁻¹M)ⁿ u   with u = M⁻¹·b
then Hankel-Padé continued-fraction extract.

FP64 NGSolve: both methods reach k=6 reliably (precision wall at
k=7). For higher stages, use mpmath ≥60 digits offline.

### CRITICAL: BEM-Foster CLN extracted from g_k² τ_k moments is the
### Hiruma convention, NOT the Kameari convention

When extracting Cauer-I from a BEM-Foster spectrum (eigenmodes v_k of the
boundary integral operator with eigenvalues τ_k), the moment definition
chooses the convention. Two distinct conventions appear in the literature:

  (Hiruma / Krylov-Padé impedance):
    α_n^Hiruma = (-1)^n Σ_k g_k^2 · τ_k^(n+1)
    where g_k = Re(v_k · a_ext) is the Foster amplitude
    matches Hiruma 3-term Lanczos on (K, M, b)

  (Kameari / χ-Foster susceptibility):
    α_n^Kameari = (-1)^n Σ_k a_k · τ_k^(n+1)
    where a_k is the χ-susceptibility amplitude (sums to 1; for sphere
    a_n = 6/(n²π²)). The two amplitudes differ: g_k² = const · a_k · τ_k
    matches Kameari accumulation iteration

Example: cylinder R=10mm t=2mm Cu disk
  cylinder BEM-Foster (Hiruma conv, axisym moments + Hankel-Padé):
    τ_pair = [219.32, 78.65, 40.04, 23.74, 17.07, 14.73] μs
  cylinder NGSolve axisym Kameari accumulation:
    τ_pair = [208.4, 67.5, 32.6, 20.4, 15.7, 11.3] μs
  cylinder NGSolve 3D Kameari + snapshot fix:
    τ_pair = [208.3, 67.3, 31.8, 19.8, 15.8, 12.9] μs

Cylinder axisym Kameari and 3D Kameari agree to 0.05-3 % for the first five
pairs and differ by 14 % at the sixth. BEM-Hiruma differs from axisym
Kameari by 5-30 %. The convention alone, on the same 50-mode BEM spectrum,
changes the rungs by +4.9, +14.7, +17.3, +5.9, -7.8 and -4.4 % (Hiruma
against Kameari, see the conversion below). No h- or p-refinement closes
that part.

**Sphere is special**: Stoll Bessel χ(s) = -1 + Σ(6/(n²π²))/(1+sτ_n) is
a χ-susceptibility (Kameari) representation, so the Hankel-Padé extract
from the moments Σ a_n·τ_n^(m+1) IS the Kameari Cauer-I. With a_n in place
of g_n² and the power m the first rung would be 485.9 μs, not 694.1 μs. This is
why sphere Kameari NGSolve matches Stoll (0.000 % at k = 0 to 2, -0.014 % at
k = 4) — same convention.

**Lesson**: when validating a 3D Kameari implementation against an
"axisym BEM Cauer reference", first verify the BEM extraction convention.
If the BEM script uses g_k² · τ_k moments, expect a structural offset (5 % at
the first pair of the disk above, other sizes and signs later). To get an apples-to-apples Kameari ground
truth, run Kameari accumulation on the axisym mesh.

### POLICY (CRITICAL): always compare in Cauer-rung convention
### never mix Foster-pole values with Cauer-rung values

When comparing CLN-related τ values across methods, always extract
Cauer-I rungs τ_pair[k] = L_{2k+1} / R_{2k} via Hankel-Padé and compare
those. NEVER substitute "Foster pole" τ_n (= leading eigenvalue of the
diffusion operator, = -1/pole whatever its weight, or
= leading time-constant of a time-domain exponential fit) in place
of the Cauer rung. They are different physical quantities.

  Foster pole τ_n:    individual eddy-current eigenmode time constant
  Cauer rung τ_pair[k]: ladder-stage time constant in {R_n, L_n} synthesis

They differ systematically:
  Sphere    : Foster τ_1 = 738 μs ≠ Cauer rung τ_pair[0] = 694 μs (-6%)
  Cylinder  : Foster τ_1 = 224 μs ≠ Cauer rung τ_pair[0] = 209 μs (-7%)
  Cuboid    : leading Foster pole ~10.9 μs ≠ Cauer rung ~10 μs
              (two separate runs; no common reference)

Forbidden:
  - Comparing a volume-integral solver's "leading τ" (a Foster pole)
    directly with a Cauer rung
  - Comparing a time-domain leading exponential decay τ directly with
    a Cauer rung (the exponential is a Foster pole)
  - Comparing BEM-Foster spectrum eigenvalues τ_k directly with a Cauer
    rung (use kameari_cauer_from_bem() below to extract Cauer-I first)

Required:
  - Pass every method's spectrum through Hankel-Padé to get Cauer rungs
  - Use the BEM-to-Kameari converter (kameari_cauer_from_bem below)
    to convert Foster amplitudes {τ_k, g_k²} into Cauer
    rungs in the Kameari (susceptibility) convention
  - When reporting "the leading τ", state explicitly whether it is the
    Foster pole τ_1 or the Cauer rung τ_pair[0]

Failure mode: a cuboid 5×2×1 NGSolve 3D Kameari run with the snapshot
fix gave τ_pair[0] = 9.95 μs (Cauer rung); comparing it with
Foster-pole references (~10.9-11.5 μs) gives a gap of -9 to -13 % that says
nothing about the solver.  There is no universal Foster→Cauer factor:
compute the rung from the reference spectrum of the same shape.

### CONVERSION: derive Kameari Cauer-I from BEM-Foster {τ_k, g_k}

The BEM Foster spectrum (eigenvalues τ_k and amplitudes g_k = Re(v_k·a_ext))
is the *same physical data* — just two different Cauer extractions:

  **Hiruma ladder** (Krylov-Padé impedance):
    α_n^Hiruma = (-1)^n · Σ_k g_k² · τ_k^(n+1)
    f(s) = Σ_k g_k² · τ_k / (1 + s · τ_k)
    Hankel-Padé(α_n^Hiruma) → R, L pairs in impedance convention

  **Kameari ladder** (χ-Foster susceptibility, what NGSolve Kameari
  accumulation computes from FE matrices):
    α_n^Kameari = (-1)^n · Σ_k g_k² · τ_k^n          (POWER LOWERED BY 1)
    g(s) = Σ_k g_k² / (1 + s · τ_k)
    Hankel-Padé(α_n^Kameari) → R, L pairs in susceptibility convention

The two satisfy g(s) = -s · f(s) + Σ_k g_k² — different generating
functions, different Cauer ladders.

Example: cylinder R=10mm t=2mm Cu disk (50 BEM modes,
mpmath 60 digit Hankel-Padé):

  BEM Hiruma  : τ_pair = [219.32, 78.65, 40.04, 23.74, 17.07, 14.73] μs
  BEM Kameari : τ_pair = [209.14, 68.59, 34.14, 22.41, 18.52, 15.41] μs
  NGSolve axisym Kameari accumulation: [208.4, 67.5, 32.6, 20.4, 15.7, 11.3]
  NGSolve 3D Kameari + snapshot     : [208.3, 67.3, 31.8, 19.8, 15.8, 12.9]

BEM Kameari matches NGSolve axisym Kameari to 0.4 % at the first pair. The
gap grows to 1.6, 4.7, 9.9, 18 and 36 % at the next five. Its cause was not
separated: no study of the BEM mode count is recorded here.
Any BEM-Foster benchmark for a Kameari iteration code MUST drop the
τ_k power by 1.

### REFERENCE IMPLEMENTATION: BEM-Foster spectrum → Kameari Cauer-I

```python
import mpmath as mp

def hankel_pade_cauer(alphas, max_stages):
    '''Continued-fraction inversion: Cauer-I rungs from Taylor moments.
    Returns p-coefficients [p_0, p_1, ...] where R_2k=p_2k, 1/L_2k+1=p_2k+1.
    '''
    c = [mp.mpf(a) for a in alphas]
    p_list = []
    for _ in range(max_stages):
        if len(c) < 2 or abs(c[0]) < mp.mpf(10) ** (-mp.mp.dps + 10):
            break
        n = len(c)
        e = [mp.mpf(0)] * n
        e[0] = 1 / c[0]
        for k in range(1, n):
            e[k] = -sum(c[j + 1] * e[k - j - 1]
                        for j in range(k) if k - j - 1 >= 0) / c[0]
        p_list.append(e[0])
        c = e[1:]
    return p_list

def kameari_cauer_from_bem(g_squared_list, tau_list_seconds, max_pairs=12, dps=60):
    '''Extract Kameari Cauer-I from BEM-Foster spectrum {τ_k, g_k²}.
    Power of τ in moment formula is n (NOT n+1) - that's the conversion.
    The given numbers are taken as exact. Errors in them are amplified, more so
    for close time constants: for weights 1, 1 at 1-d and 1+d the second
    resistance is 1/(2 d^2). Vary the input within its error to see the effect.
    '''
    if len(g_squared_list) != len(tau_list_seconds):
        raise ValueError('need one weight per time constant')
    if not isinstance(max_pairs, int) or max_pairs < 1:
        raise ValueError('max_pairs must be a positive integer')

    def rungs(digits):
        with mp.workdps(digits):
            weights = {}
            for X, t in zip(g_squared_list, tau_list_seconds):
                X, t = mp.mpf(X), mp.mpf(t)      # before any power or sum
                if not (0 <= X < mp.inf and 0 < t < mp.inf):
                    raise ValueError('need finite g_k^2 >= 0 and tau_k > 0')
                if X:
                    weights[t] = weights.get(t, 0) + X
            if not weights:
                raise ValueError('empty spectrum')
            pairs = min(max_pairs, len(weights))     # M poles give M pairs
            g0, t0 = mp.fsum(weights.values()), max(weights)
            alphas = [(-1) ** n * mp.fsum(X / g0 * (t / t0) ** n for t, X in weights.items())
                      for n in range(2 * pairs + 2)]
            p = hankel_pade_cauer(alphas, 2 * pairs)
            if len(p) < 2 * pairs or min(p) <= 0:
                raise ArithmeticError('not enough digits: increase dps')
            return [(p[2*k] / g0, t0 / g0 / p[2*k + 1]) for k in range(pairs)]

    result, check = rungs(dps), rungs(dps + 30)
    with mp.workdps(dps + 30):
        for a, b in zip(result, check, strict=True):
            if any(abs(x / y - 1) > mp.mpf('1e-12') for x, y in zip(a, b, strict=True)):
                raise ArithmeticError('not enough digits: increase dps')
        rows = [{'k': k, 'R_2k': float(R), 'L_2k+1': float(L),
                 'tau_pair_us': float(L / R * 1000000)} for k, (R, L) in enumerate(check)]
    for row in rows:
        if not all(0 < row[key] < float('inf') for key in ('R_2k', 'L_2k+1', 'tau_pair_us')):
            raise OverflowError('result outside the float range: rescale the input')
    return rows

# Hiruma extraction (for reference):
# multiply each weight X by its τ_k before the call.
```

Results (Cu, B0 = 1 T uniform):
  Sphere R=10mm (Stoll spectrum, both Hiruma and Kameari work; NGSolve
    Kameari differs by 0.000% at k = 0 to 2 and by -0.014% at k = 4):
      Hiruma  τ_pair = [728.85, 171.51, 71.68, 38.41, 23.68, 15.96] μs
      Kameari τ_pair = [694.14, 154.60, 64.08, 34.47, 21.40, 14.54] μs
  Cylinder R=10mm t=2mm (50 BEM modes; first Kameari pair matches NGSolve to 0.4%):
      Hiruma  τ_pair = [219.32, 78.65, 40.04, 23.74, 17.07, 14.73] μs
      Kameari τ_pair = [209.14, 68.59, 34.14, 22.41, 18.52, 15.41] μs

POLICY: For new CLN extraction code, prefer Kameari accumulation.
Hiruma 3-term Lanczos may be retained for verification but is NOT the
canonical Cauer-I extractor (its sequence diverges from the physical
χ-Foster representation).
References:
  S. Hiruma, H. Igarashi, IEEE Trans. Magn. 56(3), 2020.
  R. L. Stoll, The Analysis of Eddy Currents, Clarendon Press, Oxford,
  1974 (Bessel series for the sphere).
"""


def get_cln_3d_notebook(name: str = "list") -> str:
    """Retrieve raw Python code of a shipped 3D CLN example script.

    Args:
        name: One of:
            "list"       - list available scripts
            "AT"         - CLN_AT.py (A-T formulation, primary)
            "T_Omega"    - CLN_T_Omega.py (T-Ω formulation)
            "APhi"       - CLN_APhi.py (A-Φ formulation)
            "2D"         - CLN_2D.py (2D scalar reference)
            "production" - A_ams_production.py (A with compact AMS and compact AMG)

    Returns:
        Python script content (or list of available scripts).
    """
    from .cln_notebooks import get_notebook, list_notebooks
    if name == "list":
        return list_notebooks()
    return get_notebook(name)


def get_cln_3d_documentation(topic: str = "all") -> str:
    """Return comprehensive 3D CLN (Cauer Ladder Network) documentation.

    Covers Tanimoto-Kameari iterative methods for eddy current analysis:
    A-T, T-Ω, A-Φ formulations with constraint variants (penalty, gauge)
    and solver variants (A with compact AMS and compact AMG).

    Returns:
        Multi-section markdown string suitable for LLM agent consumption.
    """
    sections = {"overview": CLN_3D_OVERVIEW, "formulas": CLN_3D_KEY_FORMULAS,
                "notebooks": CLN_3D_NOTEBOOK_INDEX}
    if topic in sections:
        return sections[topic]
    if topic != "all":
        return get_cln_3d_notebook(topic)
    return (
        CLN_3D_OVERVIEW
        + "\n\n"
        + CLN_3D_NOTEBOOK_INDEX
        + "\n\n"
        + CLN_3D_KEY_FORMULAS
    )
