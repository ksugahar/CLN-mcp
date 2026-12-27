"""Cited input-port and energy guidance; static data, no solver execution."""
import json


_REFERENCES = {
    "field_recursion": "https://doi.org/10.1109/TMAG.2017.2743224",
    "unit_cell_B_input": "https://doi.org/10.1109/TMAG.2024.3486683",
    "Bessel_definition": "https://dlmf.nist.gov/10.25.E2",
}

_PORTS = {
    "schema": "cln.knowledge.input-ports.v1",
    "conditions": ["same conjugate scalar port", "same normalization and admissible spaces",
                   "unshifted energy recurrence", "nonzero corresponding mode norms"],
    "matches": [{"quantity": kind, "B_index": index, "H_index": index + 2}
                for kind, index in [("L", -1), ("R", 0), ("L", 1), ("R", 2), ("L", 3), ("R", 4)]],
    "terminal_relation": "Y_B(s) * Z_H(s) = 1 for the matched scalar conjugate port",
    "B_response": "Y_B = c/s + Y_response; c = a_star^T K a_star; L_excitation = 1/c",
    "E_input": "Definition: Y_response=Y_B-c/s is the matched E-type response admittance; this defines a response term, not an independently solved E-input port or a claim about arbitrary E excitations.",
    "mismatched_ports": "Only different ports invalidate this index-shift comparison. A boundary condition's Dirichlet/Neumann label alone does not identify the port.",
    "toy": {"K": [[4, 1, 1], [1, 3, 1], [1, 1, 2]], "N_diagonal": [1, 2, 3],
            "boundary_index": 0, "unit_boundary_value": 1,
            "matched_L": "5/17", "matched_R": "25/39", "different_port_free_load": [1, 1],
            "different_port_L": "3/5"},
    "references": _REFERENCES,
}

_WIRE = {
    "schema": "cln.knowledge.wire-correspondence.v1",
    "conditions": "homogeneous round wire, regular axis, conductor interior, zero shift; per unit length",
    "scales": {"R_dc": "1/(pi*sigma*a^2)", "L_dc": "mu/(8*pi)", "z": "s*mu*sigma*a^2"},
    "R_even_over_Rdc": [1, 3, 5, 7, 9],
    "L_odd_over_Ldc": ["1", "1/2", "1/3", "1/4"],
    "exact_transfer": "Z/R_dc = sqrt(z)*I0(sqrt(z))/(2*I1(sqrt(z)))",
    "check": "The nine-element unshifted truncation has Bessel-series contact through z^8; this is local series contact, not all-frequency accuracy.",
    "field_maps": "Physical equations: (r*H_theta)'/r=J_z, E_z'=s*B_theta. A/H and T/E mode maps must retain impressed/history terms and the same traces.",
    "axis": "H_theta=(1/r)*integral_0^r(t*J_z(t) dt). Its surface value follows from total current; the homogeneous freedom is C/r, not an additive constant.",
    "limits": "Does not establish general 3D A-phi/T-Omega/A-T equivalence, shifted passivity, or continuum FE convergence.",
    "references": _REFERENCES,
}

_WIRE["polynomial_family"] = {
    "name": "radial Zernike polynomials, normalized by R_n^m(1)=1",
    "electric": "E_(2k)(rho)=R_(2k)^0(rho)=P_k(2*rho^2-1)",
    "magnetic": "H_(2k+1)(rho)=R_(2k+1)^1(rho)/(2*pi*a)",
    "Jacobi_form": "R_(m+2k)^m(rho)=rho^m*P_k^(0,m)(2*rho^2-1)",
    "norm": "integral_0^1 rho*R_n^m(rho)*R_j^m(rho) drho=delta_nj/(2*(n+1)) for fixed m and admissible indices",
    "elements": "Disk energy measure gives R_(2k)=(2*k+1)*R_dc and L_(2k+1)=L_dc/(k+1)",
    "vector_symmetry": "m=1 labels the radial polynomial of H_theta. Axisymmetric H_theta*e_theta has sin/cos angular factors in Cartesian components; this is not a nonaxisymmetric scalar H_theta excitation.",
    "reference": "https://reference.wolfram.com/language/ref/ZernikeR.html",
    "execution_status": "identification from definitions and energy norms; new Mathematica built-in correspondence check pending",
}

_SLAB = {
    "schema": "cln.knowledge.symmetric-slab.v1",
    "conditions": "homogeneous slab -a<x<a; identical surface electric drive; even E, odd H; zero shift; no edge/end effects",
    "port": {"current": "K=integral_-a^a sigma*E_z dx=2*H_y(a) [A/m]",
             "transfer": "Z_sheet=E_z(a)/K [ohm]",
             "terminal_scaling": "Z_terminal=(length/width)*Z_sheet, neglecting edges and ends"},
    "scales": {"R_dc": "1/(2*a*sigma) [ohm]", "L_dc": "mu*a/6 [henry]", "z": "s*mu*sigma*a^2"},
    "exact_transfer": "Z_sheet/R_dc=sqrt(z)*coth(sqrt(z)); removable limit at z=0 is 1",
    "fields": {"kappa": "sqrt(s*mu*sigma)",
               "E_z": "E_surface*cosh(kappa*x)/cosh(kappa*a)",
               "H_y": "E_surface*sigma*sinh(kappa*x)/(kappa*cosh(kappa*a))"},
    "R_even_over_Rdc": [1, 5, 9, 13, 17],
    "L_odd_over_Ldc": ["1", "3/7", "3/11", "1/5"],
    "mode_normalization": "a=mu=sigma=1; E_(2k)=P_(2k)(x), H_(2k+1)=P_(2k+1)(x)/2; full thickness integral dx",
    "energy_argument": "integral_-1^1 P_n(x)^2 dx=2/(2*n+1), hence R_(2k)=(4*k+1)/2 and L_(2k+1)=1/(2*(4*k+3))",
    "potential_maps": "H=-A' with A(1)=A(-1)=0; T'=E with odd T; retain history terms when forming total H",
    "verification_status": "Mathematica finite eight-stage Legendre conversion and J/A/H reconstruction executed; independent high-precision numerical comparison; see docs/slab_cauer_transform.md",
    "finite_conversion": {
        "parent_stages": 8,
        "normalization": "half-thickness Legendre model x=z/a, tau=mu*sigma*a^2, omega_tau=omega*tau; impedances are Z/R_dc with R_dc=1/(2*a*sigma) and unit sheet current, so circuit elements are R_k=4*k+1 and L_k=1/(4*k+3), matching R_even_over_Rdc and twice the a=mu=sigma=1 energy_argument values",
        "full_order":"exact rational impedance equality; full reconstructed fields agree",
        "three_stage_impedance_1_percent_omega_tau": {
            "low_frequency": [0.0001, 35.51257356054595],
            "high_frequency": [571.1014893390537, 1353.9024787551991],
        },
        "scan": "1801 log points, omega*tau in [1e-4,1e5]; detected crossings refined by bisection",
        "scan_lower_limit": "a band edge of 0.0001 is the scan's lower limit, not a 1 percent crossing; the band may extend lower",
        "field_limit": "1 percent impedance does not bound local J/A/H errors; at omega*tau=1000 the three-stage high-frequency field errors are about 7 percent",
        "reproduce": "mathematica/verify_slab_cauer_transform.wls",
    },
    "references": {"Legendre_norm": "https://dlmf.nist.gov/18.3", "polynomial_relations": "https://dlmf.nist.gov/18.9", "field_recursion": _REFERENCES["field_recursion"]},
}

_TOPICS = {
    "overview": """# Input ports, boundary lifts and passivity
Use this guidance when interpreting B/H/E-input CLN, the unit-cell paper,
positive-energy element arguments or the E-H/A/T round-wire derivation.
The matched B/H case has an exact two-index coefficient shift. The question
is which conjugate port, spaces and normalization are being held fixed.
Topics ports, wire, slab and radial_modes return structured JSON. The geometry_ports topic explains
geometry measures; the other topics explain the
assumptions and failure modes. This knowledge server does not run those
derivations or certify a solver merely by returning this text.
References: Kameari et al. (2018), doi:10.1109/TMAG.2017.2743224;
Hiruma, Takahashi and Matsuo (2024), doi:10.1109/TMAG.2024.3486683.
""",
    "ports": json.dumps(_PORTS, indent=2),
    "boundary_lift": """# Nonzero boundary data and homogeneous corrections
Write a=a_star+P*u, where a_star carries the prescribed trace and P injects
zero-trace unknowns. The static lift satisfies P^T*K*a_star=0. Then
(K_ff+s*N_ff)*u=-s*P^T*N*a_star. Keep the static excitation separate from
later homogeneous corrections; changing only the boundary flag mid-recurrence
does not preserve normalization or orthogonality automatically.
Use Y_response=a_star^T*N*(a_star+P*u). The last compact product in the 2024
paper's eq13 needs its operator spaces specified: a literal full inverse can
give a different transfer, whereas a_star^T*K*P vanishes in the homogeneous
space. The intermediate energy expression and direct boundary Schur solve
avoid that ambiguity. Static K-orthogonality is not N-orthogonality. Gauge,
air conductivity zeros and topology still need their admissible spaces.
Reference: doi:10.1109/TMAG.2024.3486683, eqs7-15 and appendix.
""",
    "homogenization": """# B-input unit-cell homogenization
Hiruma, Takahashi and Matsuo (2024) use a linear spatially periodic unit cell
to replace a resolved fine conductor/air structure by a frequency-dependent
effective magnetic material. A prescribed external flux defines the B-input
port. Solve its static lift first, then generate homogeneous response modes;
the excitation inductance remains as the separate parallel c/s admittance.
For their uniform-input energy definition, nu_eff(s)=s*Y_B(s)/Q_B, where
Q_B=integral_cell |B0|^2 dV (or the declared per-length 2D analogue), and
mu_eff=1/nu_eff. This is the scalar response along the imposed B0, not a
permeability tensor. The geometry, imposed-flux normalization, phasor convention
and units must be recorded; a generic terminal impedance cannot simply be
relabeled effective permeability. This describes the paper's definition,
not a newly implemented homogenization solver.
The field-energy construction gives nonnegative ordinary RL parameters under
its operator assumptions, whereas a generic numerical continued-fraction
conversion need not preserve them. This is not a universal speed or accuracy
ranking over conversion/projection methods. The paper uses an electric-field
reconstruction estimator to select stage count for a stated operating band.
Do not treat that as mesh convergence, arbitrary-geometry certification or
a transferable acceptance threshold. FE accuracy and reduction error remain
separate; 3D semidefinite curl-curl operators require admissible/gauged modes.
Source: doi:10.1109/TMAG.2024.3486683, sectionsII-III, eqs1,7-21 and appendix.
""",
    "passivity": """# Positive energy is a structural argument with assumptions
For symmetric nonnegative energy forms, nonzero positive-energy modes give
positive ordinary unshifted RL elements. A zero norm means exhaustion or a
nullspace issue: stop or resolve it, rather than dividing by zero. Never
clip a negative norm or take its absolute value to manufacture passivity.
The Euclidean algorithm alone does not ensure positivity: dividing s-1 by
s+1 leaves remainder -2 and its ratio has negative DC value. A chosen
remainder sign is not a physical passivity proof.
For a regular passive symmetric diffusion pencil, a full-rank real Galerkin
basis preserves positive-realness of the collocated transfer b^T(K+sM)^-1 b
in physical s, regardless of the snapshot frequencies or expansion point.
This is the PRIMA congruence argument (Odabasioglu, Celik and Pileggi, 1998,
doi:10.1109/43.712097). Derived port quantities need their own argument.
For the cylinder admittance 1 - s g(s)/volume, the mass-inverse Galerkin
bound gives nonnegative feedthrough and the modal expansion gives
nonnegative residues at negative real poles.
Real and imaginary parts of complex snapshots can be used as real directions.
Projecting the complex basis with plain transpose has no such guarantee.
A positive-element Cauer realization in s-s0 is a separate question.
Measured slab and cylinder examples, including an indefinite shifted pencil
and a complex-transpose control, are recorded under research/energy_pod_wls/.
Floating-point checks must separately report true original-equation residuals,
energy scales, traces, orthogonality and breakdown. Positive coefficients do
not establish field accuracy. Sampled frequency positivity is not a proof
on the full right half-plane. This guidance changes no acceptance threshold.
Reference: doi:10.1109/TMAG.2024.3486683; positive-energy reasoning assumes the
actual constrained/gauged operators satisfy the stated hypotheses.
""",
    "shifted_energy": """# Type1, Type2 and the physical Laplace variable
Distinguish Type1 expansion of Z/s from Type2 expansion of Z and state the
port and normalization. For a positive real shift s0, q=s-s0: a branch q*L
is s*L-s0*L in physical s. Positive q-elements therefore do not alone certify
a passive physical circuit. s0=L=1 gives a negative physical DC branch.
An energy quantity involving division by s must be tied to the declared
analytic transfer. Complex average power contains conjugates and must not
be substituted blindly into analytic continuation in s. Dividing an arbitrary
transfer by s is not a general passivity restoration theorem. The 2024
unit-cell paper does not itself validate every shifted Type1 construction.
Check the intended finite circuit and operating-band error separately.
The project's slab and cylinder study identifies shifted CLN with Galerkin
projection onto the full shifted-Taylor span. Any full-rank basis of this
span gives the same transfer. The POD metric affects which modes survive
truncation: Krylov truncation follows Taylor order, while POD truncation
follows singular values and generally changes the space.
At the complex shift, the real and imaginary split matches moments at both
conjugate shifts. Its six-pair shifted ladder begins with the three pairs
from the unsplit complex plain-transpose model, which has a complex transfer.
The equivalence study uses definite metrics. An indefinite shifted stiffness
defines no energy metric; the full-span identity is independent of the metric.
The ladder forces the reduced transfer's continued fraction in s-s0 into
circuit form. Using physical s directly changes the measured transfer for
each nonzero shift. In the separate indefinite-shift audit the first
inductance was negative and the projected port remained positive real.
See research/energy_pod_wls/data/shifted.json and data/wolfram.json therein.

Type1 read as a flux port (unshifted s0=0 ladder, or the B-input port with
Y_B = c/s + Y_response): the ladder starts with a parallel L_-1, so Z(0)=0 and a constant terminal voltage makes the current grow without bound.
Drive it by flux instead, V=s*Phi (Phi-dot = s*Phi): then I/Phi = s/Z, finite
at DC with value 1/L_-1 because the rest of the ladder tends to R_0. With a
shift s0>0 the first branch is (s-s0)*L_-1, which is -s0*L_-1 at physical DC,
so this reading does not carry over unchanged. An H-type current port on a
conductor has Z(0)=R_dc and is not of this form. Expanding Z/s is the same as using a Phi-input
circuit whose transfer has no zeroth moment of Z. This is the scalar form of
the B-input port with its parallel excitation admittance c/s (topic ports:
B index -1 matches H index 1). It explains why Type1 expands Z/s; it is not by itself a
passivity theorem for shifted Type1 elements.
""",
    "lanczos_passivity": """# Lanczos does not by itself give passivity
Whether a Lanczos-type reduction preserves passivity depends on the
projection, not on the name Lanczos.
- Two-sided Lanczos (PVL, Feldmann and Freund, IEEE TCAD 14(5), 1995) uses
  different left and right bases. The reduced model can have unstable poles
  or lose passivity; PVL/MPVL do not guarantee passivity, and discarding
  unstable poles does not in general restore it (see the PRIMA introduction).
- Congruence projection (PRIMA, Odabasioglu, Celik and Pileggi, IEEE TCAD
  17(8), 1998, doi:10.1109/43.712097) builds one basis by block Arnoldi and
  projects V^T G V, V^T C V with a full-column-rank V. The MNA G need not be
  symmetric; congruence keeps G+G^T >= 0 and C=C^T >= 0, so passivity is
  provable for the stated circuit class.
- Symmetric Lanczos on symmetric positive forms (SyPVL, Freund and Feldmann,
  ICCAD 1996, for RC, RL or LC circuits; the CLN recursion) is a one-sided, congruence-type process.
For CLN: the eddy-current operators are symmetric and nonnegative, and the
recursion is symmetric Lanczos in the energy inner product. The three-term
coefficients are energies, so R_2n and L_2n+1 are positive, the ladder is a
Stieltjes-type continued fraction and the unshifted ladder is passive.
Passivity therefore comes from the symmetric positive structure plus the
energy inner product, not from Lanczos as such; a two-sided variant need not keep it.
Implicit versus explicit energy inner product. Two-sided Lanczos on
A = K^-1 M uses the bilinear form w^T v, not an inner product: v grows with A,
w with A^T = M K^-1. If the left start is w_0 = K v_0 (for the unshifted pencil the collocated
port gives this: right start K^-1 b, left start b; with an expansion point
s0 the left start is (K + s0 M) v_0), then in exact arithmetic
w_k = K v_k at every step (up to scaling if the recursion is normalised), because
A^T K v = M v = K A v. Then w^T v = v^T K v, and the two-sided recursion gives
the same coefficients as one-sided Lanczos in the K (energy) inner product.
The two-sided form does not enforce w_k = K v_k; the two sequences are
computed separately, so round-off breaks the relation and w^T v > 0 is no
longer guaranteed (negative elements or breakdown). With another left start
the recursion is not the energy inner product even in exact arithmetic. CLN
runs one sequence in the K inner product, so v^T K v >= 0 holds by
construction (K positive definite on the generated space; for semidefinite K
see passivity). Its coefficients cannot change sign, but orthogonality is still
lost in floating point: near-duplicate (ghost) stages appear and accuracy
needs reorthogonalization. Positive signs do not mean round-off immunity.
Measured (tests, random SPD pencil, condition 1e8, n=40, omega 1e-10..1):
without reorthogonalization the max relative error of Z(j omega) stays at
0.84 with 30 stages and 0.47 with 60 (added stages are mostly ghosts, all
elements still positive); with full K-reorthogonalization it reaches 2.7e-7
with 30 stages. The extra cost is one K product per previous stage. Real
eddy-current pencils are not yet measured.
Positivity of Stieltjes continued-fraction coefficients is classical. A
field-level derivation (positive energy terms extracted stage by stage and a
remainder whose sign follows from field identities) states the same fact on
the field equations; it holds where the discretization keeps the operators symmetric and
positive (gauge, constraints, solver convergence stated). See passivity for
breakdown and floating-point limits and shifted_energy for s0>0.
""",
    "pod_passivity": """# Passivity of energy-based POD
Full system (K + s M) x = b u, collocated output y = b^T x, with K and M
symmetric and nonnegative (eddy-current energy forms). The pencil must be
regular: K + s M nonsingular for Re s > 0, so K and M have no common
nullspace. If they have one and b is orthogonal to it, remove it first
(work on the quotient, or on its complement). V must be of full column rank, and the same holds for K_r + s M_r.
Z denotes b^T (K + s M)^-1 b; in an A-formulation with current input this is
flux per current and the impedance is s times it. Both are positive real and
both survive the congruence. Energy-based POD with
a Galerkin projection uses one real basis V for trial and test:
  K_r = V^T K V,  M_r = V^T M V,  b_r = V^T b.
This is a congruence, like PRIMA, so K_r and M_r stay symmetric nonnegative
and Z_r(s) = b_r^T (K_r + s M_r)^-1 b_r is positive real: the reduced model is
passive. How V was chosen (snapshots, energy inner product, rank) changes
accuracy, not passivity.
Conditions:
- Galerkin, not Petrov-Galerkin: a different test basis W gives W^T K V,
  which need not be symmetric; passivity and stability can be lost.
- Collocated scalar or multiport input/output (y = b^T x).
- Real basis: split complex frequency-domain snapshots into real and
  imaginary parts before orthogonalizing. A complex basis with a Hermitian
  congruence still gives Re Z_r >= 0, but the reduced matrices are complex.
  For one port Z_r is still a sum of |c_k|^2/(kappa_k + s mu_k), real for real
  s, with a real circuit after diagonalization. For several ports the
  residues are Hermitian and can be complex, so a real circuit or
  time-domain form is not guaranteed.
- Physical s: the projection acts on the physical K and M, so the shifted
  CLN element issue ((s-s0)L negative at physical DC) does not arise.
- Static lift / B-input: include the lift in the basis or keep the port
  relation of the full system; otherwise the congruence form is broken.
- Remove rank deficiency (gauge nullspace) before forming M_r, and
  symmetrize round-off asymmetry before checking definiteness.
Nonlinear with ECSW: the property is energy dissipativity, not linear
passivity. Nonnegative NNLS weights keep the sign of dissipation only if:
Galerkin with the same V in each element restriction; each element's
dissipation is nonnegative and its stored energy convex (monotone B-H, a
thermodynamically consistent element law for hysteresis); the same weights
apply to stored energy, dissipation and tangent; the weighted reduced
operators stay definite on the reduced space (many zero weights can make
them singular); port and source terms are not sampled inconsistently; and
the time integrator keeps the discrete energy inequality. This preserves the
sign of dissipation; it is not by itself port passivity or well-posedness.
Signed weights or nonconvex element energy remove the guarantee. See
Farhat, Chapman and Avery, Int. J. Numer. Meth. Eng. 102 (2015), on
structure preservation of ECSW.
Same Krylov space: in exact arithmetic CLN and a congruence projection give
the same transfer, since a Galerkin transfer depends only on span(V).
POD spans a snapshot space instead; the difference is accuracy, not passivity.
Checked in tests/test_knowledge_contracts.py on a random SPD pencil: Galerkin
POD keeps Re Z_r(j*omega) >= 0 on the sampled band, and a constructed test
basis gives Re Z_r < 0: K = M = I_2, b = (1,-1), trial v = (1,0), test
w = (1,2) give Z_r(s) = -1/(1+s). Petrov-Galerkin uses right-hand side W^T b
and output b^T V x_r. Sampled positivity is a check, not a proof.
""",
    "nonlinear_pod_inner_product": """# POD metrics for nonlinear stored energy
Measured on a single one-dimensional magnetic slab. The nonlinear stored
energy is a convex functional with state-dependent curvature. The POD inner
product determines how to weight snapshot errors. The study used the same
snapshots for six metrics: Euclidean, unsaturated stiffness K0, fixed tangent,
mean tangent, conductivity mass sigma M, and a shifted stiffness-plus-mass metric.

Galerkin restriction of the convex backward Euler incremental functional to a
fixed trial space preserves convexity. The exact minimizer satisfies the
discrete dissipation inequality for any of these metrics: test stationarity
with the time increment in that trial space and use convexity to bound the
stored-energy change. The signed balance residual checks the numerical solve
and cannot rank metrics. That guarantee requires convex storage, Galerkin testing, and the previous
state in the same trial space. The dynamic concave-storage control gave a positive maximum balance
residual of 4.73e+03. Its size reflects the unstable growth of that control;
only the sign is the result. See pod_passivity for the Petrov-Galerkin counterexample
and the conditions on hyper-reduction.

At full snapshot rank all metrics span the same trial space and give the same
minimizers. Truncation is where the metric changes the retained directions.
Errors were broadly similar at most ranks of the slab holdout, and K0 was a
reasonable state-independent default for this example. The K0 field norm favors
the objective of K0 POD. The surface-flux and cycle-loss errors are measured on scalar outputs, so
those error measures do not favor any POD metric. Their values still depend
on the metric through the retained basis. Accuracy conclusions are specific to this slab.

Source: research/energy_pod_nonlinear_inner_product (README.md and results.json).
""",
    "hdiv_mmm_pod_scope": """HDiv-MMM POD scope (reasoning, not measured; one measured ESRF ECSW case at the end).
Convex material energy plus the charge energy q^T G q / 2 is convex when
the charge Gram matrix G is symmetric positive semidefinite. The convexity part of the
Galerkin argument in nonlinear_pod_inner_product then applies: the restricted
energy stays convex and has the same kind of minimizer.

For fixed geometry, the charge Gram operator is linear and state independent.
For a reduced magnetization basis V with charge map B, form
(B V)^T G (B V) once offline. The
material nonlinearity is element-local, so ECSW with nonnegative weights
can be used under the conditions in pod_passivity.

Geometry changes require rebuilding the Gram operator and its projection.
Snapshots from one design may miss important directions in the next. On a
fixed regular lattice with FFT application of G, offline projection offers
less advantage and nonlinear Newton and adjoint solves remain. POD fits
operating points, excitation sweeps and control plants after the design is fixed.

POD inherits the full model's Gram quadrature and provides no correction for
its accuracy limits.

Measured ESRF ECSW result
On one coarse order-one ESRF HDiv-MMM mesh with 1,686 elements, the study
tested ranks 4 and 5. The reduced demagnetization operator was applied
exactly, and each nonnegative element weight scaled the material energy,
residual and tangent together. All sampled holdout solves converged, and
the weighted reduced tangents stayed positive definite.

With full-order training at ten drives, the lowest-residual fits used 34
and 43 elements at the respective ranks, a small part of this mesh. The worst
extra magnetization-energy errors against the same-rank unsampled models,
taken over three holdout drives, were 0.765% and 0.819%. The worst field errors, including the
reaction field, were at most 0.167%. The positive-weight support is bounded
by the number of training rows (rank times states). In the full-order
training sweeps, holdout error generally tracked the size of the support.
More training states helped by allowing a larger support.

At equal element counts with ten drives, training on lifted reduced-model
states lowered that worst error against the unsampled models from 0.765% to
0.241%
and from 0.819% to 0.177%, respectively. Results with five drives were mixed.
On four finer meshes of the same model (up to 15,395 elements, about nine times the coarse mesh, each with its own POD basis) and on two Cubit tetrahedral meshes, the supports were 34 to 39 and 43 to 48 elements, between 85% and 97.5% of the training-row bounds. The sample count stayed nearly constant over these meshes. Lifted-state training gave a lower worst error than full-order training in thirteen of the fourteen mesh and rank cases, by at least 0.3% in nine of them. On the Cubit meshes the error with full-order training was larger, 1.1% to 2.02%, while the error with lifted-state training was 0.187% to 0.402%. A follow-up found no mesh-specific cause; F errors of neighbouring sample sets differ by up to about one percentage point, and lifted-state training stayed consistent on every mesh.
POD truncation dominates the error against the full model. The unsampled
magnetization-energy errors were 8.8% and 7.8%, and the unsampled models
missed the study's joint 5% rule. ECSW samples the reduced equations and
cannot recover the discarded POD directions.

Source: research/energy_pod_nonlinear_mmm/esrf_ecsw (Markdown and JSON).
The measurements cover seven meshes of one model from two meshers (element counts within a factor of 9.13) and two ranks. The three smallest Netgen levels ran on Windows and the other meshes on Linux. Other models, other training sets, other load
paths and other material laws remain unmeasured.
""",
    "truncation_sign": """# Sign of the truncation error of a passive ladder
Scope: scalar port, unshifted passive Stieltjes-type ladder. Truncation means
the continued-fraction convergent: the remainder is shorted after a series R
and opened after a shunt L; error = truncated - full. For real s>0, successive truncations
bracket the full impedance: the error alternates in sign with the last
retained element (truncating after an R and after an L give errors of
opposite sign), and the bracket shrinks with each stage. A toy ladder with
R=[1,3,5,7,9,11], L=[0.5,0.3,0.2,0.15,0.1] at s=2, against the full
11-element ladder, gives errors -0.78, +0.22, -0.030, +0.0029, -2.0e-4, ...
A one-sided error statement is therefore tied to the parity of the
truncation and to real positive s; on the j*omega axis the error is complex
and has no sign. For a multiport the bracket becomes a matrix ordering. The discarded remainder being a positive impedance gives
this bracket. It does not mean that a larger FE discretization error makes the
ladder more passive: discretization error and truncation error are separate,
and a remainder is positive only while the discrete operators keep their
symmetric positive structure.
""",
    "moment_fields": """# Moment fields
Expanding the field in a variable around an expansion point gives moment
fields, the coefficient fields of the power series:
  E(x,s) = E0(x) + (s-s0) E1(x) + (s-s0)^2 E2(x) + ...
Each moment solves the field equation at s0 (static only at s0=0) with the previous
moment as source, so the sequence spans the Krylov space of the operator
pencil. Other expansion variables are possible, for example v = 1 - s0/s
(E = e0 + v e1 + v^2 e2 + ...); this choice is not derived or checked here. The moments of the impedance
are energy products of moment fields.
The CLN basis fields are an orthogonalized form of the same Krylov space: the
ladder (continued fraction) matches the same moments as a Pade
approximant, but its basis is orthogonal in the energy inner product, which
avoids the ill-conditioning of raw moments. The relation between moments,
Gauss quadrature, orthogonal polynomials, continued fractions and Lanczos is
treated in J. Liesen and Z. Strakos, Krylov Subspace Methods: Principles and
Analysis, Oxford University Press, 2013, ISBN 978-0-19-965541-0.
""",
    "wire": json.dumps(_WIRE, indent=2),
    "slab": json.dumps(_SLAB, indent=2),
    "radial_modes": json.dumps(_WIRE["polynomial_family"], indent=2),
    "geometry_ports": """# Match geometry measures before comparing ladders
Round wire: I=2*pi*a*H_theta(a) [A], so Z_per_length=E_z(a)/I [ohm/m].
The circumference factor a is essential: E/(2*pi*H) is not the same per-length port.
Symmetric slab: K=2*H_y(a) [A/m], so Z_sheet=E_z(a)/K [ohm].
Recover a terminal impedance using length for the wire, length/width for the slab.
For a slab, use the full thickness -a..a (or a half-domain with its factor two),
even E and odd H. An arbitrary constant in H violates the odd symmetry.
For the wire, the regular-axis integral fixes H; an additive boundary offset
is incompatible with cylindrical Ampere, whose homogeneous freedom is C/r.
Geometry-specific quadrature and DC scales are necessary; replacing unknown
parameters by 1 or reusing cylindrical defaults can conceal a normalization error.
Analytic E-H/A/T identities in these 1D settings do not rank general 3D FE methods.
""",
    "evidence": """# Evidence and open questions
Distinguish a literature result, a checked special-case identity, a numerical
validation and a hypothesis. The unit-cell B-input construction is cited to
Hiruma et al. (2024); field recursion is cited to Kameari et al. (2018).
Exact toy checks compare boundary Schur elimination to a full rational inverse,
and B/H recurrences to scalar Laurent extraction. The wire recurrence is
checked against the defining Bessel series. A/H and T/E differentiation maps
are construction-consistency checks, not independent FE solutions.
Returning this knowledge does not execute those checks. General shifted
passivity, arbitrary geometry and full numerical accuracy need their own
proof or validation. The informal questions motivate these distinctions
but are not themselves new theorems.
""",
}
_TOPICS["all"] = "\n\n".join(_TOPICS.values())


def get_input_port_documentation(topic: str = "all") -> str:
    """Return cited guidance without acquiring a solver.

    Topics:
      overview - assumptions and navigation
      ports - matched B/H indices and E-type response, as JSON
      boundary_lift - static excitation and homogeneous correction spaces
      homogenization - unit-cell B-input and effective magnetic material
      passivity - energy positivity, Euclid and floating-point breakdown
      shifted_energy - Z/s, shifted branches, Type1 as a flux port, analytic-transfer caveats
      lanczos_passivity - two-sided Lanczos vs congruence; why CLN is passive
      pod_passivity - Galerkin energy-based POD as a congruence; conditions
      nonlinear_pod_inner_product - Measured nonlinear slab POD metric comparison
      hdiv_mmm_pod_scope - HDiv-MMM POD scope reasoning (unmeasured) and one measured ESRF ECSW case
      truncation_sign - alternating bracket of truncated passive ladders
      moment_fields - power-series coefficient fields and their Krylov/Lanczos link
      wire - E-H/A/T correspondence and Bessel oracle, as JSON
      slab - symmetric slab analytic port, modes and coefficients, as JSON
      geometry_ports - wire/slab measures, units and boundary assumptions
      radial_modes - radial Zernike/Jacobi identification of circular modes, as JSON
      evidence - independent checks, construction identities and limits
      all - all sections
    """
    topic = topic.strip().lower()
    if topic in _TOPICS:
        return _TOPICS[topic]
    raise ValueError("Unknown topic '" + topic + "'. Available: " + ", ".join(sorted(_TOPICS)))
