# CLN-mcp

**A Cauer Ladder Network (CLN) represents electromagnetic fields with a small resistor–inductor circuit.** Its stages correspond to field modes; losses and magnetic-energy integrals determine circuit elements.

## Read these three first

1. [Expansion points and energy](docs/01_expansion_and_energy.ipynb): how the circuit elements and the AC error of a round wire change with the expansion point.
2. [Expansion points as shifts of Lanczos](docs/30_lanczos_shift.ipynb): the ladder as a Lanczos process, for real and complex expansion points.
3. [Verified Cauer ladder for a square prism](docs/28_square_cauer_verified.ipynb): 100 stages with rigorous error bounds, computed independently in Python and Mathematica.

If CLN is new to you, read [What is CLN?](docs/00_what_is_cln.ipynb) before them.

## Scope

CLN-mcp is a formula-based repository: it states CLN theory and demonstrates it with symbolic derivations in Mathematica (`mathematica/`) and small Python/NGSolve calculations (`docs/*.ipynb`, `src/cln`). Large engineering simulations are not its purpose. The one exception is the energy-based POD study of the nonlinear H(div) magnetic moment method (`research/energy_pod_nonlinear_mmm/`), which runs full nonlinear magnet solves.

The [notebook reading guide](docs/README.md) gives the full reading order. The primary public material is the executed `docs/*.ipynb` notebooks.

## Derivations and learning notebooks

| Notebook | Content and verified scope |
|---|---|
| [What is CLN?](docs/00_what_is_cln.ipynb) | Field/circuit diagrams, skin effect, normalization, energy, truncation |
| [Expansion points and energy](docs/01_expansion_and_energy.ipynb) | Positive real shifts, Type1/Type2, passivity caveats, stored FEM convergence |
| [Type2: the same circuit from A and T](docs/type2_same_circuit.ipynb) | Circular wire, positive real shift, R0/L1/R2/L3, symbolic field/boundary correspondence |
| [Type1 derivation and NGSolve reproduction](docs/type1_same_circuit.ipynb) | Circular wire, L-1/R0/L1/R2, separate A/T FEM, mesh convergence |
| [Formulations, gauges, and boundaries](docs/02_formulations_gauge_boundary.ipynb) | A–φ/T–Ω/A–T, gauge identities, physical-field reconstruction |
| [Nonlinear FP-CLN and surface modes](docs/03_nonlinear_fp_surface_modes.ipynb) | Fixed linear kernel, nonlinear correction sources, exterior surface reduction |
| [Termination, conversion, and tiles](docs/04_termination_conversion_tiles.ipynb) | Termination inversion, circuit definitions, exact versus approximate conversion |
| [Multiport models](docs/05_multiport.ipynb) | Coupling, power-preserving coordinates, reciprocity and dissipation |
| [Foster–Cauer conversion and error](docs/09_foster_cauer_conversion_error.ipynb) | Cited synthesis/error literature, exact round trip, truncation and error budgets |

For AC-axis error, termination effects and fair formulation comparisons, see the [accuracy evidence guide](docs/ACCURACY_REVIEW.md). It separates same-mesh reduction, continuum accuracy and element errors.

[Matched A–phi/T–Omega/A–T accuracy study](docs/17_formulation_ranking.ipynb) reproduces the order-1 ranking and explains its reversal using common 3D meshes, order/stage windows, one-space enrichment controls and independent zero/positive-shift FE pencils. A-T improves deeper-element accuracy in the tested cases; this does not imply universal field or terminal-response superiority.

[High-order element curl recovery](docs/18_element_curl_recovery.ipynb) tests element-local vector-potential reconstruction at p=1/2/3 on an affine cube. [Full A-T CLN integration](docs/19_element_cln_integration.ipynb) then checks actual curved-wire CLN stages: a global trace solve with element-interior recovery preserves the original equations; the earlier greedy one-pass curl sweep is rejected. Coefficients, volume vector fields, residuals and matched timing controls are saved for p=2/3/4.

[Compatible high-order element recovery](docs/20_compatible_element_recovery.ipynb)
diagnoses the one-pass wire failure using straight/curved and local-equation
controls, then feeds iterative conforming recovery through every stage of the
complete p=2/3/4 A-T CLN. This restores compatible physical fields; it retains
the global physical trace solve and does not establish a speed advantage.

[V/Phi scalar CLN](docs/21_scalar_potential_cln.ipynb) replaces the global
physical A-T vector solves with compatible hybrid-mixed scalar Poisson solves
and high-order element curl recovery. The complete three-stage wire study
compares coefficients, vector fields, true residuals and measured time;
ordinary nodal-flux incompatibility is retained as a separate control.


[Colored local recovery](docs/22_batched_scalar_cln.ipynb) profiles the scalar route and batches disjoint element projections. All three CLN stages are compared against old scalar V/Phi and both A-T routes with unchanged accuracy gates, raw timings and rejection controls. See the [implementation note](docs/BATCHED_SCALAR_CLN.md).

[Bulk scalar CLN, memory and mexcuda](docs/23_bulk_scalar_cln.ipynb) validates native bulk assembly/checks and the selected CUDA MEX route against both A-T references. Fresh-process memory includes MATLAB itself. [Formal NGSolve GPU timings](docs/24_mexcuda_timing.ipynb) now compare complete recursion, transfers and fresh-session initialization. Earlier CuPy/LAB timings remain exploratory reference evidence. See the [measurement contract](docs/MEXCUDA_TIMING.md).

[Input ports, boundary lifts and passivity](docs/16_input_ports_and_passivity.ipynb)
explains the B/H/E distinctions, static-lift orthogonality, Euclidean and
shifted-passivity caveats, and circular-wire E–H/A/T correspondence. Exact
small-matrix identities and an independent Bessel-series check are executed;
this adds no general FE or shifted-passivity certification. See the
[detailed note](docs/INPUT_PORTS_AND_PASSIVITY.md) and
[reviewed mathematical scope](docs/REVIEW_STATUS.md).

## Actual finite-element experiments

[3D circular wire](docs/06_3d_round_wire.ipynb) reproduces A–φ/T–Ω/A–T from student notebooks. It tests conductor-interior R0/L1/R2 at s₀=0 on two meshes, including terminal normalization, physical fields, load projection, and gauge sensitivity.

[Surface enrichment and Foster comparisons](docs/07_surface_hybrid_foster.ipynb) separates Foster training-band allocation from DC constraints and tests nonlinear 2D enrichment. High-band fitting is effective with more offline full-model information here; freeing DC adds little. Candidate counts and independent ranks, linkage, and conductor Joule loss are reported separately.

[Common-excitation CLN, boundary response, and POD](docs/08_3d_surface_pod_foster.ipynb) compares single/multipoint CLN, CLN2 plus boundary-response enrichment, and POD at matched state counts. **CLN and POD use the same physical excitation.** They differ in shifts, frequency information, and basis construction; offline costs are not matched. Boundary-response POD is not exterior Steklov modes. Foster terminal equivalence is not the derivation of a physical mixed Cauer ladder.

The notched-3D full responses differ by about 3.46% between meshes. Small reduction error against one discrete model is not established continuum/device accuracy. No universal Foster/CLN ranking is claimed.

[Research follow-up](docs/10_research_followup.ipynb) verifies three-stage round-wire elements against independent Bessel-series coefficients, compares matched-count reaction-transfer fits on the POD training grid, and tests nonlinear bases against both matched-rank models and the preserved two-mode bulk control. It also separates first- and second-order full-model mesh changes from reduction errors. These added results have explicit discretization and information-budget limits.

[TEAM 28 force](docs/11_team28_force.ipynb) derives a six-state, twelve-element Type1 CLN from magnetic-energy and Joule-loss norms using the actual winding excitation. It compares reconstructed lift with newly computed full FEM at 25 heights, checks a 1 mN reduction gate and a 0.6 mm equilibrium gate against the published 11.3 mm, and records fresh local root refinement and mesh/outer-air sensitivity separately. The scope is axisymmetric Model A at fixed height and 50 Hz. See [physical field recursion and implementation checks](docs/CLN_FIELD_RECURSION.md).

[General 3D terminal CLN](docs/12_general_3d_cln.ipynb) constructs energy-normalized Type2 field modes in a non-symmetric notched conductor with a non-trivial scalar potential. It compares two- through eight-element ladders at zero and positive real expansion points, full A–phi/A–T/T–Omega terminal responses, and h/p refinement. The T forms use a free scalar terminal-current mode and side-only tangential constraints. Shared DC lifts and the shared zero-shift R2 of the two T forms are disclosed. Deep R4-L7 elements are not cross-validated. Both 100 kHz and 1 MHz fail the skin-depth resolution screen on every study mesh and support only same-mesh reduction comparisons; passing the screen does not establish FE accuracy. The interior magnetic boundary excludes air and return-path inductance. Independent Claude Opus 5.5 numerical review gave scientific acceptance at `c18840a` on 7 October 2026; see the reviewed scope and limits in [REVIEW_STATUS](docs/REVIEW_STATUS.md).

[General 3D CLN with surrounding air](docs/13_general_3d_air.ipynb) extends the terminal field recursion to a perfectly conducting enclosure, using a source-break port and exactly zero conductivity in air. Total magnetic energy determines the ladder elements; conductor and air contributions are reported separately. A coaxial Bessel oracle checks the return-path inductance, and region-marked refinement distinguishes FE error from same-mesh reduction error. A–phi is primary and A–T is a shared-operator cross-check; T–Omega is excluded until its air circulation topology is handled explicitly. Independent Claude Opus 5.5 numerical review gave scientific acceptance at `3ab2b33` on 7 October 2026; see [review scope and limits](docs/REVIEW_STATUS.md).

[Surface modes inside the physical CLN](docs/14_surface_modes_cln.ipynb): exact physical air condensation, nested Steklov trace spaces, total-energy Type2 recursion and matched-mesh K-convergence. Protected DC traces, fixed-current compliance and finite-frequency errors are distinguished. Independent numerical review gave scientific acceptance at `7a3b160`; see REVIEW_STATUS for scope and limits.

[Air cohomology and physical T–Ω CLN](docs/15_air_cohomology_cln.ipynb) adds Gmsh-free Radia air generators, a natural scalar magnetic correction, a genuinely changed-cocycle control on the small mesh and eight-element Type2 recursions. Original small matrices support an independent NumPy checker. Increasing notched mesh counts reduce full A–phi/A–T/T–Omega differences, but deep elements remain different and high-frequency continuum accuracy is not established. Independent Claude Opus 5.5 scientific review accepted revision `61a8a241f72884a1ab4d09b616a0e17aa7f8b0d5`; publication remains separate; the conducting-washer extension is a separate task.
[Energy POD from H-form secant snapshots](docs/ENERGY_POD_KH_ESRF.md) and [energy POD–CLN equivalence](docs/ENERGY_POD_CLN_EQUIVALENCE.md).
[Energy-based POD with bulk Krylov and surface-envelope snapshots](docs/ENERGY_POD_SURFACE_SNAPSHOTS.md).

## Python package and MCP server

Install the released wheel from [GitHub Releases](https://github.com/ksugahar/CLN-mcp/releases).
CLN-mcp release packages are not published to PyPI. For version 0.1.1:

```text
python -m pip install "https://github.com/ksugahar/CLN-mcp/releases/download/v0.1.1/cln_mcp-0.1.1-py3-none-any.whl"
cln-mcp
```

For development, clone the repository and run `python -m pip install -e .`
from the checkout, then run `cln-mcp` for the stdio knowledge server.
Numerical workflows require the `solver` extra. Install it from a checkout
with `python -m pip install -e ".[solver]"`, or select the Release wheel directly:

```text
python -m pip install "CLN-mcp[solver] @ https://github.com/ksugahar/CLN-mcp/releases/download/v0.1.1/cln_mcp-0.1.1-py3-none-any.whl"
```

The pinned numerical runtime targets Windows x64 with CPython 3.12.
Linux, macOS, and other Python versions are outside the supported solver scope.
Radia 5.3.3 provides only a `cp312-win_amd64` wheel, so installing the `solver`
extra intentionally fails in those other environments. The knowledge server
can be installed without the solver extra. MCP knowledge loads without
importing numerical solvers.

Use `cln_knowledge(area="input_ports", topic="ports")` for matched B/H input
ports. Other topics include `boundary_lift`, `homogenization`, `passivity`,
`wire`, `slab`, `radial_modes` and `geometry_ports`. See
[slab and cylinder ports](docs/slab_and_cylinder_ports.md) for geometry
measures and Zernike/Legendre modes, and the
[Mathematica round-wire check](docs/round_wire_maxwell.md) for E–H/A/T
analytic correspondence. These do not certify general 3D equivalence or
all-frequency passivity. Symbolic derivation accepts 1 through 8 stages;
this operational cap has not been timed.

T-Omega defaults to conjugate gradient with compact AMS for T and compact AMG for the zero-shift Omega correction. Use `solver="direct"` to select sparse Cholesky for a small problem.
Each solve checks the residual against the original operator. A numerical example is:

```python
import math
from cln import TOmegaCLN, cylinder_mesh

a, h, sigma, mu = 0.01, 0.01, 1e6, 4e-7 * math.pi
model = TOmegaCLN(cylinder_mesh(a, h), sigma, mu, a, h,
                  s0=2 * math.pi * 1e5, order=3)
R, L, fields = model.run(nmax=4)
```

See [solver selection](docs/positive_shift_backend_proposal.md),
[round-wire tutorial](docs/01_round_wire.ipynb),
[diffusion tutorial](docs/02_diffusion_rc.ipynb) and
[expansion-point validation](docs/expansion_point_validation.md).

## Reproduce

Install `ngsolve`, `numpy`, `scipy`, `matplotlib`, `mpmath`, `nbformat`, `nbclient`, and `ipykernel` for Python. Symbolic derivation cells require `wolframscript` on PATH (or `WOLFRAMSCRIPT`). Stored notebook outputs are readable on GitHub. Install the solver extra with `pip install '.[solver]'` in a fresh environment. Radia 5.6.0 supplies the Netgen and NGSolve forks and the compact AMS and AMG preconditioners.

```text
wolframscript -file mathematica/derive_type1_same_circuit.wls type1_results.json
python validation/type1_ngsolve.py --output type1_fe.json
python validation/validate_3d.py --output three_dimensional.json
python tools/policy_lint.py
python validation/validate_foster_cauer.py
python validation/surface_hybrid/validate_evidence.py
python validation/surface_hybrid/validate_same_excitation_3d.py
wolframscript -file mathematica/derive_energy_recursion.wls docs/data/energy_recursion.json
python validation/team28_cln.py --output docs/data/team28_cln.json
python validation/team28_refine_equilibrium.py --output docs/data/team28_equilibrium.json
python validation/validate_team28.py
python validation/cln3d/general_shape.py --maxh .006 .004 .003 .002 --modes 4 --with-t --output docs/data/general_3d_cln_p1.json --export docs/data/general_3d_cln_matrices.json
python validation/cln3d/general_shape.py --order 2 --maxh .004 .003 --modes 4 --with-t --output docs/data/general_3d_cln_p2.json
python validation/validate_general_3d.py
wolframscript -file mathematica/derive_coax_enclosure.wls docs/data/general_3d_air_oracle.json
python validation/cln3d/general_shape_air_environment.py --output docs/data/general_3d_air_environment.json
python validation/cln3d/general_shape_air_feasible_study.py --output docs/data/general_3d_air.json --export docs/data/general_3d_air_matrices.json
python validation/cln3d/coax_field_oracle.py --output docs/data/general_3d_air_fields.json
python validation/cln3d/general_shape_air_shell.py --study docs/data/general_3d_air.json --output docs/data/general_3d_air_shell.json
python validation/validate_general_3d_air.py
```

- `docs/*.ipynb`: derivations and executed examples.
- `mathematica/*.wls`: symbolic and high-precision checks.
- `validation/`: public reproduction code.
- `docs/data/`: recorded numerical evidence and source identifiers.

The repository includes the CLN Python package and MCP knowledge server alongside executed derivation and reproduction notebooks. Four-element continuum results do not prove arbitrary stages or general 3D mixed formulations. A finite shifted ladder is a local approximation, not an exact response at all frequencies. Positive shifted elements alone do not establish passivity in physical s.

Type2's underlying derivation received an independent Claude Opus 5.5 review. Type1 was checked by Codex using Wolfram, independent Bessel evaluation, and separate FE formulations. The earlier 3D, surface/POD, and conversion additions received reciprocal Codex and Claude Opus 5.5 review. TEAM 28 received two independent Claude Opus 5.5 review rounds, including native force/root and exact-proof reproduction. See [reviewed revisions, corrections and limits](docs/REVIEW_STATUS.md). Stored JSON `review` fields record producer-time status; the linked review note gives the current verdict.

BSD-3-Clause license.

The [coil-driven washer C2 candidate](docs/16_coil_washer_type1.ipynb) provides eight-element physical Type1 validation, original matrix exports, loop controls and an executed notebook. Claude independently accepted the same-mesh scientific scope at `d96b614` (2026-10-08); unresolved 3D inductance/loss discrepancies still limit its claims to same-mesh reduction. The independent full T-Omega cross-check, FE convergence of the loss, and F2/Radia API migration remain open. The extension depends on Radia's generic cut and insulated loop-current API. Until that API is published, its CLN-mcp adapters are temporary validation helpers; Radia 5.2.3 does not establish availability of the new API. The tested published API version will be pinned here when C2 migrates to it. See [review status](docs/REVIEW_STATUS.md).

[CPU assembly and check reuse](docs/25_cached_cln.ipynb) records the next full-CLN timing comparison on the idle NGSolve mdx GPU machine. The [implementation contract](docs/CACHED_CLN.md) explains the retained precision gates and added sparse validation/load storage.

[Compact CLN operators and native memory](docs/26_compact_cln.ipynb) compare shared within-run assembly with previous cached CPU/mexcuda and both A-T references; see [the contract](docs/COMPACT_CLN.md).

[Whole-method memory on 100](docs/27_whole_memory100.ipynb) includes owned MATLAB subprocesses; time comparisons reuse the saved mdx results. [Measurement contract](docs/WHOLE_MEMORY100.md).

[Verified square-prism Cauer ladder](docs/28_square_cauer_verified.ipynb) includes the 100-stage enclosures, analytic controls and tail mutations.

[P10 paired implementations](docs/29_p10_paired_implementations.ipynb) summarizes agreement, references and mutations for every compliant inventory item.

Symbolic reference generation uses Mathematica only. Run
`wolframscript -file validation/symbolic_cln.wls symbolic_raw.json`, then
`python validation/prepare_symbolic_record.py --raw symbolic_raw.json --output docs/data/symbolic_cln.json`.
Portable CI checks source-bound saved records and independent numerical oracles;
it does not silently replace Mathematica with another CAS. Float inputs are
rejected; the former optional rationalization path is deliberately omitted.

The [slab Cauer conversion study](docs/slab_cauer_transform.md) verifies finite full-order equivalence, AC-axis truncation bands and reconstructed J/A/H fields.

[Real and complex Lanczos shifts](docs/30_lanczos_shift.ipynb) derives the shifted ladder and runs the round-wire, real-projection and wave examples.

[Snapshot order](research/cln_snapshot_order/README.md) shows when an energy POD basis equals the CLN basis, when it only converges to it, and how Euclid's algorithm fits in.

[Analytic mode ladders](docs/31_mode_ladders.ipynb) covers slab, cylinder and sphere modes, shifted bounds and the cylinder finite-element error split.

[Conducting sphere in a uniform field](docs/32_sphere_in_uniform_field.ipynb) covers exterior matching, transient integration and energy balance.

[Bundles of round wires](docs/33_round_wire_bundle.ipynb) covers skin and proximity effects with one ladder per wire and mode, including magnetic wires.

[First stage and inner product](research/cln_first_stage/README.md) shows which energy product makes a heat conduction circuit physical, and how convection and radiation are connected to it. The [notebook](docs/34_first_stage_and_heat_transfer.ipynb) runs the examples.
