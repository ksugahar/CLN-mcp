# Notebook reading guide

## Read these three first

1. [Expansion points and energy](01_expansion_and_energy.ipynb): how the circuit elements and the AC error of a round wire change with the expansion point.
2. [Expansion points as shifts of Lanczos](30_lanczos_shift.ipynb): the ladder as a Lanczos process, for real and complex expansion points.
3. [Verified Cauer ladder for a square prism](28_square_cauer_verified.ipynb): 100 stages with rigorous error bounds, computed independently in Python and Mathematica.

If CLN is new to you, read [What is CLN?](00_what_is_cln.ipynb) before them.

## Full reading guide

For interpreting the accuracy plots and short formulation comparisons, start with the [accuracy evidence guide](ACCURACY_REVIEW.md). It maps questions to existing producers, recorded results and validators.

[Matched formulation ranking](17_formulation_ranking.ipynb) identifies the order-1, zero-shift R0/L1/R2 plot and tests common meshes at orders 1–3, three coefficient windows, one-space A-T enrichment, and independent positive-shift Type1/Type2 pencils. It distinguishes a measured A-T coefficient advantage from field accuracy and terminal truncation error.
[Energy POD–CLN equivalence](ENERGY_POD_CLN_EQUIVALENCE.md) shows when both methods give the same model. For energy-based POD itself, see [radia-mcp](https://github.com/ksugahar/Radia/tree/main/packages/radia-mcp).

| Order | Notebook | What it explains | Rerun requirements |
|---|---|---|---|
| 1 | [What is CLN?](00_what_is_cln.ipynb) | Skin effect, fields/circuits, energy integrals, stages and errors | numpy, matplotlib, mpmath |
| 2 | [Expansion points and energy](01_expansion_and_energy.ipynb) | Types, shifts, normalization, passivity, stored FEM results | Same as above |
| 3 | [Formulations, gauges, and boundaries](02_formulations_gauge_boundary.ipynb) | A–φ/T–Ω/A–T, reconstruction, gauge identities | Mathematica record |
| 4 | [Nonlinear FP-CLN and surface modes](03_nonlinear_fp_surface_modes.ipynb) | Fixed-point correction, surface reduction, convergence versus model error | numpy, matplotlib |
| 5 | [Termination, conversion, and tiles](04_termination_conversion_tiles.ipynb) | Termination inversion, exact/approximate conversion, circuit tiles | Mathematica record, matplotlib |
| 6 | [Multiport models](05_multiport.ipynb) | Coupling, port work, reciprocity, dissipation | numpy |
| 7 | [Type2 derivation](type2_same_circuit.ipynb) | A/T field and boundary correspondence, same four elements | Python, Wolfram |
| 8 | [Type1 derivation and FEM](type1_same_circuit.ipynb) | Same four elements, separate A/T finite elements | Python, Wolfram, NGSolve |
| 9 | [3D circular wire](06_3d_round_wire.ipynb) | Initial A–φ/T–Ω/A–T stages, field/element convergence, gauge sensitivity | Plots: numpy/matplotlib; FEM: NGSolve/scipy/Radia |
| 10 | [Surface enrichment and Foster](07_surface_hybrid_foster.ipynb) | Band/DC factors, 3D reduction, nonlinear 2D enrichment, ranks and Joule loss | Plots: numpy/matplotlib; solves: NGSolve/scipy/mpmath |
| 11 | [Common-excitation CLN and POD](08_3d_surface_pod_foster.ipynb) | Single/multipoint CLN, boundary-response POD, Steklov distinction, Foster equivalence | Plots: numpy/matplotlib; solves: NGSolve/scipy |
| 12 | [Foster–Cauer conversion and error](09_foster_cauer_conversion_error.ipynb) | Exact round trip, termination, shifted representations, error measures, cited papers | Mathematica record, numpy, matplotlib |

All notebooks contain executed outputs for reading on GitHub. The two introductory notebooks use analytic solutions and need neither FEM nor Wolfram.

[High-order element curl recovery](18_element_curl_recovery.ipynb) records the Biro/Koster local-recovery construction, a p=2/3 prototype, independent global checks and the remaining CLN integration gates.

[Full A-T CLN integration](19_element_cln_integration.ipynb) compares the original ICCG workflow with trace/local recovery and an uncondensed Cholesky control at p=2/3/4. It retains the rejected actual-CLN one-pass sweeps separately from accepted equation-preserving local recovery.

[Compatible element recovery](20_compatible_element_recovery.ipynb) identifies
the frozen shared-constraint failure on both straight and curved meshes, tests
the original local K-equations as well as square-root equations, and verifies
multiple-sweep p=2/3/4 recovery throughout the complete three-stage CLN. It
retains the extra cost, failed caps and incompatible-field controls. See the
[source comparison and derivation](COMPATIBLE_ELEMENT_RECOVERY.md).

[V/Phi scalar CLN](21_scalar_potential_cln.ipynb) replaces the remaining global
A-T vector solves with scalar facet-potential systems and element-local flux
and curl reconstruction. It compares complete p=2/3/4 recursions against A-T,
checks the original physical equations, retains nodal incompatibility controls
and measures complete-run cost. See the [scalar formulation](SCALAR_CLN.md).

[Input ports, boundary lifts and passivity](16_input_ports_and_passivity.ipynb)
uses exact small-matrix algebra and independent Bessel-series checks to explain
matched B/H/E ports, nonzero boundary lifts, positive energy coefficients and
finite-precision/shifted-synthesis limitations. Requires SymPy; no FE runtime.
See the [derivation](INPUT_PORTS_AND_PASSIVITY.md) and
[reviewed mathematical scope](REVIEW_STATUS.md).

The repository includes the Python solver package and MCP knowledge server alongside derivations and reproduction records. Analytic continued-fraction examples, field-derived circuit proofs, and finite-element experiments have explicitly different scopes.

The formulation, nonlinear introduction, termination, and multiport notebooks use minimal explanatory examples. They do not implement every general 3D/nonlinear/matrix-CLN extension. The 3D circular-wire reproduction is restricted to linear material, s₀=0, conductor interior, and R0/L1/R2.

The comparison experiments use a linear internal-conductor reaction transfer in 3D and a nonlinear 2D full discrete/time-discrete reference. They do not establish general 3D nonlinear performance or universal Foster superiority. Exact terminal conversion does not reconstruct missing physical field modes.

These additions received reciprocal Codex and Claude Opus 5.5 review. See [reviewed revisions, corrections and limits](REVIEW_STATUS.md) and each notebook for its evidence.

[Research follow-up](10_research_followup.ipynb): three-stage refinement, same-grid Foster fits, and matched-rank nonlinear held-out amplitudes.

Notebook 10 also records the original two-mode bulk control and second-order full-model mesh refinement at four representative frequencies. These tests distinguish adding modes from reallocating a fixed rank, and intermesh agreement from certified continuum accuracy.

[TEAM 28 force](11_team28_force.ipynb): actual coil-driven Type1 energy recursion, physical L/R elements, conjugate phasor lift, 25-height same-mesh full-FEM comparison, static equilibrium and settings probes. Reading needs numpy/matplotlib (Mathematica for symbolic regeneration); native recomputation needs NGSolve/scipy. [Implementation knowledge](CLN_FIELD_RECURSION.md) explains energy normalization, saved-field storage, boundary design and diagnostic limits.

[General 3D terminal CLN](12_general_3d_cln.ipynb): a notched conductor with non-trivial phi, physical eight-element Type2 recursions at zero/positive real shifts, equivalent current-port T formulations, same-mesh full references, contact order and h/p comparisons. Shared DC port lifts and unresolved skin layers are explicit limitations. Reading needs numpy/matplotlib; native recomputation needs NGSolve/scipy. Independent numerical review gave scientific acceptance at c18840a; see REVIEW_STATUS for the precise scope.

[General 3D CLN with surrounding air](13_general_3d_air.ipynb): a source-break terminal port inside a perfectly conducting enclosure, global gradient gauge with zero air conductivity, total magnetic-energy normalization, coaxial oracle, conductor/air refinement and return-current diagnostics. A–T shares the magnetic operator and DC lift. Independent numerical review gave scientific acceptance at `3ab2b33`; the notebook distinguishes reduction accuracy from mesh and geometry error. Reading needs numpy/matplotlib/mpmath; native recomputation needs NGSolve/scipy and the symbolic proof needs Wolfram.

[Surface modes inside the physical CLN](14_surface_modes_cln.ipynb): exact physical air condensation, nested Steklov trace spaces, total-energy Type2 recursion and matched-mesh K-convergence. Protected DC traces, fixed-current compliance and finite-frequency errors are distinguished. Independent numerical review gave scientific acceptance at `7a3b160`; see REVIEW_STATUS for scope and limits.

[Air cohomology and physical T–Ω CLN](15_air_cohomology_cln.ipynb) adds Gmsh-free Radia air generators, a natural scalar magnetic correction, a genuinely changed-cocycle control on the small mesh and eight-element Type2 recursions. Original small matrices support an independent NumPy checker. Increasing notched mesh counts reduce full A–phi/A–T/T–Omega differences, but deep elements remain different and high-frequency continuum accuracy is not established. Independent scientific review accepted revision `61a8a24` on 2026-10-07; the conducting-washer extension is a separate task.

[Coil-driven Type1 CLN on a conducting washer](16_coil_washer_type1.ipynb)
is the C2 candidate: physical eight-element field recursion, a unit-flux loop
plus ordinary curl currents, genuinely changed representatives, filled-hole
and loop-omission controls, original pencils and separate loss/eddy errors.
The high-order 3D result still differs from the refined 2D reference by -5.62%
in coil inductance and +24.0% in 1 MHz loss. Independent scientific review accepted revision `d96b614` on 2026-10-08;
claims remain limited to same-mesh reduction. Generic topology adapters remain
temporary until the proposed Radia API is published.

[Colored local recovery](22_batched_scalar_cln.ipynb) profiles the scalar route and batches disjoint element projections. All three CLN stages are compared against old scalar V/Phi and both A-T routes with unchanged accuracy gates, raw timings and rejection controls. See the [implementation note](BATCHED_SCALAR_CLN.md).

[Bulk scalar CLN, memory and mexcuda](23_bulk_scalar_cln.ipynb) preserves full-stage accuracy with native bulk assembly and the selected CUDA MEX local inverse. Whole-method memory includes the MATLAB process. Historical CPU/CuPy observations are distinguished from formal performance acceptance.

[Formal mexcuda timing on the GPU reference system](24_mexcuda_timing.ipynb) compares both A-T references and CPU/GPU scalar recovery on an idle GPU host, including setup, transfers and all physical checks. Fresh-session initialization and amortization are separate; see the [measurement contract](MEXCUDA_TIMING.md).

[Cached CPU assembly and checks](25_cached_cln.ipynb) compares full three-stage recursions with original/condensed A-T, CPU bulk and mexcuda. Fixed-mesh load and validation operators are reused within each run, with their setup, CSR storage and all precision gates retained; see [the contract](CACHED_CLN.md).

[Compact CLN assembly and memory](26_compact_cln.ipynb) shares identical T/A load/check operators and removes unused scalar-load rows, preserving full-stage checks. [Contract and reproduction](COMPACT_CLN.md).

[Whole-method CLN memory](27_whole_memory100.ipynb) completes the fresh-process CPU/mexcuda memory comparison and reuses saved GPU reference system timings. [Contract](WHOLE_MEMORY100.md).

[Verified square-prism Cauer ladder](28_square_cauer_verified.ipynb) includes the 100-stage enclosures, analytic controls and tail mutations.

[P10 paired implementations](29_p10_paired_implementations.ipynb) summarizes agreement, references and mutations for every compliant inventory item.

[Round-wire Python tutorial](01_round_wire.ipynb) and [diffusion tutorial](02_diffusion_rc.ipynb)
introduce the packaged entries. [Input-port geometry and polynomial families](slab_and_cylinder_ports.md)
explains slab sheet impedance, wire normalization and Legendre/Zernike modes.
[Mathematica E–H/A/T self-check](round_wire_maxwell.md) covers the homogeneous round wire;
its scope excludes general 3D FE and shifted-passivity certification.

The ICCG measurements above were recorded before that backend was removed. To verify historical evidence against its original generator, use the source revision recorded with that evidence. The maintained round-wire and gauge scripts generate sparse Cholesky results.

[Real and complex Lanczos shifts](30_lanczos_shift.ipynb) derives the shifted ladder and runs the round-wire, real-projection and wave examples.

[Snapshot order](../research/cln_snapshot_order/README.md) shows when an energy POD basis equals the CLN basis, when it only converges to it, and how Euclid's algorithm fits in.

[Analytic mode ladders](31_mode_ladders.ipynb) covers slab, cylinder and sphere modes, shifted field stages, tile powers, real-axis bounds and finite-element errors in a slab and cylinder.

[Conducting sphere in a uniform field](32_sphere_in_uniform_field.ipynb) covers exterior matching, transient integration and energy balance.

[Bundles of round wires](33_round_wire_bundle.ipynb) covers skin and proximity effects with one ladder per wire and mode, including magnetic wires.

[First stage and inner product](../research/cln_first_stage/README.md) shows which energy product makes a heat conduction circuit physical, and how convection and radiation are connected to it. The [notebook](34_first_stage_and_heat_transfer.ipynb) runs the examples.

The [slab Cauer conversion study](slab_cauer_transform.md) verifies finite full-order equivalence, AC-axis truncation bands and reconstructed J/A/H fields.
