# Notebook reading guide

## Read these three first

1. [Expansion points and energy](01_expansion_and_energy.ipynb): how the circuit elements and the AC error of a round wire change with the expansion point.
2. [Expansion points as shifts of Lanczos](30_lanczos_shift.ipynb): the ladder as a Lanczos process, for real and complex expansion points.
3. [Verified Cauer ladder for a square prism](28_square_cauer_verified.ipynb): 100 stages with rigorous error bounds, computed independently in Python and Mathematica.

If CLN is new to you, read [What is CLN?](00_what_is_cln.ipynb) before them.

The [accuracy evidence guide](ACCURACY_REVIEW.md) explains how to read the accuracy plots and formulation comparisons. For energy-based POD itself, see [radia-mcp](https://github.com/ksugahar/Radia/tree/main/packages/radia-mcp).

Saved notebook outputs are available for reading. To run a notebook, use a checkout with the CLN package, NumPy, Matplotlib and IPython; the last column lists what else is needed. Notebooks 06–08 and 10–27 read saved records. For them the column names what is needed to compute these records again. Historical ICCG results use the source revision recorded with the evidence.

## Introduction and tutorials

| Page | What it answers | Needs to rerun |
|---|---|---|
| [What is CLN? Representing electromagnetic fields with a meaningful small circuit](00_what_is_cln.ipynb) | Skin effect, energy integrals and the circuit interpretation. | NumPy, Matplotlib, mpmath |
| [Round-wire CLN: elements, expansion point, and circuit export](01_round_wire.ipynb) | Run the packaged round-wire solver. | CLN package, NumPy and the packaged solver dependencies |
| [Diffusion CLN: a uniformly heated disk](02_diffusion_rc.ipynb) | Build a diffusion RC ladder with the packaged API. | CLN package, Netgen/NGSolve, NumPy, SciPy |
| [Expansion points and energy: interpreting CLN correctly](01_expansion_and_energy.ipynb) | See how the expansion point changes circuit elements and AC error. | NumPy, Matplotlib, mpmath |

## Theory, ports and circuit export

| Page | What it answers | Needs to rerun |
|---|---|---|
| [Expansion points as shifts of Lanczos](30_lanczos_shift.ipynb) | Derive real and complex shifts as Lanczos shifts. | NumPy, Matplotlib |
| [Termination, CLN1/CLN2 conversion, and tile representations](04_termination_conversion_tiles.ipynb) | Explain termination inversion, conversion and circuit tiles. | Mathematica record, Matplotlib |
| [Foster–Cauer conversion and error](09_foster_cauer_conversion_error.ipynb) | Check exact Foster–Cauer conversion and truncation error. | Mathematica record, NumPy, Matplotlib |
| [Input ports, boundary lifts and passivity](16_input_ports_and_passivity.ipynb) | Explain matched ports, boundary lifts and finite synthesis caveats. | Stored symbolic record and Python |
| [Input ports, boundary lifts and passivity](INPUT_PORTS_AND_PASSIVITY.md) | Derive the port and passivity identities. | Exact reference records |
| [Expansion-point implementation and verification](expansion_point_validation.md) | Explain real shifts, solver selection and residual checks. | NGSolve, Radia, SciPy |
| [Slab and cylinder modes: geometry, ports and polynomial families](slab_and_cylinder_ports.md) | Explain slab and wire normalization and polynomial modes. | Derivation |
| [Importing a reduced CLN into LTspice and Simulink](ltspice_simulink.md) | Export shifted models with the correct port convention. | Target circuit simulator |
| [Energy-based POD and Cauer ladders](ENERGY_POD_CLN_EQUIVALENCE.md) | Identify when energy POD and CLN give the same model. | Derivation |
| [Snapshot order](../research/cln_snapshot_order/README.md) | Explain when snapshot order gives the CLN basis. | See research commands |
| [Type1: the same circuit from A and T](type1_same_circuit.ipynb) | Derive the circuit with separate electric and magnetic FE spaces. | Python, Mathematica, NGSolve |
| [Type2: why A and T give the same circuit](type2_same_circuit.ipynb) | Derive the same four elements using the Type2 fields. | Python, Mathematica |

## Three-dimensional fields and boundaries

| Page | What it answers | Needs to rerun |
|---|---|---|
| [A–φ, T–Ω, A–T, three dimensions, gauges, and boundary conditions](02_formulations_gauge_boundary.ipynb) | Explain A–φ, T–Ω and A–T gauges and boundary data. | Mathematica record |
| [CLN from a 3D circular wire: A–φ, T–Ω, and A–T](06_3d_round_wire.ipynb) | Compare initial internal-wire stages at zero shift. | NGSolve, Radia, SciPy |
| [General 3D terminal-port CLN](12_general_3d_cln.ipynb) | Check notched-conductor terminal recursions and h/p effects. | NGSolve, Radia, SciPy |
| [Physical 3D CLN including air and a defined return](13_general_3d_air.ipynb) | Test an enclosed port, air refinement and a coaxial oracle. | NGSolve, Radia, SciPy, Mathematica |
| [Surface modes inside the physical CLN](14_surface_modes_cln.ipynb) | Test physical air condensation with nested Steklov traces. | NGSolve, Radia, SciPy |
| [Air topology in a physical T–Ω CLN](15_air_cohomology_cln.ipynb) | Check air generators and changed cohomology representatives. | NGSolve, Radia, NumPy; mpmath also to run the notebook |
| [Coil-driven Type1 CLN on a conducting washer](16_coil_washer_type1.ipynb) | Test the washer on the same mesh. The high-order result differs from refined 2D by −5.62% in inductance and +24.0% in 1 MHz loss. | NGSolve, Radia, SciPy |
| [Initial finite-element fields and CLN states](initial_fields.md) | Explain how boundary conditions define initial fields. | Derivation |
| [Physical excitation, field recursion, and circuit elements](CLN_FIELD_RECURSION.md) | Explain field normalization, storage and diagnostics. | Derivation |
| [Conducting sphere in a uniform field](32_sphere_in_uniform_field.ipynb) | Match the conducting sphere to the exterior and check energy balance. | NumPy, SciPy, Matplotlib |
| [Bundles of round wires](33_round_wire_bundle.ipynb) | Model skin and proximity effects with wire and mode ladders. | NumPy, SciPy, Matplotlib |

## Nonlinear and multiport

| Page | What it answers | Needs to rerun |
|---|---|---|
| [Nonlinear CLN, FP-CLN, and surface modes](03_nonlinear_fp_surface_modes.ipynb) | Separate fixed-point convergence from nonlinear model error. | NumPy, Matplotlib |
| [Multiport CLN: circuits with coupling](05_multiport.ipynb) | Explain port work, coupling and reciprocity. | NumPy |
| [CLN plus surface modes versus Foster: separating DC constraints from target bandwidth](07_surface_hybrid_foster.ipynb) | Compare band and DC factors and nonlinear surface enrichment. | NGSolve, SciPy, mpmath |
| [CLN, boundary-response enrichment, POD, and Foster with the same physical excitation](08_3d_surface_pod_foster.ipynb) | Compare CLN, POD and Foster on common excitation. | NGSolve, SciPy |
| [Resolving higher stages and comparing bases fairly](10_research_followup.ipynb) | Check held-out nonlinear amplitudes, refinement and same-grid fits. | NGSolve, SciPy |

## Heat and diffusion

| Page | What it answers | Needs to rerun |
|---|---|---|
| [First stage and heat transfer](34_first_stage_and_heat_transfer.ipynb) | Choose the first-stage inner product and model convection and radiation. | NumPy, SciPy, Matplotlib |
| [First stage and inner product](../research/cln_first_stage/README.md) | Derive physical heat conduction circuits from energy products. | See research commands |
| [Energy-based physical CLN for diffusion](physical_diffusion_cln.md) | Derive ladders from the physical diffusion equation. | Derivation |
| [Analytic Cauer ladders for slabs, cylinders and spheres](31_mode_ladders.ipynb) | Compare analytic slab, cylinder and sphere ladders and FE errors. | NumPy, SciPy, mpmath, Matplotlib |
| [Slab E-mode: finite Cauer conversion and AC-axis accuracy](slab_cauer_transform.md) | Check full-order conversion and reconstructed slab fields. | Python numerical stack |

## Accuracy and formulation comparison

| Page | What it answers | Needs to rerun |
|---|---|---|
| [Reading accuracy claims and formulation comparisons](ACCURACY_REVIEW.md) | Find the evidence and limits for each accuracy claim. | Linked validators |
| [Why the formulation ranking changes](17_formulation_ranking.ipynb) | Compare matched orders, coefficient windows and shifted pencils. | NGSolve, Radia, SciPy |
| [TEAM 28: physical CLN and same-mesh FEM levitation force](11_team28_force.ipynb) | Compare coil force and equilibrium against same-mesh full FEM. | NGSolve, SciPy, Mathematica for symbolic regeneration |
| [Round-wire Maxwell modes in Mathematica](round_wire_maxwell.md) | Check analytic round-wire E–H, A and T fields. | Mathematica |
| [Verified Cauer ladder for a square prism](28_square_cauer_verified.ipynb) | Verify enclosures for the 100-stage prism ladder. | python-flint, Matplotlib and the saved Mathematica record |

## Element recovery and speed

| Page | What it answers | Needs to rerun |
|---|---|---|
| [Compatible high-order element curl recovery](COMPATIBLE_ELEMENT_RECOVERY.md) | Derive compatible iterative recovery and its checks. | Derivation |
| [V/Phi CLN with compatible high-order local recovery](SCALAR_CLN.md) | Derive the scalar trace and local vector reconstruction. | Derivation |
| [Scalar CLN performance and memory](SCALAR_CLN_PERFORMANCE.md) | Compare matched timing and sampled whole-method memory. | See grouped reproduction commands |
| [High-order element-by-element curl recovery](18_element_curl_recovery.ipynb) | Check high-order local curl recovery against global controls. | NGSolve, SciPy |
| [Full A-T CLN with element-local recovery](19_element_cln_integration.ipynb) | Compare full A-T recursion with trace and local recovery. | NGSolve, Radia, SciPy |
| [20. Compatible element recovery beyond one pass](20_compatible_element_recovery.ipynb) | Test compatible iterative recovery and incompatible-field controls. | NGSolve, SciPy |
| [21. V/Phi scalar CLN with compatible high-order recovery](21_scalar_potential_cln.ipynb) | Check full scalar V/Phi recursion and nodal incompatibility. | NGSolve, Radia, SciPy |
| [22. Colored local recovery inside scalar V/Phi CLN](22_batched_scalar_cln.ipynb) | Measure colored recovery and retain profiling and rejection controls. | NGSolve, Radia, SciPy |
| [Bulk scalar CLN, memory and actual CUDA](23_bulk_scalar_cln.ipynb) | Test bulk FE assembly, CUDA local recovery and early memory results. | NGSolve, Radia, MATLAB/CUDA for mexcuda |
| [Formal mexcuda versus A-T timing](24_mexcuda_timing.ipynb) | Measure formal full-recursion and separate startup times. | NGSolve, Radia, MATLAB/CUDA |
| [Reusing CPU assembly and check operators through the full CLN](25_cached_cln.ipynb) | Measure repeated load and residual checks with cached operators. | NGSolve, Radia, MATLAB/CUDA |
| [Reduce full-CLN setup and retained sparse operators](26_compact_cln.ipynb) | Measure shared operators and document the interrupted memory audit. | NGSolve, Radia, MATLAB/CUDA |
| [Whole-method memory, with saved GPU timing](27_whole_memory100.ipynb) | Compare fresh-process whole-method memory across six routes. | NGSolve, Radia, MATLAB/CUDA |

## Verification, review and policy

| Page | What it answers | Needs to rerun |
|---|---|---|
| [Notebook reading guide](README.md) | Find each page and its reproduction requirements. | None |
| [Reciprocal review status](REVIEW_STATUS.md) | Find accepted scope, open work and dated review evidence. | Linked records |
| [Repository policy (CLN-mcp)](REPOSITORY_POLICY.md) | Check source, evidence and publication rules. | Policy lint |
| [P10 status](P10_STATUS.md) | Find paired implementations and their acceptance evidence. | Linked paired validators |
| [P10 paired implementations](29_p10_paired_implementations.ipynb) | Read the paired implementation results and mutation checks. | pytest; stored Python and Mathematica records |
