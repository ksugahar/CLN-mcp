# Reading accuracy claims and formulation comparisons

This guide connects the AC-axis questions to existing reproducible evidence.
It does not infer polynomial order, normalization or termination from a plot.

The [matched formulation study](17_formulation_ranking.ipynb) now traces the
public baseline plot to its producer: order 1, zero shift, maximum error of
R0/L1/R2. It then varies order, coefficient window and real shift separately
on shared 3D meshes. A-T is better for the tested deeper-element and positive-
shift comparisons, while A-phi wins the baseline first-three-element metric.
Neither is a universal ranking of fields, terminal impedance or cost.

[High-order local recovery](18_element_curl_recovery.ipynb) separately tests the
element-by-element part of vector-potential reconstruction at p=2/3. The
global scalar corrections and full CLN integration are distinct gates.
[The integrated A-T study](19_element_cln_integration.ipynb) now verifies
trace/local recovery in the full zero-shift CLN and records the failed direct
one-pass extension on the actual curved mesh.

| Question | Evidence | What remains unresolved |
|---|---|---|
| Does a visually good real/imaginary response imply 1% accuracy? | [Expansion notebook](01_expansion_and_energy.ipynb), [AC producer](../validation/ac_axis_study.py), [recorded samples](data/ac_axis_study.json), [independent evaluator](../validation/validate_ac_axis.py) | Continuous crossing locations between samples; reproduction of a published figure with its precise original conditions |
| Does a higher expansion point improve the whole band? | The same AC study compares real shifts, six/seven-element Type2 terminations, Type1 and a separately labeled DC-preserving rational control | Universal bandwidth or monotonic convergence across element count; the rational control is not a field-derived circuit |
| Is A-T always more accurate than A-Phi or T-Omega? | [3D circular wire](06_3d_round_wire.ipynb), [general conductor](12_general_3d_cln.ipynb), [air cohomology](15_air_cohomology_cln.ipynb) | A universal ranking; unresolved high-frequency layers and deep-element gaps prevent that conclusion |
| Was the plotted calculation p=1? | Each producer and recorded cohort identifies its own spaces/order | The order of an unidentified screenshot; mixed spaces need the order of every unknown |

## Keep the error definitions attached to the plots

Complex impedance error is `abs(Zred-Zref)/abs(Zref)`. Complex admittance
error is `abs(Yred-Yref)/abs(Yref)`. They differ even when Y=1/Z:

    eY = eZ / abs(Zred/Zref).

The AC validator checks this reciprocal identity for Type2. A plot of Re Y
and Im Y, a magnitude plot, a phase plot and a complex relative error plot
answer different questions. Report component errors separately, and use an
absolute error near a zero of the reference component. State the phasor
convention: the stored round-wire admittance has negative imaginary part;
the log plot shows -Im Y.

For a field-generated ladder distinguish:

1. Reduction error: ladder versus its own same-mesh direct solution.
2. Discretization error: direct solution versus the analytic or refined reference.
3. Element error: each R/L value versus its corresponding oracle.

These relative errors have different denominators and cannot simply be added.
Agreement between two formulations or two expansion points is not accuracy
against an independent reference. Internal field agreement and terminal
impedance agreement must also be assessed separately.

## Expansion point, termination and sampled bandwidth

Here s0 is real and nonnegative, q=s-s0, and AC evaluation uses s=j*omega.
The label f0=s0/(2*pi) is a scale convention, not interpolation on the AC
axis. For the round wire, z=tau*s and tau=mu*sigma*a^2; report both physical
parameters and the normalized axis before comparing curves.

A higher real shift can improve high-frequency accuracy while sacrificing
low-frequency accuracy. Six and seven elements do not have the same terminal
branch. Fix ladder type, count and termination before comparing shifts.
Positive elements in q alone do not prove passivity in physical s.

`one_percent_intervals_hz` in the AC JSON contains connected passing intervals
on 601 samples between 10 Hz and 10 MHz. These are sampled endpoints, not
certified continuous bands or interpolated crossings. An interval touching
the sweep boundary is clipped. The producer independently checks continued
fractions against Taylor Pade approximants; it does not digitize a paper's
figure or establish equivalence of every circuit called a T method.

For the recorded Type2 wire (radius 5 mm, sigma=5.8e7 S/m, mu=mu0),
the sampled admittance bands illustrate the termination effect:

| f0 [Hz] | Six elements: <=1% interval [Hz] | Seven elements: <=1% interval [Hz] |
|---|---|---|
| 1,000 | 10–4,897.8 | 10–8,128.3 |
| 10,000 | 7,413.1–12,882.5 | 3,548.1–25,704.0 |
| 100,000 | No passing samples | 39,810.7–245,470.9 |

These values summarize the stored JSON, not the unidentified screenshot.

## Required conditions for a formulation comparison

Record geometry, material data, excitation and port normalization, boundary
conditions, expansion point, ladder type, element count, termination, FE
space/order of each unknown, curved geometry order, quadrature, mesh counts,
skin-depth resolution, backend and true residual. Compare the same physical
field component at the same points. Perform mesh and order refinement before
attributing a difference to the formulation itself.

The [review status](REVIEW_STATUS.md) distinguishes scientific acceptance from
continuum accuracy, publication and dependency migration. In particular,
same-mesh acceptance does not close the C2 loss-convergence or independent
full T-Omega checks. A formulation ranking must retain these limitations.

## Reproduce the existing AC evidence

With numpy and mpmath installed, from the repository root:

    python validation/ac_axis_study.py
    python validation/validate_ac_axis.py
    python tools/policy_lint.py

The first command regenerates the recorded JSON. The validator checks producer
hashes, ladder evaluation, reciprocal/component errors and sampled intervals,
and rejects a corrupted terminal element. Reading the saved notebook needs
no solver rerun. Native FE reproduction has separate dependencies documented
in the notebook reading guide.

[Compatible iterative element recovery](20_compatible_element_recovery.ipynb)
extends the full CLN integration with shared-DOF correction and checked
convergence. The causal controls show that curvature is not necessary for the
old one-pass failure. This is a physical representation-parity study, separate
from the formulation accuracy ranking; the global A-T trace solve remains.

[V/Phi scalar CLN](21_scalar_potential_cln.ipynb) subsequently replaces that
global physical vector solve, using a compatible hybrid-mixed discretization
of the scalar Poisson equations. It preserves the original A-T recursion as
an independent reference and tests full-stage coefficient/field parity and
original physical equation residuals. This replacement is separate from the
A-T versus A-phi/T-Omega accuracy ranking and has no presumed speed advantage.

[Colored scalar recovery](22_batched_scalar_cln.ipynb) preserves full-stage A-T parity (coefficient 1.212e-10, volume field 5.350e-09, recovered physical residual 4.200e-10) while measuring the local-inverse speedup separately from total A-T comparison. The optimized scalar route remains slower than A-T in the four saved cohorts.

### Bulk assembly and mexcuda validation (2026-10-11)

[Notebook 23](23_bulk_scalar_cln.ipynb) and [implementation/evidence](BULK_SCALAR_CLN.md) preserve quadrature order 13 and all scalar, curl, boundary and original physical residual gates. Bulk broken-space assembly and compound checks pass twelve native equivalence controls. The historical LAB block measures a 1.50–1.80x full-recursion improvement over colored recovery, with substantial timing variation; A-T remains faster in that block.

The selected GPU route is mexcuda. Four cohorts (p=2/3/4, curved meshes, three stages) pass complete coefficient and volume-field parity: maximum relative differences 1.21171e-10 and 5.34719e-09. Ten native input/lifecycle rejection controls pass. The standalone CUDA kernel uses checked handles, persistent operators, and a device fit reduction; FE assembly and scalar solves remain on CPU.

Whole-method memory is not automatically reduced by local recovery. At higher orders the CPU scalar route exceeds A-T memory in these cases. With the separate MATLAB process included, sampled simultaneous mexcuda working sets are approximately 2.0–2.4 GiB. Native per-process peaks and sampling limitations are saved separately.

The upgraded 100 host is authorized for CI, tests and numerical/memory validation. Formal performance measurements require an otherwise idle mdx. The current mdx is busy and lacks an NVIDIA runtime, so formal mexcuda speed remains unverified; the saved accuracy runs intentionally contain no timing claims. CuPy and earlier LAB timing data are exploratory evidence only. These results are Codex self-review, not independent scientific acceptance.

### Formal mexcuda timing on NGSolve (2026-10-11)

[Notebook 24](24_mexcuda_timing.ipynb) and [the timing contract](MEXCUDA_TIMING.md) close the earlier pending GPU performance question on the idle mdx GPU machine reached as NGSolve. All 64 matched full calculations pass, including 112 mexcuda local steps, with zero foreign compute jobs in the accepted monitor. Original A-T warmed medians are 1.265/3.562/8.816/8.741 s across p=2 h=3 mm, p=3 h=3 mm, p=3 h=2 mm and p=4 h=3 mm; mexcuda medians are 2.553/6.209/17.621/15.306 s. GPU local recovery improves the CPU bulk scalar route by 1.05–1.26x but remains 1.74–2.02x slower than original A-T for complete recursion. Condensed A-T is faster still.

Fresh MATLAB configuration/GPU initialization adds a median 5.501 s, separately measured in four fresh sessions; actual process exit is awaited between sessions. Setup and all operator/stage transfers, bridge calls and physical checks are included in the recursion measurements; nested times are not double-counted. First observations, warmed ranges, amortization estimates and exclusions are explicit. Maximum coefficient/volume-vector differences are 1.21173e-10/5.34785e-09 and recovered original-equation residual 4.19971e-10. This is same-mesh parity and scoped performance evidence, not a universal accuracy/cost ranking or independent scientific acceptance. Runtime uses the released Radia 5.2.3 wheel and hash-identified CLN repository sources; no new package release is implied.

### CPU load and physical-check operator reuse (2026-10-11)

[Notebook 25](25_cached_cln.ipynb) and [the implementation contract](CACHED_CLN.md) record 96 matched complete recursions on the otherwise idle NGSolve mdx GPU machine, with no foreign compute jobs. Within-run operator reuse improves CPU bulk by 1.10–1.20x and previous mexcuda by 1.12–1.25x, including setup and all unchanged precision gates. Optimized mexcuda remains 1.58–1.75x slower than original A-T. Maximum coefficient/volume-vector differences are 1.21172e-10/5.34967e-09, and recovered original physical residual is 4.19972e-10.

The new route adds 27.69–476.69 MiB of logical CSR load/check arrays, including a global rectangular curl-curl validation operator, without a global vector solve or factorization. It trades extra sparse storage and setup for cheaper repeated checks; this does not preserve the earlier no-global-vector-matrix property or establish a memory advantage. Native flat/curved, p=2–4 controls check independent uncompiled load/residual vectors at the original integration rules. Source hashes, raw timings, ranges and host isolation remain in saved JSON. This is Codex self-review and same-mesh timing evidence, not independent scientific acceptance.

The 102-session handoff's C2 independent T–Omega verification, loss FEM convergence and F2/Radia API migration remain open. This optimization does not close them or publish a new package release.

### Compact within-run operators (2026-10-11)

[Notebook 26](26_compact_cln.ipynb) and [the contract](COMPACT_CLN.md) retain 96 accepted matched complete recursions on idle NGSolve, with zero monitored foreign compute jobs. Sharing identical T/A matrices and narrowing the scalar-load test space reduce extra logical CSR arrays by 55.8–57.0% (27.69–476.69 MiB to 11.90–210.57 MiB). For p=3/4, CPU setup decreases 7.6–16.9%, mexcuda setup 9.2–16.7%, and complete mexcuda time decreases 7.1–13.6%. At p=2, CPU time is nearly unchanged and mexcuda increases 10.6%; this is a measured tradeoff, not a uniform speedup. Original and condensed A-T remain faster in every cohort. Maximum coefficient/volume-vector differences are 1.21167e-10/5.34999e-9; all original accuracy gates and independent native load/residual controls pass.

The user shut down the metered VM after formal timing completed, during the separate native memory audit. Six console peak observations are retained as partial evidence; complete process-memory superiority is unverified. Full worker records, raw logs and job-owned scratch recovery/cleanup await the next user-started VM session. Formal timing, host-isolation and precision-control JSON are fully recovered. C2 independent T–Omega, loss FEM convergence and F2/Radia API migration remain open. This is Codex self-review, not independent scientific acceptance.

### Whole-method memory completed on 100 (2026-10-11)

[Notebook 27](27_whole_memory100.ipynb) and [the memory contract](WHOLE_MEMORY100.md) complete 24 fresh-process full-CLN memory/accuracy cases on 100 (Windows reference system). MATLAB startup, observed owned descendants and actual session exit are included in requested 20 ms process-family RSS/private sampling; native per-process lifetime peaks are separate. Existing user sessions remain untouched. All original precision gates pass, with same-mesh seven-mode samples/energies checked against the saved mdx A-T reference. Six corruptions reject residual, field, memory, ownership, accidental timing and source-identity errors.

Compared with previous cached V/Phi, compact CPU simultaneous sampled peak RSS falls 8.1–28.7%, and compact mexcuda 0.8–9.1%. Compact CPU uses 171–660 MiB versus original A-T 164–317 MiB: original A-T is lower in every cohort. Compact mexcuda uses 2,178–2,665 MiB including owned MATLAB processes. Extra CSR arrays still fall 55.8–57.0%, but whole-method memory savings are smaller. Local projection arrays, scalar factors and runtime overhead remain; element-local recovery alone does not establish a global memory advantage. Known owned GPU operator bytes are separate from unmeasured whole-device VRAM peak.

Time comparisons exclusively reuse the accepted, unchanged mdx NGSolve JSON. No 100-host speed measurements are published. The interrupted mdx audit remains historical; remote raw-log recovery and scratch cleanup still await the next user-started VM session. C2 independent T–Omega, loss FEM convergence and F2/Radia API migration remain open. This is Codex self-review, not independent scientific acceptance.
