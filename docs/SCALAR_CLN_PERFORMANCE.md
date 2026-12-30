# Scalar CLN performance and memory

In all four cohorts, both A-T routes are faster than every measured V/Phi
route in the latest timing comparison. Original A-T also uses less memory
than every V/Phi route in the latest memory comparison. [Notebook 26](26_compact_cln.ipynb)
is the latest timing study. [Notebook 27](27_whole_memory100.ipynb) is the
latest whole-method memory study. The studies ran on different machines:
timing on an NVIDIA A100, memory on a workstation with a Quadro RTX 5000.

## Latest timing

| Cohort | Original A-T (s) | Condensed A-T | Cached CPU | Compact CPU | Cached mexcuda | Compact mexcuda |
|---|---:|---:|---:|---:|---:|---:|
| p=2, h=3 mm | 1.2055 | 1.1419 | 2.5156 | 2.5011 | 2.1771 | 2.4080 |
| p=3, h=3 mm | 3.3327 | 2.2864 | 5.7522 | 5.4909 | 5.1336 | 4.7663 |
| p=3, h=2 mm | 8.7592 | 6.3413 | 18.5026 | 17.5637 | 14.1726 | 13.1610 |
| p=4, h=3 mm | 8.7001 | 4.5173 | 15.5721 | 13.9335 | 13.7422 | 11.8714 |

Source: [matched timing record](data/compact_cln_timing.json). Compact CPU
and mexcuda share operators within one recursion. At p=2, h=3 mm, compact
mexcuda is 10.6% slower than cached mexcuda and CPU time is nearly unchanged.
Setup and total time improve at p=3/4. Unique additional logical CSR storage
falls by 55.8–57.0%. The separate notebook 26 CPU memory audit was interrupted.
Six console observations survive in the [partial record](data/compact_cln_memory.json).
It provides no complete process-memory comparison.

## Latest memory

| Cohort | Original A-T (MiB) | Condensed A-T | Cached CPU | Compact CPU | Cached mexcuda | Compact mexcuda |
|---|---:|---:|---:|---:|---:|---:|
| p=2, h=3 mm | 163.62 | 144.98 | 186.36 | 171.36 | 2194.21 | 2177.69 |
| p=3, h=3 mm | 211.83 | 174.39 | 373.12 | 296.96 | 2384.60 | 2308.50 |
| p=3, h=2 mm | 295.68 | 305.23 | 858.14 | 629.44 | 2868.70 | 2636.52 |
| p=4, h=3 mm | 316.89 | 285.50 | 926.43 | 660.11 | 2933.57 | 2665.42 |

Source: [fresh-process memory record](data/whole_memory100.json). Compact CPU
reduces sampled peak RSS by 8.1–28.7% relative to cached CPU. Compact mexcuda
reduces it by 0.8–9.1% relative to cached mexcuda.

## Earlier runs

| Change | Within-run result | Notebook | Records |
|---|---|---|---|
| Color and batch element recovery | 1.12–1.66× over the original scalar route | [22](22_batched_scalar_cln.ipynb) | [Timing](data/batched_cln_study.json), [controls](data/batched_curl_controls.json) |
| Assemble in bulk | 1.50–1.80× over colored recovery in the exploratory CPU block | [23](23_bulk_scalar_cln.ipynb) | [CPU](data/bulk_cln_study.json), [CuPy](data/gpu_cln_study.json), [bulk memory](data/bulk_memory_study.json), [MEX memory](data/mexcuda_memory_study.json), [MEX accuracy](data/mexcuda_cln_verify.json) |
| Time the CUDA MEX formally | 1.05–1.26× over bulk CPU | [24](24_mexcuda_timing.ipynb) | [Timing](data/mexcuda_cln_timing.json), [monitor](data/mexcuda_timing_host.json), [startup](data/mexcuda_initialization.json) |
| Cache load and check operators | 1.10–1.20× on CPU and 1.12–1.25× with mexcuda over the respective bulk routes | [25](25_cached_cln.ipynb) | [Timing](data/cached_cln_timing.json), [monitor](data/cached_cln_host.json), [controls](data/cached_cln_controls.json) |

Warmed medians of the two formal runs before notebook 26, in seconds:

| Run | Cohort | Original A-T | Condensed A-T | Bulk CPU | Cached CPU | Bulk mexcuda | Cached mexcuda |
|---|---|---:|---:|---:|---:|---:|---:|
| 24 | p=2, h=3 mm | 1.265 | 0.952 | 2.685 | – | 2.553 | – |
| 24 | p=3, h=3 mm | 3.562 | 2.294 | 6.780 | – | 6.209 | – |
| 24 | p=3, h=2 mm | 8.816 | 6.619 | 22.133 | – | 17.621 | – |
| 24 | p=4, h=3 mm | 8.741 | 4.599 | 17.216 | – | 15.306 | – |
| 25 | p=2, h=3 mm | 1.264 | 1.252 | 2.727 | 2.402 | 2.592 | 2.210 |
| 25 | p=3, h=3 mm | 3.178 | 2.240 | 6.795 | 5.872 | 6.241 | 5.132 |
| 25 | p=3, h=2 mm | 8.960 | 6.625 | 22.265 | 18.499 | 17.752 | 14.223 |
| 25 | p=4, h=3 mm | 8.708 | 4.914 | 17.411 | 15.760 | 15.363 | 13.756 |

The A-T columns differ between runs because each run measured them again.
Use observations from the same block for ratios. Earlier CPU and CuPy blocks
ran before formal idle-system timing and show substantial variability. CuPy
is exploratory and provides no formal performance evidence. The initial
formal mexcuda attempt was interrupted before benchmarking. A completed
attempt was rejected after another GPU job appeared in the monitor. An
earlier shutdown-monitor false positive led to a corrected ownership check.
The accepted rerun passed a fresh idle preflight and foreign-process
monitoring. The preflight used a three-second sample with zero GPU utilization
and at most 5% CPU busy. Monitoring sampled every 30 seconds and tracked PID
and creation time to identify owned processes after their parent exited.
Short intervening jobs and hypervisor contention remain possible.

## Measurement contract

The scope is a simply connected, constant-material internal round wire with
zero shift, curved tetrahedra, geometry order 3, quadrature bonus 8, three
stages and seven fields. Air, material interfaces, cohomology, positive shifts,
nonlinear problems and larger problem scaling require separate evidence.
The historical original A-T runs used ICCG before its removal.

Timing reports the median of three warmed runs, with one first observation
saved separately. Route order reverses on alternate repeats. Each complete
solver timer includes setup, solves, transfers and all physical checks.
Imports, mesh creation, reporting samples, independent cross-route checks
and final teardown are outside this timer. Formal GPU timing used an idle
GPU reference system, four configured NGSolve threads and one thread each
for BLAS and MATLAB compute. Other runtime pools are recorded. Phase times
are nested. The MATLAB bridge remainder includes conversion and other
overheads, and projection clocks include launches and synchronization.

Fresh MATLAB Engine and GPU initialization add a separately measured median
5.501 s (range 5.362–6.453 s). The startup study uses four fresh sessions.
It records the quit acknowledgement and awaits actual process exit before
the next session. Driver and file caches can be warm. Later runs reuse the
startup record, and the whole-method memory record publishes no timings.
Adding the startup median to a warmed median gives a recombined estimate.
Operator conversion and upload count once per T/A setup. The seven per-stage
calls already fall within complete recursion.

The latest memory study uses one fresh Python process per case and a fresh
owned MATLAB session for each mexcuda case. Simultaneous RSS and private
commit are sampled over observed processes at a requested 20 ms cadence
through actual MATLAB exit. The common launcher and unrelated processes
are excluded. Summed working sets can count shared pages twice and sampling
can miss brief spikes. Per-process native lifetime peaks are recorded
separately. Their sum is neither simultaneous nor a bound on unobserved
processes. Device operator allocations cover the persistent MEX operator
sets. Context, library pools and VRAM transients are outside those counts.
Logical CSR storage excludes native graph and allocator overhead. Shared
operator references must be counted once.

The relative gates remain 1e-6 for original scalar and physical residuals
and coefficient and volume-vector parity, 1e-8 for divergence and integrated
curl-field errors, and 1e-10 for local fit. Homogeneous boundary DOFs remain
zero. The memory study checks coefficients, sampled vector RMS and mode
energies against the same-mesh saved A-T reference at 1e-6.
See [scalar equations and scope](SCALAR_CLN.md).

## Colored recovery

The colored recovery engine uses the same element curl operators and local
right inverses as the archived compatible sweep. NGSolve supplies oriented
curved-element operators, free coefficients and physical integration.

For each element, the correction is

    a[free] += C_free^+ (target - C a[element])

The [original scalar route](21_scalar_potential_cln.ipynb) dispatches this operation separately for every
element on every sweep. The colored route greedily colors the element
supports using **free global HCurl coefficients**. Elements within one color
have disjoint writable supports, so their projections commute. Matrices are
packed by shape within each color and applied with batched NumPy contractions.
Colors execute sequentially; boundary coefficients stay fixed at zero.
Grouping is asserted to have unique writable indices before execution.

The execution order changes, so iteration counts and potential gauges can
change. Equality of the reconstructed physical curl, the original scalar and
A-T weak equations, and the full CLN coefficients and vector fields remain
mandatory. This is an iterative local inverse, not a one-pass construction.
There is no assembled global curl matrix, global vector factorization or
A-T fallback. The globally factored physical unknown remains scalar facet
potential. Coloring adds setup and packed local storage; neither is omitted
from total timing.

The detailed numerical results and engineering conclusion are in
[executed notebook 22](22_batched_scalar_cln.ipynb). Previous results are
preserved in [notebook 21](21_scalar_potential_cln.ipynb), including its original
source hashes. The optimized route reuses the original equation implementation
through a temporary recovery-engine adapter. This validation adapter must not
be invoked concurrently with the reference route within one Python process.
Independent processes are unaffected.

The local profiling records capture only part of recovery wall time.
The native controls reject a one-sweep cap and an incompatible
nonzero-divergence field at each tested order. A seeded same-color-order
comparison uses a 1e-12 limit.

## Bulk assembly

`BulkSweep` uses NGSolve's discontinuous wrapper of the same oriented HCurl
space. One native LinearForm assembles every element load. Packed local dual
operators map those loads into the same curl coordinates as the archived
per-element `CalcElementVector` calls. NGSolve continues to own orientation,
Piola maps, curved transformations and quadrature. Twelve independent controls
compare both assembly paths for affine/curved meshes, both boundary roles and
p=2,3,4.

Paired squared norms use vector-valued `Integrate`. The native Integral rule
uses `5 + bonus_intorder`, so bonus 8 is retained as **order 13**, rather than
accidentally using order 8. The controls compare the native paired and original
scalar integrals, including a non-polynomial exponential. See the official
[vector Integrate binding](https://raw.githubusercontent.com/NGSolve/ngsolve/master/comp/python_comp.cpp)
and [Integral quadrature implementation](https://raw.githubusercontent.com/NGSolve/ngsolve/master/comp/postproc.cpp).

The three weak residual loads are assembled in one compound HCurl space.
Cumulative physical fields are added directly in their original discontinuous
HDiv coefficient vectors; no interpolation or changed space is introduced.
This avoids progressively nested coefficient-function expressions. Unpacked
local operator copies are released after packing.

## CUDA route

The standalone CUDA MEX keeps local operators and work buffers on the GPU
across stages. One MEX call executes the complete colored iteration, with a
single device reduction and scalar transfer per convergence check. MATLAB
Engine transfers are explicit. Scalar FE solves, load assembly and integrated
checks remain on CPU; there is no implicit CPU solver fallback.

The MEX registry uses checked uint64 generation handles rather than pointers.
It checks array types, finite values, integer products before indexing,
operator ranges and both write/write and read/write conflicts inside a batch.
Destroy, stale handles and unload/recreate behavior have native controls.
The Engine's scalar uint64 return is explicitly rewrapped as `matlab.uint64`
before it is passed back into the checked MEX boundary.

The MEX artifact is hash-checked. The ten native rejection and lifecycle
controls precede timing. The earlier non-timing campaign retained the native
build and accuracy evidence. The optional CuPy route runs FP64 local kernels
with CPU FE work and raises without CUDA. A smoke run primes the on-disk
kernel cache before its first full observation.

## Cached operators

`validation/cln3d/cached_checks.py` assembles fixed-mesh operators once per
complete recursion: potential-to-scalar-load, flux-to-broken-curl-load,
uncondensed scalar-equation checks, and physical forcing/curl-check operators.
Each subsequent stage uses native NGSolve matrix-vector operations. Reused
scalar solution and norm buffers do not own saved modes: each accumulated
flux and recovered potential retains independent storage.

This speed optimization **adds assembled sparse load/check matrices**,
including a rectangular vector curl-curl validation operator. They are never
factored or solved as a global A-T equation. `global_matrix_assembled=False`
describes the unchanged element recovery; each new physical check explicitly
records `validation_global_vector_operator=True`. This route therefore does
not avoid every global vector matrix, as the element recovery alone does.

The additional operators exchange memory for fewer repeated quadrature
evaluations. Their logical CSR array bytes are reported for both roles;
these exclude native graph/allocator overhead, other FE storage and MATLAB.
They are not whole-process peak memory measurements or a memory advantage.
All added assembly is inside the reported full-run setup and total time.

## Quadrature and acceptance

NGSolve's [symbolic integrators](https://github.com/NGSolve/ngsolve/blob/v6.2.2607/fem/symbolicintegrator.cpp)
select different default integration orders for linear and bilinear forms.
The cached rectangular load/check operators explicitly match the original
LinearForm volume rule, `2 * test FE order + 8`, using NGSolve integration
rules. Uniform tetrahedral spaces are required and checked. Boundary loads
retain their original rule. Integrated divergence and curl-field norms
retain order 13, including direct integration of the vector difference;
no cancellation-prone subtraction of separate energies replaces that check.

Twelve native controls cover flat/curved meshes, orders 2–4 and both boundary
roles. They compare cached scalar loads, broken curl loads, complete physical
check vectors and uncondensed scalar operator application against independent
uncompiled LinearForms and matrix-free application. Repeated updates include
sign/scale changes and clearing previous/forcing fields. The unchanged
original and condensed A-T routes independently verify all seven coefficients
and volume/sample vector fields in every complete benchmark run.

## Compact operators

The compact route shares six identical assembled operators between T and A within one complete recursion: the original uncondensed scalar residual operator, scalar potential load, broken curl load, and three original physical-equation check operators. Before reuse, native element-to-global DOF layouts and dimensions are compared. Boundary masks, scalar trace factorizations, boundary right-hand sides, recovery inverses and coloring remain role-specific.

The scalar potential load is assembled directly into the discontinuous HDiv flux space. Previously its test space was the entire hybrid compound space, whose unused cell/trace rows enlarged the sparse graph. The full compound right-hand side is zeroed and its flux prefix filled explicitly on every update.

The pool belongs to one fixed mesh/order/quadrature run. It retains native spaces and compact layout hashes; it is destroyed between repetitions. Its keys describe fixed integrands inside this workflow, not a general arbitrary-form cache. No global vector equation is solved or factored. Global vector check matrices are still retained and disclosed.

## Reproduction

### Colored recovery

    python validation/batched_cln_study.py --output docs/data/batched_cln_study.json
    python validation/batched_curl_controls.py --output docs/data/batched_curl_controls.json
    python -m validation.cln3d.CLN_VPhi_fast --maxh .003 --order 3 --stages 3 --output result.json
    python validation/validate_batched_cln.py
    python validation/validate_notebooks.py

### Bulk and CUDA build, correctness and memory

```powershell
python validation/build_mexcuda.py --directory mex-build
Copy-Item mex-build/build.json docs/data/mexcuda_build.json
python validation/mexcuda_controls.py --directory mex-build --output docs/data/mexcuda_controls.json
python validation/mexcuda_cln_verify.py --directory mex-build --output docs/data/mexcuda_cln_verify.json
python validation/mexcuda_memory_study.py --directory mex-build --output docs/data/mexcuda_memory_study.json --workers mex-memory-workers
python validation/validate_mexcuda_evidence.py
```

```powershell
python validation/bulk_cln_study.py --output docs/data/bulk_cln_study.json
python validation/bulk_controls.py --output docs/data/bulk_controls.json
# Optional CUDA environment with CuPy; no changes to the native FE runtime.
python validation/gpu_cln_study.py --output docs/data/gpu_cln_study.json
python validation/bulk_memory_study.py --gpu --output docs/data/bulk_memory_study.json --directory memory-workers
python validation/validate_bulk_cln.py
```

Use separate idle timing and memory runs with caller-owned TaskManager.
Use the original, hash-checked MEX binary with the native runtime. Timing
records preserve the runtime and source identities. The CUDA MEX binary stays
in the external build directory. The source is
[the CUDA projection implementation](../validation/cln3d/mexcuda/colored_projection.cu).

### Formal CUDA timing and startup

```powershell
python validation/mexcuda_controls.py --directory mex-build --output controls.json
python validation/mexcuda_host_timing.py --directory mex-build --output host-timing.json
python validation/mexcuda_initialization.py --directory mex-build --output initialization.json
python validation/validate_mexcuda_timing.py
```

The wrapper saves `formal.json` and an operational log in the MEX directory.
The portable validator reads the corresponding timing, host, control and
initialization records under `docs/data/`.

### Cached operators

```text
python validation/cached_host_timing.py --directory <built-mex-directory> --output <host-result.json>
python validation/cached_controls.py --output <control-result.json>
python validation/validate_cached_cln.py
```

### Compact operators and whole-method memory

    python validation/compact_controls.py --output <control-result.json>
    python validation/compact_host_timing.py --directory <built-mex-directory> --output <host-result.json>
    python validation/validate_compact_cln.py
    python validation/whole_memory100.py --directory <built-mex-directory> --workers <worker-directory> --output <result-json>
    python validation/validate_whole_memory100.py

The compact timing wrapper invokes `validation/compact_cln_study.py`.
The separate CPU memory producer is `validation/compact_memory_study.py`.
For supported options use each producer's `--help`.
