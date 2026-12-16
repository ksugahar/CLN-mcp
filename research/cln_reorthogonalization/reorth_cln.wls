#!/usr/bin/env wolframscript
(* Reproduce the exact identities and both numerical scans. *)
audit = 10^-8;
stages = Range[5, 40, 5];
here = DirectoryName[ExpandFileName[$InputFileName]];
stepMatrix[n_] := IdentityMatrix[n] - DiagonalMatrix[ConstantArray[1, n - 1], 1];
first[n_] := UnitVector[n, 1];
jacobi[a_, b_] := DiagonalMatrix[a] + DiagonalMatrix[b, 1] + DiagonalMatrix[b, -1];

elements[t_, c0_] := Module[{n = Length[t], d, r, c, beta, i},
  r = {c0}; c = {}; d = t[[1, 1]];
  Do[
    If[!TrueQ[d > 0 && Last[r] > 0],
      Return[<|"failed_stage" -> i, "pivot" -> d, "resistance" -> Last[r]|>, Module]];
    AppendTo[c, d/Last[r]];
    If[i < n,
      beta = t[[i, i + 1]];
      AppendTo[r, Last[r] (beta/d)^2];
      d = t[[i + 1, i + 1]] - beta^2/d],
    {i, n}];
  <|"R" -> r, "C" -> c|>
];

evenModes[q_, r_] := q . DiagonalMatrix[(-1)^Range[0, Length[r] - 1]/Sqrt[r]];
oddModes[e_] := Transpose[Accumulate[Transpose[e]]];
capacity[c_] := With[{b = stepMatrix[Length[c]]}, Transpose[b] . DiagonalMatrix[c] . b];
transfer[k_, m_, b_, ss_] := (b . LinearSolve[k + # m, b] &) /@ ss;
fraction[r_, c_, s_] := Fold[1/(1/#2[[1]] + 1/(1/(s #2[[2]]) + #1)) &,
  0, Reverse[Transpose[{r, c}]]];

symbolic[n_] := Module[{t, c0 = 7/3, l, r, c, e, h, b, g, m, s, port},
  t = jacobi[Range[4, n + 3]/3, Range[n - 1]/(2 n)];
  l = elements[t, c0]; {r, c} = Lookup[l, {"R", "C"}];
  e = evenModes[IdentityMatrix[n], r]; h = oddModes[e]; b = stepMatrix[n];
  g = DiagonalMatrix[1/r]; m = capacity[c]; port = first[n];
  <|"stages" -> n, "passed" -> And[
    Min[Join[r, c]] > 0,
    Simplify[e . Inverse[e] == IdentityMatrix[n]],
    Simplify[h . b == e],
    Simplify[Transpose[e] . e == g],
    Simplify[Transpose[e] . t . e == m],
    Simplify[Transpose[h] . t . h == DiagonalMatrix[c]],
    Simplify[Sqrt[c0] Transpose[e] . port == port],
    TrueQ[FullSimplify[fraction[r, c, s] - c0 LinearSolve[IdentityMatrix[n] + s t, port][[1]]] == 0]
  ]|>
];

scaled[actual_, expected_] := With[{roots = Sqrt[Diagonal[expected]]},
  Max[Abs[(actual - expected)/Outer[Times, roots, roots]]]];
certificate[k_, m_, b_, e_, h_, r_, c_] := <|
  "dissipation_orthogonality" -> scaled[Transpose[e] . k . e, DiagonalMatrix[1/r]],
  "capacity_orthogonality" -> scaled[Transpose[h] . m . h, DiagonalMatrix[c]],
  "field_circuit_storage" -> scaled[Transpose[e] . m . e, capacity[c]],
  "collocated_port" -> Max[Abs[Transpose[e] . b - first[Length[r]]]]
|>;

physical[k_, m_, b_, n_] := Module[{solve = LinearSolve[k], q = b, h = 0 b,
  qscale = Norm[b], r = {}, c = {}, even = {}, odd = {}, t, ri, e, ci, update},
  Do[
    If[Norm[q] <= 10^-13 qscale, Break[]];
    t = solve[q]; ri = t . (k . t); e = t/ri;
    h = h + e; ci = h . (m . h);
    AppendTo[r, ri]; AppendTo[c, ci]; AppendTo[even, e]; AppendTo[odd, h];
    update = m . h/ci; q -= update; qscale = Max[qscale, Norm[update]],
    {n}];
  {r, c, Transpose[even], Transpose[odd]}
];

lanczos[k_, m_, b_, n_, reorth_] := Module[{u, uinv, a, x, c0, q, previous, w,
  basis = {}, alphas = {}, betas = {}, alpha, beta = 0, threshold, j},
  u = CholeskyDecomposition[k]; uinv = LinearSolve[u, IdentityMatrix[Length[k]]];
  a = Transpose[uinv] . m . uinv; a = (a + Transpose[a])/2;
  x = Transpose[uinv] . b; c0 = x . x; q = x/Sqrt[c0]; previous = 0 q;
  threshold = If[MachineNumberQ[k[[1, 1]]], 10 $MachineEpsilon,
    10^(10 - Floor[Precision[k[[1, 1]]]])] Norm[a, Infinity];
  Do[
    AppendTo[basis, q];
    w = a . q - beta previous;
    alpha = q . w; AppendTo[alphas, alpha]; w -= alpha q;
    If[reorth, Do[Do[w -= (p . w) p, {p, basis}], {2}]];
    beta = Norm[w];
    If[beta <= threshold || j == n, Break[]];
    AppendTo[betas, beta]; previous = q; q = w/beta,
    {j, n}];
  {jacobi[alphas, betas], c0, uinv . Transpose[basis]}
];

(* Adjacent Ritz gaps, counted once per gap. This global scale also counts
   distinct small eigenvalues, so the local-scale diagnostic is recorded too. *)
ghosts[t_] := Module[{v = Sort[Eigenvalues[t]], gaps, local},
  gaps = Differences[v];
  local = MapThread[Max[Abs[#1], Abs[#2]] &, {Most[v], Rest[v]}];
  <|"close_ritz_pairs_global" -> Count[gaps, x_ /; x < 10^-6 Max[Abs[v]]],
    "local_ghost_count" -> Count[gaps - 10^-6 local, x_ /; x < 0]|>
];
relative[z_, ref_] := Max[Abs[(z - ref)/ref]];
record[k_, m_, b_, r_, c_, e_, h_, t_, ss_, reference_, fe_, invert_] :=
 Module[{n = Length[r], res, z},
  res = certificate[k, m, b, e, h, r, c];
  z = transfer[DiagonalMatrix[1/r], capacity[c], first[n], ss];
  If[invert, z = 1/z];
  Join[<|"stages" -> n, "min_element" -> Min[Join[r, c]],
    "max_relative_error" -> relative[z, reference],
    "max_relative_error_vs_fe" -> relative[z, fe],
    "certificate_passed" -> (Max[Values[res]] <= audit), "residuals" -> res|>, ghosts[t]]
];

physicalRecord[k_, m_, b_, fit_, n_, ss_, reference_, fe_, invert_] :=
 Module[{r, c, e, h, nRaw, take, g, raw, kept},
  {r, c, e, h} = fit; nRaw = Min[n, Length[r]];
  take[j_] := Module[{rr = Take[r, j], cc = Take[c, j]},
    g = DiagonalMatrix[Sqrt[rr]];
    record[k, m, b, rr, cc, e[[All, ;; j]], h[[All, ;; j]], g . capacity[cc] . g,
      ss, reference, fe, invert]];
  raw = take[nRaw]; kept = raw;
  While[!kept["certificate_passed"] && kept["stages"] > 1, kept = take[kept["stages"] - 1]];
  <|"requested_stages" -> n, "candidate" -> raw, "retained" -> kept|>
];

lanczosRecord[k_, m_, b_, fit_, n_, ss_, reference_, fe_, invert_] :=
 Module[{t, c0, q, j, rc, r, c, e},
  {t, c0, q} = fit; j = Min[n, Length[t]];
  t = t[[;; j, ;; j]]; q = q[[All, ;; j]];
  rc = elements[t, c0];
  If[KeyExistsQ[rc, "failed_stage"],
    Return[Join[<|"requested_stages" -> n, "stages" -> j|>, ghosts[t], rc]]];
  {r, c} = Lookup[rc, {"R", "C"}]; e = evenModes[q, r];
  Join[<|"requested_stages" -> n|>,
    record[k, m, b, r, c, e, oddModes[e], t, ss, reference, fe, invert]]
];

scan[k_, m_, b_, ss_, analytic_: None] :=
 Module[{fe, reference, invert, physicalFit, plain, reorth, timings, rows},
  invert = analytic =!= None;
  fe = transfer[k, m, b, ss]; If[invert, fe = 1/fe];
  reference = If[invert, analytic, fe];
  timings = <|
    "physical" -> First[AbsoluteTiming[physicalFit = physical[k, m, b, Max[stages]]]],
    "lanczos" -> First[AbsoluteTiming[plain = lanczos[k, m, b, Max[stages], False]]],
    "reorthogonalized" -> First[AbsoluteTiming[reorth = lanczos[k, m, b, Max[stages], True]]]|>;
  rows = <|
    "physical" -> (physicalRecord[k, m, b, physicalFit, #, ss, reference, fe, invert] & /@ stages),
    "lanczos" -> (lanczosRecord[k, m, b, plain, #, ss, reference, fe, invert] & /@ stages),
    "reorthogonalized" -> (lanczosRecord[k, m, b, reorth, #, ss, reference, fe, invert] & /@ stages)|>;
  <|"fe_max_relative_error" -> relative[fe, reference], "fit_seconds" -> timings, "routes" -> rows|>
];

(* Quadratic elements on [0,1], zero magnetic field at the symmetry plane. *)
slab[cells_] := Module[{k, m, ix, ke, me, size = 2 cells + 1},
  k = m = ConstantArray[0., {size, size}];
  ke = N[cells {{7, -8, 1}, {-8, 16, -8}, {1, -8, 7}}/3];
  me = N[{{4, 2, -1}, {2, 16, 2}, {-1, 2, 4}}/(30 cells)];
  Do[
    ix = Range[2 j - 1, 2 j + 1];
    k[[ix, ix]] = k[[ix, ix]] + ke; m[[ix, ix]] = m[[ix, ix]] + me,
    {j, cells}];
  {k[[2 ;;, 2 ;;]], m[[2 ;;, 2 ;;]], N[UnitVector[size - 1, size - 1]]}
];

If[Length[$ScriptCommandLine] != 3,
  Print["Usage: wolframscript -file reorth_cln.wls RESULTS_JSON SCRIPT_VERSION"]; Exit[1]];
exact = symbolic /@ Range[3, 5];
If[!AllTrue[Lookup[exact, "passed"], TrueQ], Print[exact]; Exit[1]];
Print["Exact identities passed for 3, 4 and 5 stages."];
input = Import[FileNameJoin[{here, "pencil_seed1.json"}], "RawJSON"];
seedSS = I 10^Subdivide[-10, 0, 199];
slabSS = I 10.^Subdivide[-4, 4, 199];
cells = 80;
{slabK, slabM, slabB} = slab[cells];
elapsed = First[AbsoluteTiming[
  seedResult = scan[N[input["K"]], N[input["M"]], N[input["b"]], N[seedSS]];
  (* Use fixed precision to avoid propagating dependent error bounds through
     repeated projections as if every operand were independent. *)
  Block[{$MinPrecision = 110, $MaxPrecision = 110},
    {preciseK, preciseM, preciseB} = (SetPrecision[#, 110] &) /@ Lookup[input, {"K", "M", "b"}];
    preciseSS = N[seedSS, 110];
    preciseFE = transfer[preciseK, preciseM, preciseB, preciseSS];
    preciseSeconds = First[AbsoluteTiming[
      preciseFit = lanczos[preciseK, preciseM, preciseB, Max[stages], True]]];
    preciseRows = lanczosRecord[preciseK, preciseM, preciseB, preciseFit, #,
      preciseSS, preciseFE, preciseFE, False] & /@ stages;
  ];
  seedResult = Append[seedResult, "machine_reorthogonalized" -> seedResult["routes"]["reorthogonalized"]];
  seedResult = Append[seedResult, "machine_reorthogonalized_fit_seconds" ->
    seedResult["fit_seconds"]["reorthogonalized"]];
  seedResult["routes"] = Append[seedResult["routes"], "reorthogonalized" -> preciseRows];
  seedResult["fit_seconds"] = Append[seedResult["fit_seconds"], "reorthogonalized" -> preciseSeconds];
  seedResult = Append[seedResult, "reorthogonalized_working_digits" -> 110];
  Print["Seed pencil complete."];
  slabResult = scan[slabK, slabM, slabB, slabSS, Sqrt[slabSS] Coth[Sqrt[slabSS]]];
  Print["Slab complete."];
]];

out = <|"schema_version" -> 1, "wolfram_kernel" -> $VersionNumber,
  "wolfram_release" -> {$ReleaseNumber, $MinorReleaseNumber},
  "wolframscript_version" -> $ScriptCommandLine[[3]], "seed" -> input["seed"],
  "numpy_fixture_version" -> input["numpy_version"], "audit_tolerance" -> audit,
  "scan_seconds" -> elapsed, "symbolic" -> exact,
  "seed1" -> Join[<|"dimension" -> Length[input["b"]], "omega_log10_range" -> {-10, 0},
    "frequency_count" -> Length[seedSS]|>, seedResult],
  "slab" -> Join[<|"cells" -> cells, "dimension" -> Length[slabB], "element_order" -> 2,
    "omega_log10_range" -> {-4, 4}, "frequency_count" -> Length[slabSS]|>, slabResult]|>;
jsonNumbers[value_Association] := Map[jsonNumbers, value];
jsonNumbers[value_List] := Map[jsonNumbers, value];
jsonNumbers[value_Real] := SetPrecision[value, MachinePrecision];
jsonNumbers[value_] := value;
If[Export[$ScriptCommandLine[[2]], jsonNumbers[out], "RawJSON"] === $Failed, Exit[1]];
