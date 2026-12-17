directory = DirectoryName[$InputFileName];
data = Import[FileNameJoin[{directory, "data", "pencils.json"}], "RawJSON"];

logGrid[a_, b_, n_] := Exp[Subdivide[Log[a], Log[b], n - 1]];
relative[result_, reference_] := Max[Abs[(result - reference)/reference]];
checkedSolve[a_, b_] := Module[{x = LinearSolve[a, b]},
  If[Norm[Flatten[{a.x - b}]] > 10^-6 Norm[Flatten[{b}]],
    Print["Linear solve residual exceeded 1e-6"]; Exit[1]];
  x
];
reorth[v_, q_] := Nest[If[q === {}, #, # - (#.Transpose[q]).q] &, v, 2];
krylov[a_, b_, n_] := Nest[Append[#, Normalize[reorth[a.Last[#], #]]] &,
  {Normalize[b]}, n - 1];
pod[rows_] := Module[{values, vectors},
  {values, vectors} = Eigensystem[rows.Transpose[rows]];
  MapThread[(#1.rows)/Sqrt[#2] &, {vectors, values}]
];
project[q_, a_, b_, s_] := Module[{rhs = q.b},
  checkedSolve[q.Transpose[q] + s (q.a.Transpose[q]), rhs].q
];
transfer[q_, a_, b_] := Module[{root, modes, values, port},
  root = CholeskyDecomposition[q.Transpose[q]];
  modes = checkedSolve[Transpose[root], q];
  {values, port} = Eigensystem[modes.a.Transpose[modes]];
  {values, (port.modes.b)^2}
];
responseFrom[{values_, weights_}, points_] := (1/(weights.(1/(1 + # values))) &) /@ points;
moments[{values_, weights_}, n_] := Table[weights.((-values)^j), {j, 0, 2 n - 1}];

slabInputs[precision_] := Module[{k, m, b, root, inverse, a, scale},
  {k, m, b} = Map[N[#, precision] &, Map[ToExpression, Lookup[data["slab"], {"K", "M", "b"}], {-1}], {1}];
  root = CholeskyDecomposition[k];
  inverse = checkedSolve[Transpose[root], IdentityMatrix[Length[b]]];
  a = inverse.m.Transpose[inverse];
  a = (a + Transpose[a])/2;
  scale = Max[Eigenvalues[a]];
  {a/scale, inverse.b, scale, root}
];

equivalence[precision_] := Module[
  {a, b, scale, root, points, snapshots, full, magnetic, electric, lengths = {},
   resistances = {}, modes = {}, arnoldi, cgs = {}, l, r, conduction, raw,
   basis, ladder, tail, exact, metrics, shifts, samples, mutations, physical,
   singular, omitted, singularValues},
  {a, b, scale, root} = slabInputs[precision];
  points = logGrid[N[1/1000, precision], N[10000, precision], 200];
  snapshots = NestList[-a.# &, b, 3];
  full = transfer[IdentityMatrix[Length[b]], a, b];
  magnetic = b;
  electric = 0 b;
  arnoldi = krylov[a, b, 3];
  Table[
    raw = Take[snapshots, n];
    basis = pod[raw];
    AppendTo[cgs, Normalize[reorth[Last[raw], cgs]]];
    l = magnetic.magnetic;
    electric += magnetic/l;
    conduction = scale a.electric;
    r = 1/(electric.conduction);
    AppendTo[modes, magnetic/Sqrt[l]];
    AppendTo[lengths, l];
    AppendTo[resistances, r];
    magnetic -= r conduction;
    ladder = Table[
      tail = Last[resistances];
      Do[tail = resistances[[j]] + 1/(1/(s lengths[[j + 1]]) + 1/tail), {j, n - 1, 1, -1}];
      1/First[lengths] + s/tail, {s, points/scale}];
    exact = moments[full, n];
    metrics[q_, operator_] := Module[{reduced = transfer[q, operator, b], impedance},
      impedance = responseFrom[reduced, points];
      <|"orthogonality" -> Norm[q.Transpose[q] - IdentityMatrix[Length[q]], 2],
        "moment_defect" -> relative[moments[reduced, n], exact],
        "Z_vs_full" -> relative[impedance, responseFrom[full, points]],
        "Z_vs_ladder" -> relative[impedance, ladder]|>];
    shifts = If[n == 1, {1}, logGrid[N[1/100, precision], N[30, precision], n]];
    samples = (checkedSolve[IdentityMatrix[Length[b]] + # a, b] &) /@ shifts;
    mutations = <|"multipoint" -> metrics[Orthogonalize[samples], a],
      "double_S" -> metrics[basis, 2 a]|>;
    If[n > 1,
      physical = checkedSolve[root, Transpose[raw]];
      singular = SingularValueDecomposition[physical, n][[1]];
      AssociateTo[mutations, {
        "drop_last_POD_mode" -> metrics[Most[basis], a],
        "drop_last_snapshot" -> metrics[pod[Most[raw]], a],
        "Euclidean_truncation" -> metrics[Take[Transpose[root.singular], n - 1], a]}]];
    omitted = reorth[snapshots[[n + 1]], Take[arnoldi, n]];
    singularValues = SingularValueList[raw.Transpose[raw]];
    <|"N" -> n, "raw_gram_condition" -> First[singularValues]/Last[singularValues],
      "omitted_even_moment_defect" -> (Norm[omitted]/Norm[snapshots[[n + 1]]])^2,
      "methods" -> <|"POD" -> metrics[basis, a], "CGS2" -> metrics[cgs, a],
        "CLN" -> metrics[modes, a], "Arnoldi" -> metrics[Take[arnoldi, n], a]|>,
      "mutations" -> mutations|>, {n, 3}]
];

surface[] := Module[
  {input = data["cylinder"], a, b, volume, omega, bulk, layer, orthogonal,
   solve, value, full, adapted, removed, metrics, direct, condensed, defect, trial, matrix, rhs, extension, correction},
  a = DiagonalMatrix[1/input["stiffness"]];
  b = input["port"];
  volume = input["volume"];
  omega = input["omega"];
  bulk = krylov[a, b, 2];
  layer[encoded_] := Transpose[Map[Apply[Complex], encoded, {2}]];
  orthogonal[q_, s_] := Module[{p = IdentityMatrix[Length[b]] + s a, block},
    block = bulk.p.Transpose[bulk];
    q - Transpose[checkedSolve[block, bulk.p.Transpose[q]]].bulk
  ];
  solve[q_, s_] := project[q, a, b, s];
  value[x_, s_] := 1 - s (b.x)/volume;
  full = (value[b/(1 + I # Diagonal[a]), I #] &) /@ omega;
  adapted = MapThread[Function[{w, enc},
    value[solve[Join[bulk, Normalize /@ orthogonal[layer[enc], I w]], I w], I w]],
    {omega, input["layers"]}];
  removed = (value[solve[bulk, I #], I #] &) /@ omega;
  metrics[z_] := Module[{x = Log[omega], y = Log[Abs[z]]},
    x -= Mean[x];
    <|"slope" -> (x.y)/(x.x), "impedance_error" -> Max[Abs[full/z - 1]]|>];
  defect = Norm[Flatten[bulk.(IdentityMatrix[Length[b]] + 67 I a).
    Transpose[orthogonal[layer[input["orthogonal_layer"]], 67 I]]]];
  trial = Join[bulk, Normalize /@ layer[input["condensation_layer"]]];
  direct = solve[trial, 450 I];
  matrix = trial.(IdentityMatrix[Length[b]] + 450 I a).Transpose[trial];
  rhs = trial.b;
  extension = checkedSolve[matrix[[;; 2, ;; 2]],
    Transpose[Prepend[Transpose[matrix[[;; 2, 3 ;;]]], rhs[[;; 2]]]]];
  correction = checkedSolve[matrix[[3 ;;, 3 ;;]] - matrix[[3 ;;, ;; 2]].extension[[All, 2 ;;]],
    rhs[[3 ;;]] - matrix[[3 ;;, ;; 2]].extension[[All, 1]]];
  condensed = Join[extension[[All, 1]] - extension[[All, 2 ;;]].correction, correction].trial;
  <|"adapted" -> metrics[adapted], "removed" -> metrics[removed],
    "orthogonality" -> defect, "state_difference" -> Norm[direct - condensed],
    "direct" -> ReIm[value[direct, 450 I]], "condensed" -> ReIm[value[condensed, 450 I]]|>
];

jsonNumbers[value_Association] := Map[jsonNumbers, value];
jsonNumbers[value_List] := Map[jsonNumbers, value];
jsonNumbers[value_Real] := SetPrecision[value, MachinePrecision];
jsonNumbers[value_] := value;

If[Length[$ScriptCommandLine] >= 2,
  If[Length[$ScriptCommandLine] >= 3 && $ScriptCommandLine[[3]] == "shifted",
    Get[FileNameJoin[{directory, "shifted_equivalence.wl"}]];
    result = shiftedEquivalence[],
    result = <|"schema_version" -> 1, "wolfram_version" -> $VersionNumber,
      "slab" -> equivalence[MachinePrecision],
      "slab_50" -> Block[{$MinPrecision = 50, $MaxPrecision = 50}, equivalence[50]],
      "cylinder" -> surface[]|>;
    If[Length[$ScriptCommandLine] >= 3,
      Get[FileNameJoin[{directory, "passivity.wl"}]];
      Get[FileNameJoin[{directory, "bayesian.wl"}]];
      AssociateTo[result, "bayesian" -> bayesianStudy[]]]];
  If[Export[$ScriptCommandLine[[2]], jsonNumbers[result], "RawJSON"] === $Failed, Exit[1]]
];
