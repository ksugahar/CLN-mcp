(* Frequency coordinate spans [0, 1] on the log-frequency axis. *)
kernel[d_, length_, kind_] := Module[{r = Abs[d]/length},
  If[kind == "rbf", Exp[-Map[Min[#, 700.] &, r^2/2, {-1}]],
    r *= Sqrt[5.]; (1 + r + r^2/3) Exp[-r]]
];
gpVariance[x_, y_, grid_, kind_] := Module[
  {center = Mean[y], centered, covariance, root, alpha, variance, candidates,
   best, cross, solved, length, score},
  centered = y - center;
  If[Norm[centered] == 0, Return[0 grid]];
  candidates = Table[
    covariance = kernel[Outer[Subtract, x, x], ell, kind] + 10^-7 IdentityMatrix[Length[x]];
    root = CholeskyDecomposition[covariance];
    alpha = checkedSolve[covariance, centered];
    variance = centered.alpha/Length[x];
    score = Length[x] Log[variance] + 2 Total[Log[Diagonal[root]]];
    {score, ell, root, variance}, {ell, 2.0^Range[-6, 1]}];
  best = First[MinimalBy[candidates, First]];
  {score, length, root, variance} = best;
  cross = kernel[Outer[Subtract, x, grid], length, kind];
  solved = checkedSolve[Transpose[root], cross];
  variance (Max[0., 1 - #.#] & /@ Transpose[solved])
];

bayesianCase[a_, b_, root_, grid_, volume_] := Module[
  {s = I grid, x, state, observable, truth, impedance, score,
   methods, rows, targets, count = 10, initial, weights, run,
   basisFor, krylovError},
  x = Rescale[Log[grid]];
  state[z_] := b/(1 + z a);
  observable[field_, z_] := If[volume == 0, b.field, 1 - z (b.field)/volume];
  truth = Map[observable[state[#], #] &, s];
  impedance[predicted_] := Max[Abs[truth/predicted - 1]];
  basisFor[samples_, metric_] := Module[{raw, u, sigma, v, rank},
    raw = Join[Re[samples], Im[samples]];
    If[metric == "euclidean", raw = Transpose[checkedSolve[root, Transpose[raw]]]];
    {u, sigma, v} = SingularValueDecomposition[Transpose[raw]];
    rank = Count[Diagonal[sigma], value_ /; value > 10^-12 sigma[[1, 1]]];
    Transpose[If[metric == "euclidean", root, IdentityMatrix[Length[b]]].u[[All, ;; rank]]]
  ];
  score[basis_, samples_, indices_, kind_] := Module[
    {coefficients, real, imag, samplePoints, gain, scale, port},
    samplePoints = s[[indices]];
    gain = If[volume == 0, 1, Abs[samplePoints]/volume];
    scale = gain/(Max[10^-15, #] & /@ Abs[MapThread[observable, {samples, samplePoints}]]);
    coefficients = LeastSquares[Transpose[basis], Transpose[samples]].DiagonalMatrix[scale];
    real = (gpVariance[x[[indices]], #, x, kind] &) /@ Re[coefficients];
    imag = (gpVariance[x[[indices]], #, x, kind] &) /@ Im[coefficients];
    port = basis.b;
    Sqrt[(port^2).(real + imag)]
  ];
  krylovError[rank_] := krylovError[rank] = Module[{q = krylov[DiagonalMatrix[a], b, rank]},
    impedance[(observable[project[q, DiagonalMatrix[a], b, #], #] &) /@ s]
  ];
  initial = {1, Length[grid]};
  run[method_] := Module[{indices = initial, samples, basis, prediction, values,
      orthogonalBasis, acquisition, next, rows, first = Null, available, metric, kind, peak, tied, ties, adaptive},
    metric = If[StringStartsQ[method, "euclidean"], "euclidean", "energy"];
    kind = If[StringEndsQ[method, "matern"], "matern", "rbf"];
    adaptive = MemberQ[{"energy_rbf", "energy_matern", "euclidean_rbf", "euclidean_matern"}, method];
    rows = Table[
      ties = Null;
      If[method == "log_uniform", indices = Round[Subdivide[1, Length[grid], n - 1]]];
      If[method == "uniform", indices = Fold[Function[{used, target}, Module[{free = Complement[Range[Length[grid]], used]},
          Append[used, free[[First[Ordering[Abs[grid[[free]] - target], 1]]]]]]],
          {}, Subdivide[First[grid], Last[grid], n - 1]]];
      If[method == "krylov",
        basis = krylov[DiagonalMatrix[a], b, n],
        samples = state /@ s[[indices]];
        basis = basisFor[samples, metric]];
      orthogonalBasis = Orthogonalize[basis];
      prediction = (project[orthogonalBasis, DiagonalMatrix[a], b, #] &) /@ s;
      values = MapThread[observable, {prediction, s}];
      If[(method == "greedy" || adaptive) && n < count,
        acquisition = If[method == "greedy",
          MapThread[Norm[b - (1 + #2 a) #1]/Norm[b] &, {prediction, s}],
          score[basis, samples, indices, kind]];
        available = Complement[Range[Length[grid]], indices];
        peak = Max[acquisition[[available]]];
        tied = Select[available, acquisition[[#]] >= peak (1 - 10^-12) &];
        ties = <|"available" -> Length[available], "within_1e-12" -> Length[tied],
          "within_1e-6" -> Count[acquisition[[available]], score_ /; score >= peak (1 - 10^-6)]|>;
        next = First[MaximalBy[tied, Min[Abs[# - indices]] &]];
        If[n == 2 && method == "energy_rbf",
          first = <|"indices" -> indices, "selected" -> next, "scores" -> acquisition|>],
        next = Null];
      With[{row = <|"budget" -> n, "rank" -> Length[basis], "indices" ->
            If[method == "krylov", {}, indices], "error" -> impedance[values],
            "krylov_at_same_rank" -> krylovError[Length[basis]], "acquisition_ties" -> ties,
            "passivity" -> If[adaptive, passivityPencil[orthogonalBasis, a, b, volume, 0], Null]|>},
        If[next =!= Null, AppendTo[indices, next]]; row], {n, 2, count}];
    <|"rows" -> rows, "first_acquisition" -> first,
      "targets" -> Table[SelectFirst[rows, #["error"] <= tolerance &,
        <|"budget" -> Null|>]["budget"], {tolerance, {10^-3, 10^-6}}]|>
  ];
  methods = {"energy_rbf", "energy_matern", "euclidean_rbf", "euclidean_matern",
    "uniform", "log_uniform", "krylov", "greedy"};
  <|"omega" -> grid, "methods" -> AssociationMap[run, methods],
    "passivity_cases" -> passivityCases[a, b, volume]|>
];

bayesianStudy[] := Module[{a, b, scale, root, values, vectors, cylinder},
  {a, b, scale, root} = slabInputs[MachinePrecision];
  {values, vectors} = Eigensystem[a];
  cylinder = data["cylinder"];
  <|"slab" -> bayesianCase[values, vectors.b, vectors.root,
      logGrid[0.001, 10000., 151], 0],
    "cylinder" -> bayesianCase[1/cylinder["stiffness"], cylinder["port"],
      DiagonalMatrix[Sqrt[cylinder["stiffness"]]], logGrid[0.1, 80000., 151],
      cylinder["volume"]]|>
];
