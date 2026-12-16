(* Square cross section, normalized permeability, conductivity and width. *)
Needs["NDSolve`FEM`"];

crossedMesh[n_] := Module[{corners, centers, nodes, triangles, pairs, edges, edgeIndex, a, b, c, d, mid},
  corners = Flatten[Table[{i, j}/n, {j, 0, n}, {i, 0, n}], 1];
  centers = Flatten[Table[({i, j} + 1/2)/n, {j, 0, n - 1}, {i, 0, n - 1}], 1];
  triangles = Flatten[Table[
    a = 1 + j (n + 1) + i; b = a + 1; c = b + n + 1; d = c - 1;
    mid = Length[corners] + j n + i + 1;
    {{a, b, mid}, {b, c, mid}, {c, d, mid}, {d, a, mid}},
    {j, 0, n - 1}, {i, 0, n - 1}], 2];
  nodes = Join[corners, centers];
  pairs = (Sort /@ Partition[Append[#, First[#]], 2, 1] &) /@ triangles;
  edges = DeleteDuplicates[Flatten[pairs, 1]];
  edgeIndex = AssociationThread[UndirectedEdge @@@ edges, Length[nodes] + Range[Length[edges]]];
  ToElementMesh["Coordinates" -> N[Join[nodes, Mean[nodes[[#]]] & /@ edges]],
    "MeshElements" -> {TriangleElement[MapThread[
      Join[#1, edgeIndex /@ (UndirectedEdge @@@ #2)] &, {triangles, pairs}]]}]
];

squarePencil[divisions_] := Module[
  {vd, sd, coefficients, method, discrete, mesh, coords, free, a, k, b},
  vd = NDSolve`VariableData[{"DependentVariables", "Space"} -> {{u}, {x, y}}];
  sd = NDSolve`SolutionData["Space" -> If[MemberQ[$ScriptCommandLine, "crossed"], crossedMesh[divisions], ToNumericalRegion[Rectangle[]]]];
  coefficients = InitializePDECoefficients[vd, sd,
    "DiffusionCoefficients" -> {{-IdentityMatrix[2]}},
    "ReactionCoefficients" -> {{1}}, "LoadCoefficients" -> {{1}}];
  method = InitializePDEMethodData[vd, sd, Method -> {"FiniteElement",
    "MeshOptions" -> {"MeshOrder" -> 2, "MaxCellMeasure" -> 1/(2 divisions^2)}}];
  discrete = DiscretizePDE[coefficients, method, sd];
  mesh = method["ElementMesh"];
  coords = mesh["Coordinates"];
  free = Flatten[Position[Map[AllTrue[#, 10^-12 < # < 1 - 10^-12 &] &, coords], True]];
  k = DiscretizePDE[InitializePDECoefficients[vd, sd,
    "ReactionCoefficients" -> {{1}}], method, sd]["StiffnessMatrix"];
  a = discrete["StiffnessMatrix"] - k;
  b = Flatten[Normal[discrete["LoadVector"]]];
  {mesh, a[[free, free]], k, b, free}
];

checked[mat_, factor_, rhs_, free_: All] := Module[{solution, residual},
  solution = factor[rhs];
  residual = Norm[(mat . solution - rhs)[[free]]] / Norm[rhs[[free]]];
  If[!TrueQ[residual <= 10^-6], Print["Relative residual ", residual]; Exit[1]];
  AppendTo[residuals, residual];
  solution
];

(* Use sparse Cholesky factors for the corrections. Compute the residual
   and accumulate corrections in the precision of the fixed FE matrices. *)
factorWithRefinement[matrix_, high_] := Module[{factor},
  factor = LinearSolve[N[matrix, MachinePrecision], Method -> "Cholesky"];
  If[!high, Return[factor]];
  Function[rhs, Module[{answer, defect},
    answer = SetPrecision[factor[N[rhs, MachinePrecision]], 50];
    Do[
      defect = rhs - matrix . answer;
      If[Norm[defect] <= 10^-43 Norm[rhs], Return[answer, Module]];
      answer += SetPrecision[factor[N[defect, MachinePrecision]], 50],
      {8}];
    Print["High-precision sparse solve did not reach its refinement target."]; Exit[1]
  ]]
];

squareRoute[mesh_, a_, k_, b_, free_, stages_, route_] := Module[
  {n = Length[b], invA, invK, apply, z, q, h, e, x0, c0, w, old, beta = 0,
   alpha, pivot, r, c, basis = {}, rows, field, samples, reflected, transformed, defects, high},
  high = $MinPrecision == 50;
  invA = factorWithRefinement[a, high];
  invK = factorWithRefinement[k, high];
  apply[v_] := Module[{rhs = k . v, p = ConstantArray[0 v[[1]], n]},
    p[[free]] = checked[a, invA, rhs[[free]]];
    k . p
  ];
  If[route == "physical", q = b; h = 0 b,
    x0 = checked[k, invK, b]; c0 = b . x0; q = x0/Sqrt[c0]; old = 0 q];
  rows = Table[
    If[route == "physical",
      z = checked[k, invK, q]; r = z . (k . z); e = z/r; h += e;
      w = apply[h]; c = h . w; q -= w/c,
      AppendTo[basis, q]; z = apply[q]; alpha = q . z;
      If[i == 1, pivot = alpha; r = c0,
        r *= (beta/pivot)^2; pivot = alpha - beta^2/pivot];
      c = pivot/r;
      e = (-1)^(i - 1) q/Sqrt[r];
      If[i < stages,
        w = checked[k, invK, z] - beta old - alpha q;
        Do[Do[w -= (p . (k . w)) p, {p, basis}], {2}];
        beta = Sqrt[w . (k . w)]; old = q; q = w/beta]
    ];
    If[!TrueQ[r > 0 && c > 0], Print["Non-positive element at ", i]; Exit[1]];
    field = ElementMeshInterpolation[{mesh}, N[e, MachinePrecision]];
    samples = field @@@ samplePoints;
    transformed = Map[Function[action, field @@@ (action @@@ samplePoints)],
      squareActions];
    reflected = transformed["swap_xy"];
    defects = Map[Norm[samples - #]/Norm[samples] &, transformed];
    AssociateTo[defects, "projector" -> Norm[samples -
      Mean[Prepend[Values[transformed], samples]]]/Norm[samples]];
    <|"stage" -> i, "resistance_over_r0" -> N[1/r, MachinePrecision],
      "inductance_over_mu" -> N[c, MachinePrecision],
      "sampled_D4_mass_defects" -> defects,
      "sampled_xy_symmetry_defect" -> Max[Abs[samples - reflected]]/
        Max[Abs[Join[samples, reflected]]]|>,
    {i, stages}];
  rows
];

If[!MemberQ[{4, 5}, Length[$ScriptCommandLine]], Print["Usage: square.wls DIVISIONS STAGES OUTPUT [crossed]"]; Exit[1]];
{divisions, stages} = ToExpression /@ $ScriptCommandLine[[2 ;; 3]];
squareActions = <|
  "reflect_x" -> ({1 - #1, #2} &), "reflect_y" -> ({#1, 1 - #2} &),
  "swap_xy" -> ({#2, #1} &), "reflect_antidiagonal" -> ({1 - #2, 1 - #1} &),
  "rotate_90" -> ({1 - #2, #1} &), "rotate_180" -> ({1 - #1, 1 - #2} &),
  "rotate_270" -> ({#2, 1 - #1} &)
|>;
SeedRandom[21];
samplePoints = RandomReal[{0.001, 0.999}, {600, 2}];
{assemblyTime, assembly} = AbsoluteTiming[TimeConstrained[squarePencil[divisions], 300, $Aborted]];
If[assembly === $Aborted, Print["Assembly time limit reached."]; Exit[1]];
{mesh, a, k, b, free} = assembly;
Print["Assembled ", Length[b], " DOFs."];
routes = Association@Table[
  residuals = {};
  {seconds, rows} = AbsoluteTiming[TimeConstrained[
    If[route == "physical_50",
      Block[{$MinPrecision = 50, $MaxPrecision = 50},
        squareRoute[mesh, SetPrecision[a, 50], SetPrecision[k, 50],
          SetPrecision[b, 50], free, stages, "physical"]],
      squareRoute[mesh, a, k, b, free, stages, route]],
    If[route == "physical_50", 1200, 120], $Aborted]
  ];
  Print[route, If[rows === $Aborted, " reached its time limit in ", " completed in "],
    seconds, " seconds."];
  route -> If[rows === $Aborted, <|"seconds" -> seconds, "status" -> "time limit"|>,
    <|"seconds" -> seconds, "stages" -> rows,
      "solve_relative_residuals" -> N[residuals, MachinePrecision]|>],
  {route, {"physical", "reorthogonalized", "physical_50"}}];
Export[$ScriptCommandLine[[4]], <|"wolfram" -> $Version, "divisions" -> divisions,
  "order" -> 2, "dofs" -> Length[b], "triangles" -> Total[Length[#[[1]]] & /@ mesh["MeshElements"]],
  "assembly_seconds" -> assemblyTime, "routes" -> routes|>, "RawJSON"];
