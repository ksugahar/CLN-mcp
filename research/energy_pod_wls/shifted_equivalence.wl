(* Physical s is scaled by the largest full-pencil mass eigenvalue.
   Rows are basis vectors in coordinates where physical K is the identity. *)
shiftedBasis[rows_, weight_, keep_] := Module[{root, u, d, v},
  root = CholeskyDecomposition[weight];
  {u, d, v} = SingularValueDecomposition[root.Transpose[rows], keep];
  Transpose[checkedSolve[root, u]]
];

shiftedFields[k0_, m_, b_, n_] := Module[
  {h = checkedSolve[k0, b], electric = 0 b, l, r},
  Table[
    l = h.k0.h;
    electric += h/l;
    r = 1/(electric.m.electric);
    With[{field = h}, h -= r checkedSolve[k0, m.electric]; {field, {l, r}}],
    {n}]
];

shiftedProjection[v_, m_, b_] := {v.Transpose[v], v.m.Transpose[v], v.b};

shiftedLanczos[{k_, m_, b_}, s0_] := Module[
  {k0 = k + s0 m, h, basis = {}, d, next, inductance, resistance, conductance = 0},
  h = checkedSolve[k0, b];
  inductance = b.h;
  h /= Sqrt[inductance];
  Table[
    AppendTo[basis, h];
    next = checkedSolve[k0, m.h];
    d = h.k0.next;
    resistance = 1/(d/inductance - conductance);
    conductance = 1/resistance;
    next = Nest[# - Transpose[basis].(basis.k0.#) &, next, 2];
    With[{pair = {inductance, resistance}},
      If[j < Length[b],
        With[{beta = Sqrt[next.k0.next]},
          h = next/beta;
          inductance = (beta resistance)^2/inductance]];
      pair], {j, Length[b]}]
];

shiftedLadderG[elements_, q_] := Module[{tail = elements[[-1, 2]]},
  Do[tail = elements[[j, 2]] + 1/(1/(q elements[[j + 1, 1]]) + 1/tail),
    {j, Length[elements] - 1, 1, -1}];
  1/(1/elements[[1, 1]] + q/tail)
];

shiftedStudyCase[m_, b_, physicalWeight_, scale_, volume_] := Module[
  {id = IdentityMatrix[Length[b]], n = 3, points, portValue, portSweep, momentVector,
   split, angles, compareShift, shifts},
  points = I logGrid[N[1/1000, 50], N[10000, 50], 401];
  portValue[g_, s_] := If[volume == 0, 1/g, 1 - s g/(scale volume)];
  portSweep[{k_, mm_, bb_}] := (portValue[bb.checkedSolve[k + # mm, bb], #] &) /@ points;
  momentVector[{k_, mm_, bb_}, s0_] := Module[{d = k + s0 mm},
    (bb.# &) /@ NestList[checkedSolve[d, -mm.#] &, checkedSolve[d, bb], 2 n - 1]];
  split[rows_, s0_] := If[Im[s0] == 0, rows, Join[Re[rows], Im[rows]]];
  (* Residual singular values are sines of the principal angles. *)
  angles[u_, v_] := ArcSin[Clip[PadRight[SingularValueList[
    v - v.Transpose[u].u, Tolerance -> 0], Length[v]], {0, 1}]];
  compareShift[s0_] := Module[
    {k0 = id + s0 m, raw, rows, recurrence, fields, rank, cln, fullPOD, euclidean,
     clnPencil, podPencil, baseline, fullMoments, conjugateMoments, ladder, podLadder, metric, gaps},
    raw = NestList[checkedSolve[k0, m.#] &, checkedSolve[k0, b], n - 1];
    rows = split[raw, s0];
    recurrence = shiftedFields[k0, m, b, n];
    fields = split[recurrence[[All, 1]], s0];
    rank = Length[rows];
    cln = shiftedBasis[fields, id, rank];
    fullPOD = shiftedBasis[rows, Re[k0], rank];
    euclidean = shiftedBasis[rows, physicalWeight, rank];
    clnPencil = shiftedProjection[cln, m, b];
    podPencil = shiftedProjection[fullPOD, m, b];
    baseline = portSweep[clnPencil];
    fullMoments = momentVector[{id, m, b}, s0];
    conjugateMoments = Conjugate[fullMoments];
    ladder = shiftedLanczos[clnPencil, s0];
    podLadder = shiftedLanczos[podPencil, s0];
    metric[v_] := relative[portSweep[shiftedProjection[v, m, b]], baseline];
    gaps = Table[
      With[{near = Table[checkedSolve[k0 + j eps m, b], {j, 1, n}]},
        <|"eps" -> eps, "max_angle_rad" -> Max[angles[cln, shiftedBasis[split[near, s0], id, rank]]]|>],
      {eps, N[{1/100, 1/10000, 1/1000000}, 50]}];
    <|"shift" -> ReIm[s0], "rank" -> rank,
      "principal_angles_rad" -> angles[cln, shiftedBasis[fullPOD, id, rank]],
      "transfer_error" -> relative[portSweep[podPencil], baseline],
      "pod_moment_defects" -> Abs[(momentVector[podPencil, s0] - fullMoments)/fullMoments],
      "cln_moment_defects" -> Abs[(momentVector[clnPencil, s0] - fullMoments)/fullMoments],
      "ladder_cln" -> Map[ReIm, ladder, {2}], "ladder_pod" -> Map[ReIm, podLadder, {2}],
      "ladder_element_errors" -> Abs[(podLadder - ladder)/ladder],
      "field_ladder_element_errors" -> Abs[(Take[ladder, n] - recurrence[[All, 2]])/recurrence[[All, 2]]],
      "conjugate_moment_defects" -> If[Im[s0] == 0, Null,
        (Abs[(momentVector[#, Conjugate[s0]] - conjugateMoments)/conjugateMoments] &) /@
          {clnPencil, podPencil}],
      "ladder_transfer_error" -> relative[(portValue[shiftedLadderG[ladder, # - s0], #] &) /@ points, baseline],
      "physical_s_substitution_error" -> relative[(portValue[shiftedLadderG[ladder, #], #] &) /@ points, baseline],
      "mutations" -> <|"drop_snapshot" -> metric[shiftedBasis[split[Most[raw], s0], Re[k0], Length[split[Most[raw], s0]]]],
        "drop_last_mode" -> metric[Most[fullPOD]], "euclidean_truncated" -> metric[Most[euclidean]],
        "euclidean_full" -> metric[euclidean]|>, "confluent" -> gaps|>
  ];
  shifts = N[{0, 1, -1/2, I}, 50];
  <|"frequency_scale" -> scale, "rows" -> (compareShift /@ shifts)|>
];

shiftedEquivalence[] := Block[{$MinPrecision = 50, $MaxPrecision = 50},
  Module[{a, b, scale, root, cylinder, stiffness, cylinderScale},
    {a, b, scale, root} = slabInputs[50];
    cylinder = data["cylinder"];
    stiffness = SetPrecision[cylinder["stiffness"], 50];
    cylinderScale = Max[1/stiffness];
    <|"working_digits" -> 50, "source_directions" -> 3, "band_points" -> 401,
      "slab" -> shiftedStudyCase[a, b, checkedSolve[Transpose[root], checkedSolve[root, IdentityMatrix[Length[b]]]], scale, 0],
      "cylinder" -> shiftedStudyCase[DiagonalMatrix[1/(stiffness cylinderScale)],
        SetPrecision[cylinder["port"], 50], DiagonalMatrix[1/stiffness], cylinderScale, cylinder["volume"]]|>
  ]
];
