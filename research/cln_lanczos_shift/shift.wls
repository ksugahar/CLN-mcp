#!/usr/bin/env wolframscript
(* Recompute the independent Wolfram record from the pencil and Bessel ODE. *)

assert[condition_] := If[!TrueQ[condition], Print["Check failed: ", condition]; Exit[1]];
pair[z_] := {Re[z], Im[z]};
exactPair[z_] := ToString[#, InputForm] & /@ pair[z];

pencil[center_] := Module[
  {b, t, u, a, j, blocks, fields, deltas, scaled, rs, ls, expected, mesh,
   h, hvec, arnoldi, full, reduced, first},
  b = DiagonalMatrix[{1, 2, 4, 7, 11} + center];
  t = Inverse[b];
  u = {1, 2, 1, 3, 2};
  a = ConstantArray[0, Length[u]];
  j = u;
  blocks = Table[
    Module[{r, l, d, p},
      r = 1/(j.j);
      p = r j;
      d = t.p;
      a += d;
      l = a.b.a;
      j -= a/l;
      {r, l, a, d, p}
    ], {3}];
  {rs, ls, fields, deltas, scaled} = Table[blocks[[All, column]], {column, 5}];
  first = UnitVector[3, 1];
  expected = DiagonalMatrix[rs];
  mesh = Table[
    Which[i == j, ls[[i]] + If[i == 1, 0, ls[[i - 1]]],
          j == i + 1, -ls[[i]],
          i == j + 1, -ls[[j]],
          True, 0],
    {i, 3}, {j, 3}];
  assert[scaled.b.Transpose[deltas] == expected];
  assert[scaled.Transpose[deltas] == mesh];
  assert[MatrixRank[Join[fields, Table[MatrixPower[t, k].u, {k, 3}]]] == 3];
  reduced = (first.# &) /@ NestList[-LinearSolve[expected, mesh.#] &, LinearSolve[expected, first], 5];
  full = Table[u.MatrixPower[-t, k].u, {k, 0, 5}];
  assert[reduced == full];
  hvec = Table[MatrixPower[t, k].u, {k, 3}];
  h = Fold[
    Function[{basis, seed},
      Append[basis, seed - Total[(Conjugate[#].seed/(Conjugate[#].#) # &) /@ basis]]],
    {}, hvec];
  arnoldi = Conjugate[h[[1]]].t.h[[3]];
  assert[(arnoldi == 0) === (Im[center] == 0)];
  <|"rs" -> (exactPair /@ rs), "ls" -> (exactPair /@ ls),
    "moments" -> (exactPair /@ full), "arnoldi_offband" -> exactPair[arnoldi]|>
];

breakdown[] := Module[{u, b, w, a, l, j, d},
  u = {1, 1, 1};
  b = DiagonalMatrix[{-1, 0, 1} + I/Sqrt[3]];
  w = FullSimplify[LinearSolve[b, u]];
  a = w/3;
  l = FullSimplify[a.b.a];
  assert[l != 0];
  j = FullSimplify[u - a/l];
  assert[j != {0, 0, 0} && FullSimplify[j.j] == 0];
  d = {-1/Sqrt[3], 1/Sqrt[3]};
  assert[And @@ (TrueQ[FullSimplify[Total[1/({-1, 0, 1} - #)] == 0]] & /@ d)];
  <|"j1_norm" -> "0", "wave_displacement_squared" -> "1/3"|>
];

reciprocal[c_List] := Fold[
  Function[{r, k}, Append[r, -Reverse[Take[c, {2, k + 1}]].r/First[c]]],
  {1/First[c]}, Range[Length[c] - 1]
];

convolution[c_List, k_] := If[k < 0, 0, Take[c, k + 1].Reverse[Take[c, k + 1]]];

impedance[s_] := Module[{x = Sqrt[-s]}, x BesselJ[0, x]/(2 Pi BesselJ[1, x])];

wireElements[center_] := Module[{y, c, rs, pairValues},
  y = If[center == 0, {1}, {N[1/(Pi impedance[center]), 55]}];
  Do[
    AppendTo[y, If[center == 0,
      -convolution[y, k - 1]/(4 (k + 1)),
      (If[k == 0, 1, 0] - (k + 1) Last[y] - (center convolution[y, k] + convolution[y, k - 1])/4)/
        (center (k + 1))]],
    {k, If[center == 0, 1, 0], If[center == 0, 7, 6]}];
  c = reciprocal[y];
  pairValues = Table[
    rs = Take[c, 2];
    If[k < 4, c = reciprocal[Rest[reciprocal[Rest[c]]]]];
    rs,
    {k, 4}];
  If[center == 0,
    assert[pairValues == Table[{2 k + 1, 1/(8 (k + 1))}, {k, 0, 3}]]];
  N[pairValues/Pi]
];

response[s_, center_, elements_] := Module[{q = s - center, last},
  last = Last[elements];
  Fold[#2[[1]] + (#2[[2]] q) #1/(#2[[2]] q + #1) &,
    last[[1]] + q last[[2]], Reverse[Most[elements]]]
];

projection[center_, frequencies_, lambda_] := Module[{rows, v, k, g, f},
  f = Sqrt[4 Pi/lambda];
  rows = Table[f (lambda + center)^(-r), {r, If[Im[center] == 0, 4, 2]}];
  v = Orthogonalize[If[Im[center] == 0, rows, Join[Re[rows], Im[rows]]]];
  k = v.DiagonalMatrix[lambda].Transpose[v];
  g = v.f;
  (1/(f.f - # (g.LinearSolve[k + # IdentityMatrix[4], g])) &) /@ frequencies
];

(* Peel a series resistance and a shunt inductance off an exact rational Z(s). *)
peel[z0_, var_, stages_] := Module[{z = z0, r, l, y, rs = {}, ls = {}},
  Do[
    r = z /. var -> 0; AppendTo[rs, r];
    y = Together[1/(z - r)];
    l = 1/(Together[var y] /. var -> 0); AppendTo[ls, l];
    z = Together[1/Together[y - 1/(var l)]],
    {stages}];
  assert[FreeQ[z, var]];
  {Append[rs, z], ls}
];

conjugatePair[] := Module[{k, u, s0 = 3 I, x, v, kr, nr, g, matched, y, s, t, ladder},
  k = DiagonalMatrix[{1, 2, 4, 7, 11}]; u = {1, 2, 1, 3, 2};
  x = LinearSolve[k + s0 IdentityMatrix[5], u];
  assert[LinearSolve[k - s0 IdentityMatrix[5], u] == Conjugate[x]];
  v = {Re[x], Im[x]};
  assert[Outer[Times, x, Conjugate[x]] + Outer[Times, Conjugate[x], x] == 2 Transpose[v].v];
  kr = v.k.Transpose[v]; nr = v.Transpose[v]; g = v.u;
  y[m_, n_, b_, c_] := b.LinearSolve[m + (c + t) n, b];
  matched = Table[
    Module[{gap = Together[y[kr, nr, g, c] - y[k, IdentityMatrix[5], u, c]]},
      Exponent[Numerator[gap], t, Min]], {c, {s0, -s0}}];
  ladder = peel[Together[1/(u.u - s g.LinearSolve[kr + s nr, g])], s, 2];
  assert[Min[ladder] > 0];
  <|"matched_coefficients" -> matched, "rs" -> (ToString[#, InputForm] & /@ ladder[[1]]),
    "ls" -> (ToString[#, InputForm] & /@ ladder[[2]])|>
];

(* The real pencil on span{Re, Im} of two solves, as an exact rational function. *)
pairLadder[center_, lambda_] := Module[{f, rows, v, kr, nr, g, s, ladder},
  f = Sqrt[4 Pi/lambda];
  rows = Table[f (lambda + center)^(-r), {r, 2}];
  v = SetPrecision[Orthogonalize[Join[Re[rows], Im[rows]]], Infinity];
  kr = v.(SetPrecision[lambda, Infinity] Transpose[v]);
  nr = v.Transpose[v]; g = v.SetPrecision[f, Infinity];
  kr = Rationalize[N[kr, 30], 10^-22]; nr = IdentityMatrix[4]; g = Rationalize[N[g, 30], 10^-22];
  kr = (kr + Transpose[kr])/2;
  ladder = peel[Together[1/(Rationalize[N[f.f, 30], 10^-22] - s g.LinearSolve[kr + s nr, g])], s, 4];
  assert[Min[ladder] > 0];
  <|"rs" -> N[ladder[[1]]], "ls" -> N[ladder[[2]]]|>
];

freq = I 10.^Subdivide[-2, 2.5, 500];
direct = impedance /@ freq;
wire = Table[
  Module[{elements, positive, negative, z},
    elements = wireElements[center];
    z = response[#, center, elements] & /@ freq;
    positive = response[10 I, center, elements];
    negative = response[-10 I, center, elements];
    <|"elements" -> Map[pair, elements, {2}],
      "max_error" -> Max[Abs[z/direct - 1]],
      "realness_defect" -> If[Im[center] == 0, 0, Abs[negative - Conjugate[positive]]/Abs[positive]]|>
  ], {center, {0, 20, 20 I, 50 I, 15 + 15 I}}];

lambda = Table[N[BesselJZero[0, k]^2, 25], {k, 400}];
modal = (1/Total[4 Pi/(lambda + #)] &) /@ freq;
projected = Table[Max[Abs[projection[center, freq, lambda]/modal - 1]],
  {center, {0, 20 I, 50 I, 100 I, 20, 50, 100}}];

record = <|"exact" -> (pencil /@ {2, 2 + I}), "breakdown" -> breakdown[],
  "conjugate_pair" -> conjugatePair[],
  "wire" -> wire, "projection" -> projected,
  "pair_ladder_100j" -> pairLadder[100 I, lambda]|>;
out = FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}];
json = ExportString[record, "RawJSON"];
If[!StringQ[json], Exit[1]];
stream = OpenWrite[out, BinaryFormat -> True];
If[stream === $Failed, Exit[1]];
BinaryWrite[stream, ToCharacterCode[StringTrim[json] <> "\n", "UTF8"]];
Close[stream];
