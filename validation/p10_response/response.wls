(* Evaluate the ladder by eliminating internal nodes from its admittance matrix. *)
rlResponse[r_, storage_, s_, s0_] := Module[
  {n = Length[r], y, a, d, b, z},
  a = 1/((s - s0) storage);
  y = ConstantArray[0, {n + 1, n + 1}];
  Do[
    d = UnitVector[n + 1, i] - UnitVector[n + 1, i + 1];
    y += Outer[Times, d, d]/r[[i]],
    {i, n}
  ];
  Do[y[[i + 1, i + 1]] += a[[i]], {i, Length[a]}];
  If[Length[a] < n, y = y[[;; n, ;; n]]];
  b = UnitVector[Length[y], 1];
  z = First[LinearSolve[y, b]];
  N[{Re[z], Im[z]}, MachinePrecision]
];
rcResponse[r_, c_, s_] := Module[{n = Length[r], y, d, z},
  y = DiagonalMatrix[1/r];
  Do[
    d = UnitVector[n, i] - UnitVector[n, i + 1];
    y += s c[[i]] Outer[Times, d, d],
    {i, n - 1}
  ];
  If[Length[c] == n, y[[n, n]] += s Last[c]];
  z = First[LinearSolve[y, UnitVector[n, 1]]];
  N[ReIm[z], MachinePrecision]
];
response["RL", r_, storage_, s_, s0_] := rlResponse[r, storage, s, s0];
response["RC", r_, storage_, s_, s0_] := rcResponse[r, storage, s];
cases = {
  {"RL", {2}, {3}, 2 + I, 1},
  {"RL", {2, 5}, {3}, 2 + I, 1},
  {"RL", {2, 5}, {3, 7}, 2 + I, 1},
  {"RC", {2}, {3}, 2 + I, 0},
  {"RC", {2, 5}, {3}, 2 + I, 0},
  {"RC", {2, 5}, {3, 7}, 2 + I, 0}
};
record = Map[
  Function[c, <|"kind" -> c[[1]], "r" -> c[[2]], "storage" -> c[[3]],
    "s" -> ReIm[c[[4]]], "s0" -> c[[5]], "z" -> Apply[response, c]|>],
  cases
];
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], record, "RawJSON"];
