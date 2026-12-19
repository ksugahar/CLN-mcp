(* Derive exact state matrices from the circuit equations and project a field. *)
Clear[x, xdot, input, y, s];
export[rate_, observation_] := Module[{rhs, out, a, b, c, d},
  rhs = xdot /. First[Solve[rate, xdot]];
  out = y /. First[Solve[observation, y]];
  a = Coefficient[rhs, x]; b = Coefficient[rhs, input];
  c = Coefficient[out, x]; d = Coefficient[out, input];
  <|"matrices" -> {a, b, c, d}, "transfer" -> Cancel[c b/(s - a) + d]|>
];
rc = export[4 xdot == input - x/3, y == x];
rl = export[input == 5 x + 2 (xdot - x/2), y == x];
e = Transpose[{{1, 1, 0}, {0, 1, 1}}];
m = DiagonalMatrix[{2, 3, 5}];
full = {1, 2, 4};
g = Transpose[e] . m . e;
projected = LinearSolve[g, Transpose[e] . m . full];
residual = full - e . projected;
string[x_] := ToString[x, InputForm];
record = <|
  "rc" -> <|"matrices" -> Map[string, rc["matrices"]],
    "at2" -> string[rc["transfer"] /. s -> 2]|>,
  "rl" -> <|"matrices" -> Map[string, rl["matrices"]],
    "at2" -> string[rl["transfer"] /. s -> 2]|>,
  "projection" -> <|"state" -> Map[string, projected],
    "norms" -> Map[string, {full . m . full, projected . g . projected,
      residual . m . residual}]|>
|>;
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], record, "RawJSON"];
