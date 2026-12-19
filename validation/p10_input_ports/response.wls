(* Independent exact transfer checks. Rational values are serialized as strings. *)
rationalStrings[x_] := Map[ToString[#, InputForm] &, x];
k = {{4, 1, 1}, {1, 3, 1}, {1, 1, 2}};
n = DiagonalMatrix[{1, 2, 3}];
b = UnitVector[3, 1];
inverseBoundary[a_] := b . LinearSolve[a, b];
c = 1/inverseBoundary[k];
lift = c LinearSolve[k, b];
boundary = Map[
  Function[s, With[{g = inverseBoundary[k + s n]},
    <|"s" -> s, "values" -> rationalStrings[{1/(s g), 1/(s g) - c/s, s g}]|>
  ]],
  {1, 2, 3}
];
kp = DiagonalMatrix[{2, 3}];
np = DiagonalMatrix[{1, 2}];
p = Transpose[{{1, 0}, {1, 2}}];
transfer = Transpose[p] . LinearSolve[kp + np, p];
record = <|"boundary" -> boundary, "staticEnergy" -> ToString[c, InputForm],
  "lift" -> rationalStrings[lift], "twoPort" -> Map[rationalStrings, transfer]|>;
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], record, "RawJSON"];
