(* Exact energy recursions and an independently inverted pencil. *)
k = {{4, 1}, {1, 3}};
m = DiagonalMatrix[{3, 2}];
f = {1, 2};
s0 = 1/2;
a = k + s0 m;
rationalStrings[x_] := Map[ToString[#, InputForm] &, x];
rcStep[{q_, h_, output_}] := Module[{t, r, hNew, c},
  t = LinearSolve[k, q];
  r = t . k . t;
  hNew = h + t/r;
  c = hNew . m . hNew;
  {q - m . hNew/c, hNew, Append[output, {r, c}]}
];
rlStep[{j_, x_, output_}] := Module[{r, xNew, l},
  r = 1/(j . a . j);
  xNew = x + r j;
  l = xNew . m . xNew;
  {j - LinearSolve[a, m . xNew]/l, xNew, Append[output, {r, l}]}
];
zero = ConstantArray[0, Length[f]];
g[s_] := Cancel[f . Inverse[k + s m] . f];
record = <|
  "rc" -> Map[rationalStrings, Last[Nest[rcStep, {f, zero, {}}, 2]]],
  "rl" -> Map[rationalStrings, Last[Nest[rlStep, {LinearSolve[a, f], zero, {}}, 2]]],
  "at2" -> rationalStrings[{g[2], 1/g[2]}],
  "moments" -> rationalStrings[CoefficientList[Normal[Series[g[s0 + q], {q, 0, 3}]], q]]
|>;
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], record, "RawJSON"];
