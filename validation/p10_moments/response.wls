(* Recover the physical ladder from exact finite-measure Jacobi data. *)
weights = {1, 3};
times = {1, 2};
seed = Sqrt[weights/Total[weights]];
operator = DiagonalMatrix[times];
alpha1 = seed . operator . seed;
residual = operator . seed - alpha1 seed;
beta = Sqrt[residual . residual];
next = residual/beta;
alpha2 = next . operator . next;
d = {alpha1, alpha2 - beta^2/alpha1};
r = {Total[weights], Total[weights] (beta/alpha1)^2};
c = d/r;
gramDefect[passes_] := Module[{op, basis, candidate},
  op = DiagonalMatrix[N[1 + Range[0, 7]/10^4, MachinePrecision]];
  basis = {Normalize[ConstantArray[1., 8]]};
  Do[
    candidate = op . Last[basis];
    Do[candidate -= (basis . candidate) . basis, {passes}];
    AppendTo[basis, Normalize[candidate]],
    {7}
  ];
  Max[Abs[basis . Transpose[basis] - IdentityMatrix[8]]]
];
string[x_] := ToString[x, InputForm];
record = <|
  "moments" -> Map[string, Table[weights . (times^k), {k, 0, 3}]],
  "r" -> Map[string, r],
  "c" -> Map[string, c],
  "at2" -> string[Total[weights/(1 + 2 times)]],
  "twoSweepsDefect" -> gramDefect[2],
  "oneSweepDefect" -> gramDefect[1]
|>;
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], record, "RawJSON"];
