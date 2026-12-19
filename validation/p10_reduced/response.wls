(* Exact subspace projection and independently integrated nonlinear decay. *)
k = {{4, 1}, {1, 3}};
mass = DiagonalMatrix[{3, 2}];
force = {1, 2};
v0 = LinearSolve[k, force];
v1 = -LinearSolve[k, mass . v0];
basis = Transpose[Orthogonalize[{v0, v1}, (#1 . k . #2 &)]];
transfer[v_] := Module[{p = Transpose[v] . force},
  p . LinearSolve[Transpose[v] . (k + 2 mass) . v, p]
];
rhs[x_] := -2 x - x^3;
equilibrium = x /. First[Solve[-rhs[x] == 3 && x > 0, x, Reals]];
tangent = -rhs'[equilibrium];
trajectory = NDSolveValue[{2 x'[t] == rhs[x[t]], x[0] == 1}, x,
  {t, 0, 1/2}, WorkingPrecision -> 35];
record = N[<|
  "full" -> force . LinearSolve[k + 2 mass, force],
  "reduced" -> transfer[basis],
  "omittedSnapshot" -> transfer[basis[[All, {1}]]],
  "equilibrium" -> equilibrium,
  "tangent" -> tangent,
  "atHalf" -> trajectory[1/2]
|>, MachinePrecision];
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], record, "RawJSON"];
