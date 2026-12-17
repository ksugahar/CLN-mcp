(* Rows of q contain the trial vectors in energy coordinates. *)
passivityPencil[q_, a_, b_, volume_, shift_] := Module[
  {k = q.Transpose[q], m = (q.DiagonalMatrix[a]).Transpose[q], port = q.b,
   poleBasis, poles, omega, z, shifted, h, electric, l, r, signs, real,
   positive, shiftedPoles},
  real = Max[Abs[Im[Flatten[q]]]] == 0;
  poleBasis = If[volume == 0, NullSpace[{port}], IdentityMatrix[Length[port]]];
  poles = -Eigenvalues[{poleBasis.k.Transpose[poleBasis], poleBasis.m.Transpose[poleBasis]}];
  omega = Prepend[logGrid[10^-3/Max[a], 10^4/Max[a], 1001], 0];
  z = Table[With[{g = port.checkedSolve[k + I w m, port]},
    If[volume == 0, 1/g, 1 - I w g/volume]], {w, omega}];
  shifted = k + shift m;
  shiftedPoles = -Eigenvalues[{shifted, m}];
  signs = Null;
  positive = False;
  If[real && Im[shift] == 0,
    h = checkedSolve[shifted, port];
    electric = 0 h;
    signs = Table[
      l = h.shifted.h;
      If[l == 0, Break[]];
      electric += h/l;
      r = 1/(electric.m.electric);
      h -= r checkedSolve[shifted, m.electric];
      {Sign[l], Sign[r]}, {Length[port]}];
    positive = Length[signs] == Length[port] && AllTrue[signs, # == {1, 1} &] &&
      Max[Re[shiftedPoles]] < 0];
  <|"rank" -> Length[q], "shift" -> ReIm[shift], "real_basis" -> real,
    "symmetry" -> (Norm[# - Transpose[#], 2]/Norm[#, 2] & /@ {k, m}),
    "min_eigenvalue_over_norm" -> If[real, (Min[Eigenvalues[(# + Transpose[#])/2]]/Norm[#, 2] & /@ {k, m}), Null],
    "poles" -> (ReIm /@ poles), "poles_real_nonpositive" ->
      (Max[Abs[Im[poles]]] <= 10^-10 Max[Abs[poles]] && Max[Re[poles]] <= 0),
    "min_real_over_max_abs" -> Min[Re[z]]/Max[Abs[z]],
    "shifted_compliance_poles" -> (ReIm /@ shiftedPoles),
    "shifted_compliance_positive_ladder" -> positive, "ladder_L_R_signs" -> signs|>
];

passivityCases[a_, b_, volume_] := Module[{rate = 1/Max[a], raw, split, q, shifts},
  raw[s_] := With[{d = 1 + s a},
    NestList[Normalize[(a/d) #] &, Normalize[b/d], 2]];
  split[rows_] := Module[{u, sigma, v, rank},
    {u, sigma, v} = SingularValueDecomposition[Transpose[Join[Re[rows], Im[rows]]]];
    rank = Count[Diagonal[sigma], value_ /; value > 10^-12 sigma[[1, 1]]];
    Transpose[u[[All, ;; rank]]]];
  shifts = <|"zero" -> 0, "positive" -> rate, "negative_definite" -> -rate/2,
    "negative_indefinite" -> -3 rate/2, "complex_split" -> I rate,
    "complex_transpose" -> I rate|>;
  AssociationMap[Function[name, With[{s = shifts[name]},
    q = Which[name == "complex_split", split[raw[s]],
      name == "complex_transpose", Orthogonalize[raw[s]],
      True, Orthogonalize[Re[raw[s]]]];
    passivityPencil[q, a, b, volume, s]]], Keys[shifts]]
];
