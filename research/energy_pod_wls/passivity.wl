(* Real rational certificates using mass-orthonormal modal coordinates. *)
portCertificate[k_, m_, port_, volume_, poleBasis_] := Module[
  {subspace, root, modes, rates, vectors, weights, constant, slope, residues, reduced},
  subspace = If[volume == 0, poleBasis, IdentityMatrix[Length[port]]];
  reduced = subspace.m.Transpose[subspace];
  root = CholeskyDecomposition[(reduced + Transpose[reduced])/2];
  modes = checkedSolve[Transpose[root], subspace];
  reduced = modes.k.Transpose[modes];
  {rates, vectors} = Eigensystem[(reduced + Transpose[reduced])/2];
  modes = vectors.modes;
  If[volume == 0,
    (* Schur complement along the port: Z = Z(0) + slope s + Sum[w s/(s+r)]. *)
    weights = MapThread[(#1.(k - #2 m).port)^2/(port.port)^2/#2 &, {modes, rates}];
    constant = 1/(port.checkedSolve[k, port]);
    slope = 1/(port.checkedSolve[m, port]);
    residues = -rates weights,
    (* Y = feedthrough + Sum[w/(s+r)]. *)
    constant = 1 - port.checkedSolve[m, port]/volume;
    slope = 0;
    weights = rates (modes.port)^2/volume;
    residues = weights];
  <|"form" -> If[volume == 0, "impedance_foster", "admittance_partial_fractions"],
    "constant" -> constant, "slope" -> slope, "poles" -> -rates,
    "weights" -> weights, "residues" -> residues, "residue_signs" -> (Sign /@ residues),
    "positive_real" -> (Min[rates] > 0 && Min[weights] >= 0 && constant >= 0 && slope >= 0)|>
];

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
    "positive_real_certificate" -> If[real, portCertificate[k, m, port, volume, poleBasis], Null],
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

passivityStudy[] := Module[{a, b, scale, root, values, vectors, cylinder},
  {a, b, scale, root} = slabInputs[MachinePrecision];
  {values, vectors} = Eigensystem[a];
  cylinder = data["cylinder"];
  <|"slab" -> passivityCases[values, vectors.b, 0],
    "cylinder" -> passivityCases[1/cylinder["stiffness"], cylinder["port"], cylinder["volume"]]|>
];
