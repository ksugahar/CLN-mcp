(* Independent evaluation through radial special functions and nodal admittance. *)
ClearAll[regular, transfer, ladder, boundary, v];
regular[z_] := (z Cosh[z] - Sinh[z])/z^2;
transfer[u_, m_] := Module[{z = Sqrt[u], p, q},
  p = regular[z]; q = (D[v regular[v], v] /. v -> z);
  {3 m p, m p - q/2, z}/(q + m p)
];
ladder[u_, m_, n_] := Module[{l, r, nodes, y, voltages, currents, weights},
  l = 1/Join[{2}, Range[7, 4 n - 1, 4]];
  r = Range[5, 4 n - 3, 4];
  nodes = Differences[IdentityMatrix[n]];
  y = DiagonalMatrix[1/(u l)] + Transpose[nodes].DiagonalMatrix[1/r].nodes;
  y[[1, 1]] += m/u;
  voltages = LinearSolve[y, 3 UnitVector[n, 1]/2];
  currents = voltages/(u l);
  weights = Join[{1}, Table[(-1)^k (2/3) (2 k + 1)!!/(2^k k!), {k, 1, n - 1}]];
  {m currents[[1]], (m currents[[1]] - 1)/2, weights.currents}
];
boundary[y_] := 12 SphericalBesselJ[1, y] + D[v SphericalBesselJ[1, v], v] /. v -> y;
roots = Table[y /. FindRoot[boundary[y] == 0,
    {y, (k + 1/4) Pi, k Pi, (k + 1) Pi}, WorkingPrecision -> 45], {k, 1, 256}];
slope = D[boundary[y], y];
weights = Table[{72 SphericalBesselJ[1, r]/r, 2}/(slope /. y -> r), {r, roots}];
steps = Table[{36, 3}/14 + Exp[-roots^2 t].weights, {t, {3/100, 1/10, 1/5}}];
frequency = Association[Flatten[Table[
    StringRiffle[ToString /@ {m, w, n}, "/"] ->
      (Through[{Re, Im}[#]] & /@ If[n == 0, transfer[N[I w, 45], m], ladder[N[I w, 45], m, n]]),
    {m, {1, 12, 500}}, {w, {5, 60}}, {n, {0, 2, 5, 8}}]]];
timeData = Module[{n = 5, m = 12, l, k, c, drive, g, b, h, vals, slopes,
    advance, state, fixed, init, outputs, errors, dt, old, states, peak, loss,
    work, residual, energy, powerScale, portion, x, source, left, right, dx, id, corners, continuum, rate, q, lag, changes},
  l = DiagonalMatrix[1/{2, 7, 11, 15, 19}];
  k = Sum[(4 j + 1) Outer[Times, UnitStep[Range[n] - j - 1],
       UnitStep[Range[n] - j - 1]], {j, 1, n - 1}];
  c = l + ConstantArray[1/m, {n, n}];
  drive = ConstantArray[3/(2 m), n];
  g = -LinearSolve[c, k]; b = LinearSolve[c, drive];
  id = IdentityMatrix[n];
  h = 1/(200 (1/100)^2 (4 Pi 10^-7) m 10^7);
  vals = {0, 1, 1, -1, 0}; slopes = Differences[vals]/h;
  advance[t_, y_, slope_] := Most[MatrixExp[
      t Join[MapThread[Append, {g, slope b}], {ConstantArray[0, n + 1]}]] . Append[y, 1]];
  state = Fold[advance[N[h, 30], #1, #2] &, ConstantArray[0, n], N[slopes, 30]];
  fixed = id - MatrixExp[N[4 h g, 30]]; fixed[[1]] = c[[1]]; state[[1]] = 0;
  init = LinearSolve[fixed, state];
  outputs = {m UnitVector[n, 1], Join[{1}, Table[(-1)^j (2/3) (2 j + 1)!!/(2^j j!), {j, n-1}]]};
  errors = Table[
    dt = N[h/count, 30];
    states = ConstantArray[N[init], 3]; peak = {0, 0};
    portion = Table[N[MatrixExp[dt Join[MapThread[Append, {g, N[slope b, 30]}],
      {ConstantArray[0, n + 1]}]]], {slope, slopes}];
    left = LinearSolve[N[id - dt g]]; right = LinearSolve[N[id - dt g/2]];
    Do[
      old = states[[3]];
      states[[1]] = left[states[[1]] + N[dt b slopes[[seg]]]];
      states[[2]] = right[N[id + dt g/2].states[[2]] + N[dt b slopes[[seg]]]];
      states[[3]] = Most[portion[[seg]].Append[old, 1]];
      peak = MapThread[Max, {peak, Max /@ Abs[(states[[;; 2]] - {states[[3]], states[[3]]}).Transpose[outputs]]}],
      {seg, 4}, {count}];
    Prepend[peak, count], {count, {8, 16, 32, 64, 128, 256, 512}}];
  (* Integrate products of the augmented state by lifting its quadratic
     moments into a linear system. Each ramp has its own linear source. *)
  energy[y_, applied_] := (y.l.y + (3 applied/2 - Total[y])^2/m)/2;
  state = N[init, 30]; loss = work = residual = 0;
  dt = N[h/64, 30];
  Do[
    dx = N[slopes[[seg]], 30];
    x = ArrayFlatten[{{g, Transpose[{0 b, dx b}]},
      {ConstantArray[0, {2, n}], {{0, dx}, {0, 0}}}}];
    source = KroneckerProduct[x, IdentityMatrix[n+2]] + KroneckerProduct[IdentityMatrix[n+2], x];
    left = Flatten[ArrayPad[k, {{0, 2}, {0, 2}}]];
    right = Flatten[Outer[Times, 3 x[[1]]/4, UnitVector[n+2,n+1]]];
    portion = MatrixExp[dt Join[MapThread[Join, {source, ConstantArray[0, {(n+2)^2,2}]}],
      {Join[left, {0,0}], Join[right, {0,0}]}]];
    Do[
      old = state;
      source = vals[[seg]] + i dt dx;
      x = Join[old, {source, 1}];
      {left, right} = Take[portion.Join[Flatten[Outer[Times,x,x]], {0,0}], -2];
      state = Take[advance[dt, old, dx], n];
      loss += left; work += right;
      residual = Max[residual, Abs[right - left - energy[state, source+dt dx] + energy[old,source]]],
      {i,0,63}], {seg,4}];
  powerScale = (8 Pi (1/100)^2/3) 4 Pi 10^-7 m/100;
  corners = FoldList[advance[N[h,30], #1, #2] &, init, N[slopes,30]];
  (* On a ramp the response is static H + lag H' plus the memory of earlier
     corners. The lag comes from the Taylor series of the transfer, because
     the centre weights do not decay and their root sum converges slowly. *)
  rate = roots^2;
  lag = Module[{e, series},
    series = Series[{3 m regular[e], e}/((D[v regular[v], v] /. v -> e) + m regular[e]), {e, 0, 2}];
    SeriesCoefficient[#, 2] & /@ series];
  changes = RotateRight[slopes] - slopes;
  q = Fold[(#1 + #2/rate) Exp[-rate h] &, 0 rate, changes]/(1 - Exp[-4 h rate]);
  continuum = vals Table[{3 m, 3}/(m + 2), {5}] +
    Outer[Times, Prepend[slopes, Last[slopes]], lag] +
    FoldList[(#1 + #2/rate) Exp[-rate h] &, q, changes].weights;
  state = outputs.MatrixExp[N[(3/100) g, 30]].b;
  <|"periodic_corners" -> {continuum, corners.Transpose[outputs]},
    "step_truncation" -> {First[steps], state, Abs[state - First[steps]]},
    "integrator_errors" -> errors, "period_energy" -> powerScale {work, loss, residual},
    "jump" -> b, "period_initial" -> init|>
];
thinSkin = Flatten[Table[Module[{z = (1+I) depth, exactMean, q},
  exactMean = First[transfer[z^2, m]];
  q = (D[v regular[v], v] /. v -> z)/(z regular[z]);
  {m, depth, Abs[1/q-1], Abs[(3 m/(z+m))/exactMean-1]}
], {m,{1,100}}, {depth,{3/2,5,15}}],1];
record = N[Join[<|"frequency" -> frequency, "roots" -> Take[roots, 4], "step" -> steps,
    "thin_skin" -> thinSkin|>, timeData], MachinePrecision];
stream = OpenWrite[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], BinaryFormat -> True];
BinaryWrite[stream, ToCharacterCode[
    StringReplace[StringTrim[ExportString[record, "RawJSON"]], {"\r\n" -> "\n", "\r" -> "\n"}] <> "\n",
    "UTF-8"], "Byte"];
Close[stream];
