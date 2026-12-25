(* Exact ladder elements from Bessel series, and surface matching for bundles.
   The bundle reference uses neither ladders nor translation formulas. *)
ClearAll[reciprocal, closedForm, closed, wires, surface, admittance];
kept = 8; (* four resistances and four inductances need eight moments *)
reciprocal[a_List] := Module[{b = {Together[1/a[[1]]]}},
  Do[AppendTo[b, Together[-Sum[a[[j + 1]] b[[k - j + 1]], {j, 1, k}]/a[[1]]]], {k, 1, Length[a] - 1}]; b];
times[a_, b_] := Table[Together[Sum[a[[j]] b[[k - j + 1]], {j, 1, k}]], {k, Length[a]}];
(* In powers of u/4 with u = s mu sigma a^2, divided by (z/2)^m/m!:
   I_m has coefficients 1/(k! (m+1)_k), and mu m I_m + z I_m' follows. *)
continued[series_, mu_] := Module[{z = series, y, r = {}, l = {}},
  Do[
    AppendTo[r, Factor[z[[1]]]];
    y = reciprocal[Rest[z]];                   (* 1/(rest/u) *)
    AppendTo[l, Factor[mu/y[[1]]]];
    If[Length[y] > 1, z = reciprocal[Rest[y]]],
    {kept/2}];
  {r, l}];
(* The angular order m stays symbolic, so each identity holds for every m. *)
general = Module[{numerator, denominator, z},
  numerator = Table[(mu m + m + 2 k) 4^-k/(k! Pochhammer[m + 1, k]), {k, 0, kept - 1}];
  denominator = Table[4^-k/(2 (m + 1) k! Pochhammer[m + 2, k]), {k, 0, kept - 1}];
  z = times[numerator, reciprocal[denominator]]/(Pi m (mu + 1)) /(2 mu/(mu + 1))^2;
  continued[Together[FunctionExpand[z]], mu]];
axial = Module[{z},
  z = times[Table[4^-k/k!^2, {k, 0, kept - 1}],
     reciprocal[Table[4^-k/(2 k! (k + 1)!), {k, 0, kept - 1}]]]/(2 Pi);
  z[[2]] = z[[2]] - logRadius/(2 Pi mu);
  continued[Together[z], mu]];
p[n_] := mu + 1 + 2 n (n + m + 1)/m;
closedForm = {Table[(m + 1 + 2 n) p[n]^2/(2 Pi mu^2), {n, 0, 3}],
  Table[p[n] p[n + 1]/(8 Pi mu (2 n + m + 2)), {n, 0, 3}]};
q[n_] := mu - 2 n (n + 1) logRadius;
axialForm = {Table[(2 n + 1) q[n]^2/(Pi mu^2), {n, 0, 3}],
  Table[q[n] q[n + 1]/(8 Pi mu (n + 1)), {n, 0, 3}]};
(* One step for every stage. F[k] = z I_k/I_(k+1) obeys F[k] = 2(k+1) + u/F[k+1].
   Removing R and L from d (F[k] + u/h) leaves the same form with new d and h.
   The start is h = m (mu+1) or, for the net current, h -> Infinity. *)
step = Module[{B = 2 (k + 2), f, r, l, next},
  f = 2 (k + 1) + u/(B + u/tail);
  r = 2 (k + 1) d; l = d (1/B + 1/h);
  next = d ((h + B)/h)^2 (tail + u/(h + B));
  Together[d (f + u/h) - r - 1/(1/(u l) + 1/next)] === 0];
start = Together[(mu m + m) f + u - m (mu + 1) (f + u/(m (mu + 1)))] === 0;
sums = And[
  Simplify[m (mu + 1) + Sum[2 (m + 2 j + 2), {j, 0, n - 1}] - m p[n]] === 0,
  Simplify[Sum[2 (2 j + 2), {j, 0, n - 1}] - 2 n (n + 1)] === 0];
symbolic = <|"angular_modes" -> And @@ Flatten[Map[TrueQ[Together[#] === 0] &, general - closedForm, {2}]],
  "net_current_mode" -> And @@ Flatten[Map[TrueQ[Together[#] === 0] &, axial - axialForm, {2}]],
  (* The external inductance log(1/a)/(2 Pi) may also stay outside the ladder. *)
  "every_stage" -> (step && start && sums),
  "log_outside" -> And @@ Flatten[Map[TrueQ[Together[#] === 0] &,
     (axial /. logRadius -> 0) - {Table[(2 n + 1)/Pi, {n, 0, 3}], Table[mu/(8 Pi (n + 1)), {n, 0, 3}]}, {2}]]|>;
(* Printed formulas of SA-20-050, equations (28)-(33), (38) and (39), and
   their corrections. J0 = sigma for E0 and sigma (r/a) cos(theta) for H1. *)
paper = Module[{lg = logRadius, mu0A1, trial, j2, h1, g = 2 mu/(mu + 1), printedR, printedL},
  trial = mu (a^2 - r^2)/4 - lg a^2/2;                (* solves the E0 problem *)
  mu0A1 = trial/(Pi a^2);
  j2 = Together[1 - mu0A1/axial[[2, 1]]];
  h1 = closedForm g^2 /. m -> 1;
  printedR = Table[(n + 1) (mu + 2 n^2 + 4 n + 1), {n, 0, 3}];
  printedL = Table[mu^2 - 4 n^2 mu + 4 n (n^3 + 4 n^2 + 5 n + 2) lg, {n, 0, 3}]/(8 Pi Range[4]);
  <|"e0_boundary" -> TrueQ[Simplify[(mu trial - lg r D[trial, r]) /. r -> a] === 0] &&
      TrueQ[Simplify[D[r D[trial, r], r]/r + mu] === 0],
    "a1_corrected" -> TrueQ[Simplify[mu0A1 - (mu (a^2 - r^2)/(4 Pi a^2) - lg/(2 Pi))] === 0],
    "j2_corrected" -> TrueQ[Simplify[j2 + mu (a^2 - 2 r^2)/(a^2 (mu - 4 lg))] === 0],
    "l1_r2_corrected" -> TrueQ[Simplify[{axial[[2, 1]], axial[[1, 2]]} -
        {(mu - 4 lg)/(8 Pi), 3 (mu - 4 lg)^2/(Pi mu^2)}] === {0, 0}],
    "h1_corrected" -> TrueQ[Simplify[h1 - {Table[4 (n + 1) (mu + 2 n^2 + 4 n + 1)^2/(Pi (mu + 1)^2), {n, 0, 3}],
        Table[mu (mu + 2 n^2 + 4 n + 1) (mu + 2 n^2 + 8 n + 7)/(2 Pi (2 n + 3) (mu + 1)^2), {n, 0, 3}]}, m > 0] ===
        ConstantArray[0, {2, 4}]],
    (* A change of the size of J0 cancels from R_2n/R_0. *)
    "printed_e0_r_right" -> Table[TrueQ[Simplify[((2 n + 1) (mu - 4 n lg))^2/(Pi mu^2) - axial[[1, n + 1]]] === 0], {n, 0, 3}],
    "printed_e0_l_right" -> Table[TrueQ[Simplify[printedL[[n]] - axial[[2, n]]] === 0], {n, 4}],
    "printed_h1_ratio_right" -> Table[TrueQ[Simplify[printedR[[n]]/printedR[[1]] - h1[[1, n]]/h1[[1, 1]]] === 0], {n, 4}],
    "h1_ratio_copper" -> {printedR/printedR[[1]], h1[[1]]/h1[[1, 1]]} /. mu -> 1|>];
sample[order_, value_] := If[order == 0, axial /. {logRadius -> 0, mu -> value},
  general /. {m -> order, mu -> value}];
elementData = Association[Flatten[Table[
   ToString[order] <> "/" <> ToString[value] -> N[sample[order, value], 20], {order, 0, 4}, {value, {1, 10}}]]];

(* Bundles: match A and the tangential field on every surface. *)
wires = <|
  "nonmagnetic" -> {{0, 0, 1, 1, 1}, {23/10, 2/5, 6/5, 1, 7/10}, {1/2, 12/5, 4/5, 1, 3/2}},
  "magnetic" -> {{0, 0, 1, 10, 1}, {23/10, 2/5, 6/5, 1, 7/10}, {1/2, 12/5, 4/5, 50, 3/2}},
  "four" -> {{0, 0, 1, 10, 1}, {11/5, 0, 1, 10, 1}, {0, 11/5, 1, 10, 1}, {11/5, 11/5, 1, 10, 1}}|>;
(* Unknowns are interior amplitudes and exterior Fourier coefficients in the
   exponential basis; the boundary data use a discrete Fourier projection. *)
admittance[bundle_, s_, order_, digits_] := Module[
  {points = 4 order + 8, count = Length[bundle], modes = Range[-order, order], t, size, value, slope,
   blocksA, blocksH, inside, insideSlope, matrix, load, solution, c, project},
  size = Length[modes];
  t = N[2 Pi Range[0, points - 1]/points, digits];
  project = Exp[-I Outer[Times, modes, t]]/points;
  blocksA = Table[Module[{x = bundle[[i]], o = bundle[[j]], w},
     w = (x[[1]] - o[[1]]) + I (x[[2]] - o[[2]]) + x[[3]] Exp[I t];
     value = Table[Which[n == 0, -Log[Abs[w]], n > 0, (o[[3]]/Conjugate[w])^n, True, (o[[3]]/w)^(-n)], {n, modes}];
     slope = Table[Which[n == 0, -Re[x[[3]] Exp[I t]/w],
        n > 0, -n (o[[3]]/Conjugate[w])^n x[[3]] Exp[-I t]/Conjugate[w],
        True, n (o[[3]]/w)^(-n) x[[3]] Exp[I t]/w], {n, modes}];
     {project.Transpose[value], project.Transpose[slope]}], {i, count}, {j, count}];
  inside = Table[Module[{x = bundle[[i]], z}, z = N[Sqrt[s x[[4]] x[[5]]] x[[3]], digits];
     {DiagonalMatrix[ConstantArray[-1/s, size]],
      DiagonalMatrix[Table[-(Abs[k] + z BesselI[Abs[k] + 1, z]/BesselI[Abs[k], z])/(s x[[4]]), {k, modes}]]}], {i, count}];
  matrix = ArrayFlatten[Join[
     Table[Join[Table[If[i == j, inside[[i, 1]], 0 inside[[i, 1]]], {j, count}], Table[-blocksA[[i, j, 1]], {j, count}]], {i, count}],
     Table[Join[Table[If[i == j, inside[[i, 2]], 0 inside[[i, 2]]], {j, count}], Table[-blocksA[[i, j, 2]], {j, count}]], {i, count}]]];
  load = Transpose[Table[Join[Flatten[Table[If[i == port && k == 0, -1/s, 0], {i, count}, {k, modes}]],
      ConstantArray[0, count size]], {port, count}]];
  (* Projection leaves zeros without significant digits, which stop pivoting. *)
  matrix = SetPrecision[Chop[matrix, 10^(-digits + 10)], digits];
  solution = LinearSolve[matrix, N[load, digits]];
  2 Pi Table[solution[[count size + (j - 1) size + order + 1]], {j, count}]];
cases = Flatten[Table[{name, label}, {name, Keys[wires]},
   {label, {{"0.1", 1/10}, {"1", 1}, {"10", 10}}}], 1];
LaunchKernels[3];
DistributeDefinitions[admittance, wires];
matching = Association[ParallelMap[
   Function[case, case[[1]] <> "/" <> case[[2, 1]] -> (Through[{Re, Im}[#]] & /@
      Flatten[admittance[wires[case[[1]]], I case[[2, 2]], 20, 50]])], cases, Method -> "FinestGrained"]];
CloseKernels[];
record = Join[<|"symbolic" -> symbolic, "paper" -> paper|>,
  N[<|"elements" -> elementData, "matching" -> matching|>, MachinePrecision]];
stream = OpenWrite[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], BinaryFormat -> True];
BinaryWrite[stream, ToCharacterCode[
    StringReplace[StringTrim[ExportString[record, "RawJSON"]], {"\r\n" -> "\n", "\r" -> "\n"}] <> "\n",
    "UTF-8"], "Byte"];
Close[stream];
