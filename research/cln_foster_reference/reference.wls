(* Gragg and Harrod, Numer. Math. 44 (1984), squared Givens updates. *)
rkpw[data_, stages_] := Module[
  {diag = ConstantArray[0, stages], beta2 = ConstantArray[0, stages],
   x, carry, cosine, sine, shift, oldSine, oldShift, oldBeta, rho},
  Do[
    {x, carry} = data[[i]];
    If[i <= stages, diag[[i]] = x];
    cosine = 1; sine = 0; shift = 0;
    Do[
      oldBeta = beta2[[j]];
      rho = oldBeta + carry;
      beta2[[j]] = cosine rho;
      oldSine = sine; oldShift = shift;
      {cosine, sine} = If[TrueQ[rho == 0], {1, 0}, {oldBeta/rho, carry/rho}];
      shift = sine (diag[[j]] - x) - cosine oldShift;
      diag[[j]] += oldShift - shift;
      carry = If[TrueQ[carry == 0], oldSine oldBeta, shift^2/sine],
      {j, Min[i, stages]}],
    {i, Length[data]}];
  {diag, beta2}
];

ladder[{diag_, beta2_}] := Module[{r = 1/First[beta2], pivot = 1},
  Table[
    If[j > 1, r *= pivot^2/beta2[[j]]];
    pivot = diag[[j]] - If[j == 1, 0, beta2[[j]]/pivot];
    {r, pivot r},
    {j, Length[diag]}]
];

lanczos[data_, stages_] := Module[
  {x = data[[All, 1]], w = data[[All, 2]], mass, v, last, z, a, b = 0, rows},
  mass = Total[w]; v = ConstantArray[1, Length[x]]; last = 0 v;
  rows = Table[
    z = x v - b last;
    a = Total[w v z]/Total[w v^2];
    z -= a v;
    With[{row = {a, If[j == 1, mass, b]}},
      If[j < stages, b = Total[w z^2]/Total[w v^2]; last = v; v = z];
      row],
    {j, stages}];
  Transpose[rows]
];

qd[data_, stages_] := Module[{moments, q, e = 0, r},
  moments = Table[Total[data[[All, 2]] data[[All, 1]]^k], {k, 0, 2 stages - 1}];
  r = 1/First[moments];
  q = Rest[moments]/Most[moments];
  Table[
    With[{row = {r, r First[q]}},
      If[j < stages,
        e = Differences[q] + If[j == 1, 0, e[[2 ;; Length[q]]]];
        r *= First[q]/First[e];
        q = Most[Rest[q]] Rest[e]/Most[e]];
      row],
    {j, stages}]
];

complete[data_, moment_] := Module[{mass, first},
  mass = 1 - Total[data[[All, 2]]];
  first = moment - Total[Times @@@ data];
  Append[data, {first/mass, mass}]
];
slab[n_, p_] := complete[N[Table[{1, 2} 4/(Pi^2 (2 j - 1)^2), {j, n}], p], N[1/3, p]];
cylinder[n_, p_] := complete[Table[{1, 4}/N[BesselJZero[0, j], p]^2, {j, n}], N[1/8, p]];
square[cut_] := Module[{modes, grouped},
  modes = Flatten[Table[Table[{m^2+n^2, 1/(m n)^2},
      {n, 1, Floor[Sqrt[cut-m^2]], 2}], {m, 1, Floor[Sqrt[cut-1]], 2}], 1];
  grouped = SortBy[Normal[GroupBy[modes, First -> Last, Total]], First];
  ({1/(Pi^2 First[#]), 64 Last[#]/Pi^4} &) /@ grouped
];

relative[rows_, ref_] := MapThread[Abs[Rationalize[#1, 0]/Rationalize[#2, 0]-1] &, {rows, ref}];
record[value_] := N[value, MachinePrecision];

squareMoment[p_] := N[64/Pi^6, p] (
  N[Pi^2 Zeta[4] (1-2^-4)/8 - Pi Zeta[5] (1-2^-5)/4, p] +
  N[Pi/2, p] Sum[1/(m^5 (1 + Exp[N[Pi m,p]])), {m, 1, 2 p, 2}]
);

solve[data_, p_] := Block[{$MinPrecision = p, $MaxPrecision = p},
  ladder[rkpw[data, 40]]
];

runCase[builder_, cuts_, ref_] := Module[{low, high, previous, cutoff, rows},
  previous = None;
  rows = Table[
    low = solve[builder[cutoff, 32], 32];
    high = solve[builder[cutoff, 50], 50];
    With[{row = <|"cutoff" -> cutoff, "elements" -> record[high],
        "arithmetic_relative" -> record[relative[low, high]],
        "previous_relative" -> If[previous === None, Null, record[relative[previous, high]]],
        "closed_form_relative" -> If[ref === None, Null, record[relative[high, ref]]]|>},
      previous = high;
      row],
    {cutoff, cuts}];
  rows
];

$IterationLimit = Infinity;
SeedRandom[1217];
fixture = Transpose[{1/RandomSample[Range[2, 60], 8], RandomInteger[{1, 20}, 8]}];
exact = ladder[lanczos[fixture, 8]];
fixtureErrors[p_] := Block[{$MinPrecision = p, $MaxPrecision = p}, Map[
  record[relative[#[N[fixture, p]], exact]] &,
  <|"rkpw" -> (ladder[rkpw[#, 8]] &), "qd" -> (qd[#, 8] &),
    "lanczos" -> (ladder[lanczos[#, 8]] &)|>]];
out = $ScriptCommandLine[[2]];
fixtureRecord = <|"fixture" -> record[fixture], "exact" -> record[exact],
  "errors_16_digits" -> fixtureErrors[16], "errors_70_digits" -> fixtureErrors[70],
  "digits_lost_at_16" -> Map[Map[If[# == 0, 0, Max[0, 16 + Log10[#]]] &, #, {2}] &,
     fixtureErrors[16]]|>;
Export[out <> ".fixture", fixtureRecord, "RawJSON"];
Print["Fixture done"];
slabRows = runCase[slab, {512, 2048}, Table[{4 j-3, 1/(4 j-1)}, {j, 40}]];
Export[out <> ".slab", slabRows, "RawJSON"];
Print["Slab done"];
cylinderRows = runCase[cylinder, {512, 2048}, Table[{2 j-1, 1/(8 j)}, {j, 40}]];
Export[out <> ".cylinder", cylinderRows, "RawJSON"];
Print["Cylinder done"];
squareData[cut_, p_] := complete[N[square[cut], p], squareMoment[p]];
squareRows = runCase[squareData, {8192, 32768, 131072, 524288, 2097152}, None];
Export[out <> ".square", squareRows, "RawJSON"];
Print["Square done"];
Export[out, <|"fixture" -> fixtureRecord, "slab" -> slabRows,
  "cylinder" -> cylinderRows, "square" -> squareRows|>, "RawJSON"];
