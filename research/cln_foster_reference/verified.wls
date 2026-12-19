$IterationLimit = Infinity;
SetSystemOptions["ParallelOptions" -> "ParallelThreadNumber" -> 1];
bounds[Interval[{a_, b_}]] := {SetPrecision[a, Infinity], SetPrecision[b, Infinity]};
point[x_, p_] := N[Interval[{x, x}], p];
positive[x_] := TrueQ[First[bounds[x]] > 0];
divide[x_, y_] := If[positive[y], x/y, Throw[Null, "pivot"]];

ladderPrefix[moments_, scale_] := Module[{q, e, r, rows = {}, next},
  r = divide[1, First[moments]];
  q = MapThread[divide, {Rest[moments], Most[moments]}];
  Catch[
    Do[
      If[!positive[First[q]], Throw[Null, "pivot"]];
      AppendTo[rows, {r, r First[q]/scale}];
      If[Length[q] < 3, Break[]];
      next = Differences[q];
      If[j > 1, next += Rest[e]];
      r *= divide[First[q], First[next]];
      q = MapThread[divide, {Most[Rest[q]] Rest[next], Most[next]}];
      e = Most[next],
      {j, Length[moments]/2}],
    "pivot"];
  rows
];

ladder[moments_, scale_] := Module[{rows, candidate},
  rows = ladderPrefix[moments, scale];
  Do[
    candidate = ladderPrefix[Take[moments, 2 stage], scale];
    If[Length[candidate] < stage, Break[]];
    AppendTo[rows, Last[candidate]],
    {stage, Length[rows]+1, Length[moments]/2}];
  rows
];

(* Taylor coefficients in t at z = m^2 (1-t). *)
squareCorrection[m_, pi_, sqrtCoeffs_, inverseCoeffs_, count_] :=
 Module[{expCoeffs, logistic, derivative, denominator, k},
  derivative = -pi m Range[count-1] sqrtCoeffs;
  expCoeffs = ConstantArray[0, count];
  logistic = ConstantArray[0, count];
  expCoeffs[[1]] = Exp[-pi m];
  denominator = 1 + expCoeffs[[1]];
  logistic[[1]] = expCoeffs[[1]]/denominator;
  Do[
    expCoeffs[[k+1]] = Total[Take[derivative,k] Reverse[Take[expCoeffs,k]]]/k;
    logistic[[k+1]] = (expCoeffs[[k+1]] -
      Total[Take[expCoeffs,{2,k+1}] Reverse[Take[logistic,k]]])/denominator,
    {k,1,count-1}];
  Table[Total[Take[inverseCoeffs,k+1] Reverse[Take[logistic,k+1]]]/m^(2 k+5),
    {k,0,count-2}]
];

(* Euler-Maclaurin at N for the reciprocal-power sum. *)
oddZeta[s_, p_] := Module[{n = 256, order = 256, integral, terms, error},
  integral = 1/((s-1) n^(s-1));
  terms = Table[BernoulliB[2 j] Binomial[s+2 j-2,2 j-1]/
    (2 j n^(s+2 j-1)), {j,1,order}];
  error = Abs[Last[terms]];
  (1-2^-s) (Total[Table[point[1/j^s,p],{j,1,n-1}]] +
    point[integral + 1/(2 n^s),p] + Total[point[#,p]& /@ terms] +
    N[Interval[{-error,error}],p])
];

square[p_, cutoff_, stages_, tailFactor_:1] := Module[
 {pi, scale, count, sqrtCoeffs, inverseCoeffs, correction, tail, moments},
  pi = point[Pi,p];
  scale = 2 pi^2;
  count = 2 stages;
  sqrtCoeffs = Table[(-1)^k Binomial[1/2,k],{k,1,count-1}];
  inverseCoeffs = Table[Pochhammer[3/2,k]/k!,{k,0,count-1}];
  correction = Total[Table[squareCorrection[m,pi,sqrtCoeffs,inverseCoeffs,count],
    {m,1,cutoff,2}]];
  tail = Table[16 4^k 2^-cutoff/(cutoff+2)^(2 k+3),{k,1,count-1}];
  moments = Prepend[Table[
    64 2^k/pi^4 (pi^2/8 oddZeta[2 k+2,p] -
      pi/4 inverseCoeffs[[k]] oddZeta[2 k+3,p] + pi/2 correction[[k]]) +
      tailFactor Interval[{-tail[[k]],tail[[k]]}], {k,1,count-1}], Interval[{1,1}]];
  {ladder[moments,scale], tail, moments}
];
contains[outer_, inner_] := With[{a = bounds[outer], b = bounds[inner]},
  a[[1]] <= b[[1]] && b[[2]] <= a[[2]]];
require[test_, label_] := If[TrueQ[test], Print["PASS ", label],
  Print["FAIL ", label]; Exit[1]];

bounds[x_CenteredInterval] := SetPrecision[#, Infinity]& /@ Information[x, "Bounds"];
decimal[x_, up_] := Module[{digits = 360, integer, str},
  integer = If[up, Ceiling, Floor][x 10^digits];
  str = IntegerString[Abs[integer]];
  str = StringPadLeft[str, Max[StringLength[str], digits + 1], "0"];
  If[integer < 0, "-", ""] <> StringDrop[str, -digits] <> "." <> StringTake[str, -digits]
];
pack[x_] := Module[{a, b, lo, hi},
  {a, b} = bounds[x];
  lo = Floor[10^360 a]/10^360;
  hi = Ceiling[10^360 b]/10^360;
  <|"lower" -> decimal[lo, False], "upper" -> decimal[hi, True],
    "relative_width" -> decimal[(hi-lo)/lo, True]|>
];

(* Exact coefficients of I_0(sqrt(s)) and 2 I_1(sqrt(s))/sqrt(s). *)
cylinderMoments[count_] := Module[{den, num, coeff = {}},
  den = Table[1/(4^k k!^2), {k, 0, count-1}];
  num = den/Range[count];
  Do[AppendTo[coeff, num[[k+1]] - If[k == 0, 0, Reverse[den[[2 ;; k+1]]].coeff]],
    {k, 0, count-1}];
  coeff (-1)^Range[0, count-1]
];

require[Sum[1/(2 k-1)^2, {k, 1, Infinity}] == Pi^2/8, "odd sum and square mass"];
require[Together[1/(n^2 (n^2+z)) - (1/n^2-1/(n^2+z))/z] == 0,
  "weighted resolvent partial fraction"];
require[FullSimplify[Coth[x]-Coth[x/2]/2 == Tanh[x/2]/2, x>0],
  "odd resolvent hyperbolic identity"];
require[FullSimplify[Tanh[x/2] == 1-2/(1+Exp[x]), x>0],
  "exponential correction identity"];
require[Pi/Sqrt[2] > 1 && Exp[1] > 2 && 128 Sqrt[2]/Pi^3 < 16,
  "Cauchy bound constants"];
require[Sum[4^-j,{j,1,Infinity}] == 1/3, "geometric majorant"];
require[FullSimplify[
  D[x^(-s),{x,4}] == Pochhammer[s,4] x^(-s-4), x>0 && s>1],
  "reciprocal-power derivative check"];
Do[
  trial = squareCorrection[m,point[Pi,300],
    Table[(-1)^k Binomial[1/2,k],{k,1,4}],
    Table[Pochhammer[3/2,k]/k!,{k,0,4}],5];
  direct = Table[point[(D[(1-t)^(-3/2)/(1+Exp[Pi m Sqrt[1-t]]),{t,k}]
    /. t->0)/(k! m^(2 k+5)),300],{k,0,3}];
  require[And @@ MapThread[(Max[First[bounds[#1]],First[bounds[#2]]] <=
    Min[Last[bounds[#1]],Last[bounds[#2]]])&,{trial,direct}],
    "finite correction Taylor coefficients at m=" <> ToString[m]],
  {m,{1,3,63}}];
require[Together[1/(1+a t/(1+b t/(1+c t))) -
  1/(1+a t-a b t^2/(1+(b+c)t))] == 0, "S-fraction contraction"];

stages = If[Length[$ScriptCommandLine] >= 4, FromDigits[$ScriptCommandLine[[4]]], 40];
digits = If[Length[$ScriptCommandLine] >= 5, FromDigits[$ScriptCommandLine[[5]]], 300];
require[stages >= 10 && digits > 0, "stage limit and precision"];
cutoff = If[Length[$ScriptCommandLine] >= 3, FromDigits[$ScriptCommandLine[[3]]], 1023];
require[OddQ[cutoff] && cutoff > 0, "positive odd cutoff"];
slabExact = Table[(-1)^(n-1) 2^(2 n) (2^(2 n)-1) BernoulliB[2 n]/(2 n)!,
  {n,1,2 stages}];
cylinderExact = cylinderMoments[2 stages];
require[Take[cylinderExact, 3] ==
  Table[(-1)^k SeriesCoefficient[2 BesselI[1,Sqrt[s]]/(Sqrt[s] BesselI[0,Sqrt[s]]),
    {s,0,k}], {k,0,2}], "cylinder series"];
slabFinite = Table[point[Sum[2 (4/(Pi^2 (2 j-1)^2))^(k+1), {j,1,8}], 150],
  {k,0,1}];
slabTail = Table[point[slabExact[[k]] -
  Sum[2 (4/(Pi^2 (2 j-1)^2))^k, {j,1,8}], 150], {k,1,2}];
require[!contains[ladder[slabFinite, 1][[1,1]], Interval[{1,1}]] &&
  contains[ladder[slabFinite+slabTail, 1][[1,1]], Interval[{1,1}]],
  "slab tail removal fails at R0 and restoration passes"];

overlaps[one_, two_] := With[{a = bounds[one], b = bounds[two]},
  Max[First[a], First[b]] <= Min[Last[a], Last[b]]];
{squareTailReference, squareTailRestored, squareTailRemoved} =
  {square[150,401,6], square[150,9,6], square[150,9,6,0]};
require[And @@ MapThread[contains, {squareTailRestored[[3]], squareTailReference[[3]]}] &&
  !And @@ MapThread[overlaps, {squareTailRemoved[[3]], squareTailReference[[3]]}],
  "square tail mutation at the moment level"];
require[contains[squareTailRestored[[1,1,2]], squareTailReference[[1,1,2]]] &&
  !overlaps[squareTailRemoved[[1,1,2]], squareTailReference[[1,1,2]]],
  "square tail mutation at L_1"];

analytic[name_, data_, expected_, p_] := Module[{rows},
  rows = ladder[point[#,p]& /@ data, 1];
  require[Length[rows] == stages &&
    And @@ Flatten[MapThread[contains[#1, Interval[{#2,#2}]]&,
      {rows, Take[expected, Length[rows]]}, 2]], name <> " closed forms at " <> ToString[p]];
  Map[pack, rows, {2}]
];
slabExpected = Table[{4 j-3, 1/(4 j-1)}, {j,stages}];
cylinderExpected = Table[{2 j-1, 1/(8 j)}, {j,stages}];

root = DirectoryName[$InputFileName];
memoText = Import[FileNameJoin[{root,"..","cln_reorth_analytic","memo-reference.json"}],"Text"];
memo = ImportString[StringReplace[memoText,
  (prefix : RegularExpression["\"(?:lower|upper)\"\\s*:\\s*"]) ~~
  (num : RegularExpression["[0-9.]+"]) :> prefix <> "\"" <> num <> "\""], "RawJSON"]["intervals"];
parseDecimal[str_] := With[{parts = StringSplit[str, "."]},
  FromDigits[StringJoin[parts]]/10^If[Length[parts]==2,StringLength[Last[parts]],0]];
compareMemo[rows_] := KeyValueMap[Function[{name, limits}, Module[{a,b,lo,hi,k},
  k = FromDigits[StringDrop[name,1]];
  {a,b} = bounds[rows[[Quotient[k,2]+1, Mod[k,2]+1]]];
  {lo,hi} = parseDecimal /@ Lookup[limits, {"lower","upper"}];
  <|"element"->name, "relation"->Which[b<lo || hi<a,"disjoint",
      lo<=a && b<=hi,"inside", True,"overlaps"],
    "width_ratio_upper"->decimal[(b-a)/(hi-lo),True]|>
]], memo];

reference = Last[Import[FileNameJoin[{root,"results.json"}],"RawJSON"]["square"]];
compareReference[rows_] := Module[{count = Min[Length[rows], Length[reference["elements"]]]},
  MapThread[Function[{interval, display, change, roundoff},
  Module[{a,b,v,estimated},
    {a,b} = bounds[interval];
    v = SetPrecision[display, Infinity];
    estimated = Abs[v] SetPrecision[change/31 + roundoff + 2^-52, Infinity];
    Which[estimated > b-a, "estimate exceeds width",
      a<=v<=b, "contains archived point", True, "archived point outside"]
  ]], {Take[rows,count], Take[reference["elements"],count],
    Take[reference["previous_relative"],count],
    Take[reference["arithmetic_relative"],count]}, 2]
];

run[p_] := Module[{rows, tails, moments, centered, centerWidths, comparisons, record, started = AbsoluteTime[]},
  {rows, tails, moments} = square[p, cutoff, stages];
  Print["Square stages at ", p, " digits: ", Length[rows]];
  require[Length[rows] == stages, "complete square ladder"];
  comparisons = compareMemo[rows];
  If[MemberQ[Lookup[comparisons,"relation"],"disjoint"],
    Print["MEMO DISJOINT ", InputForm[comparisons]]; Exit[2]];
  centered = ladder[CenteredInterval /@ moments, CenteredInterval[point[2 Pi^2,p]]];
  Print["CenteredInterval stages at ", p, " digits: ", Length[centered]];
  centerWidths = Map[decimal[Subtract @@ Reverse[bounds[#]], True]&, centered, {2}];
  record = <|"precision"->p, "cutoff"->cutoff, "square"->Map[pack,rows,{2}],
    "scaled_square_tail_upper"->(decimal[#,True]& /@ tails),
    "centered_absolute_widths"->centerWidths,
    "slab"->analytic["slab", slabExact, slabExpected, p],
    "cylinder"->analytic["cylinder", cylinderExact, cylinderExpected, p],
    "memo"->comparisons, "archived_point_comparison"->compareReference[rows]|>;
  require[FreeQ[record["archived_point_comparison"],"archived point outside"],
    "archived points with estimated error within width"];
  Print["Run seconds: ", N[AbsoluteTime[]-started], ", peak kernel bytes: ", MaxMemoryUsed[]];
  {rows, record}
];
{low, lowRecord} = run[digits];
{high, highRecord} = run[2 digits];
require[Length[high] >= Length[low] && And @@ Flatten[
  MapThread[contains, {low, Take[high,Length[low]]}, 2]], "nested square intervals"];
json = ExportString[<|"schema_version"->2, "stage_limit"->stages,
  "arithmetic"->"Interval", "runs"->{lowRecord,highRecord}|>, "RawJSON"];
output = OpenWrite[$ScriptCommandLine[[2]], BinaryFormat -> True];
BinaryWrite[output, ToCharacterCode[StringReplace[json, "\r\n" -> "\n"] <> "\n", "UTF-8"]];
Close[output];
