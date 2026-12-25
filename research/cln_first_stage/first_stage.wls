(* Exact statements on the first stage and the K product. Ladder elements come
   from the continued fraction of the impedance, not from the field recursion. *)
ip[f_, g_] := Integrate[Expand[r f g], {r, 0, 1}];
(* 1. Which weights leave the port in the first mode for every load? *)
a = Array[A, {3, 3}]; x = Array[X, 3];
onlyMultiple = Module[{sol},
  sol = First[Solve[Thread[DeleteCases[Flatten[CoefficientList[Cross[a.x, x], x]], 0] == 0], Rest[Flatten[a]]]];
  (a /. sol) === A[1, 1] IdentityMatrix[3]];
(* 2. Uniform cylinder with zero surface temperature, k = rho c = a = 1. *)
(* K T = f in cylindrical coordinates, by exact integration. *)
poisson[f_] := Module[{flux, t}, flux = Expand[Integrate[Expand[t f /. r -> t], {t, 0, r}]/r];
  Expand[Integrate[flux /. r -> t, {t, r, 1}]]];
uniform = Module[{q = 1/Pi, h = 0, out = {}, t, res, c},
  Do[t = poisson[q]; res = 2 Pi ip[q, t]; h = Expand[h + t/res]; c = 2 Pi ip[h, h];
    AppendTo[out, {res, c}]; q = Expand[q - h/c], {4}];
  out === Table[{1/(8 (n + 1)^5 Pi), (n + 1)^2 (n + 2)^2 Pi/(2 n + 3)}, {n, 0, 3}]];
(* 3. The same matrices as first_stage.py, in rational numbers. *)
cylinder[core_, outer_, cooling_] := Module[{n = 16, k, m, l, p, q, d = 1/16, s},
  k = m = ConstantArray[0, {17, 17}]; l = ConstantArray[0, 17];
  Do[p = (i - 1)/n; q = i/n; s = {i, i + 1};
    k[[s, s]] += If[i <= 10, core, outer] (p + q)/(2 d) {{1, -1}, {-1, 1}};
    m[[s, s]] += If[i <= 10, 1, 2] d/12 {{3 p + q, p + q}, {p + q, p + 3 q}};
    If[i > 14, l[[s]] += d/6 {2 p + q, p + 2 q}], {i, n}];
  k[[17, 17]] += cooling; {k, m, l/Total[l]}];
reciprocal[z_List] := Module[{b = {1/z[[1]]}},
  Do[AppendTo[b, -Sum[z[[j + 1]] b[[k - j + 1]], {j, k}]/z[[1]]], {k, Length[z] - 1}]; b];
(* Z = 1/(1/R + 1/(1/(s C) + Z')), from the moments of Z at s = 0. *)
fraction[moments_, count_] := Module[{z = moments, y, w, rr = {}, cc = {}},
  Do[AppendTo[rr, z[[1]]]; y = Rest[reciprocal[z]]; AppendTo[cc, y[[1]]];
    If[k < count, z = Rest[reciprocal[y]]], {k, count}];
  <|"R" -> rr, "C" -> cc|>];
moments[k_, m_, l_, count_] := Module[{v = LinearSolve[k, l], out = {}},
  Do[AppendTo[out, (-1)^j l.v]; v = LinearSolve[k, m.v], {j, 0, count - 1}]; out];
{K, M, load} = cylinder[20, 1, 10]; {K2, M2, load2} = cylinder[4, 3, 10];
x0 = LinearSolve[K, load]; other = LinearSolve[K2, load]; R0 = load.x0;
tau = (x0.M.x0)/(x0.K.x0);
state = LinearSolve[K + M, load + M.Range[0, 1, 1/16]]; port = load.state;
cln = fraction[moments[K, M, load, 8], 4];
pairing = <|"itself/R0" -> x0.K.x0/R0, "state/port" -> x0.K.state/port,
  "next/(R0^2 C1)" -> x0.K.LinearSolve[K, M.x0]/(R0^2 cln["C"][[1]])|>;
constants = <|"first and K changed together" -> other.K2.state/port,
  "only K changed" -> x0.K2.state/port, "only first changed" -> other.K.state/port|>;
(* Modes: eigenvectors of the snapshot Gram matrix, 60 digits. *)
digits = 60; band = {1/10, 1, 10, 100, 1000};
shots = Transpose[Flatten[Table[Module[{v = LinearSolve[N[K + I w/tau M, digits], load]}, {Re[v], Im[v]}], {w, band}], 1]];
svd[v_, w_, count_] := Module[{e, u}, {e, u} = Eigensystem[(# + Transpose[#])/2 &[Transpose[v].w.v]];
  Transpose[Table[v.u[[j]]/Sqrt[e[[j]]], {j, count}]]];
gram[v_, w_] := Transpose[Orthogonalize[Transpose[v], #1.w.#2 &]];
spread[v_] := Module[{p = Transpose[v].load}, Norm[Rest[p]]/Norm[p]];
weights = <|"dissipation" -> K, "storage" -> M, "nodal" -> IdentityMatrix[17]|>;
ordered = Transpose[Join[{N[x0, digits]}, Transpose[shots][[{1, 6, 9}]]]];
first = N[x0/Sqrt[x0.K.x0], digits];
basis = Transpose[Join[{first}, Transpose[svd[shots - Outer[Times, first, first.K.shots], K, 3]]]];
project[v_] := {Transpose[v].K.v, Transpose[v].M.v, Transpose[v].load};
pod = fraction[moments[Sequence @@ project[basis], 8], 4];
plain = project[svd[shots, K, 4]];
impedance[{k_, m_, l_}, s_] := l.LinearSolve[N[k + s m, 40], l];
ladderZ[e_, s_] := Fold[1/(1/#2[[1]] + 1/(1/(s #2[[2]]) + #1)) &, 0, Reverse[Transpose[{e["R"], e["C"]}]]];
points = I 10^(Range[-2, 6]/2)/tau;
worst[f_] := Max[Abs[(f[#]/impedance[{K, M, load}, #] - 1) & /@ points]];
(* 4. No cooling: heat balance and internal part. *)
{Ki, Mi, li} = cylinder[20, 1, 0]; one = ConstantArray[1, 17]; total = one.Mi.one;
border = Mi.one;
w0 = Most[LinearSolve[Append[MapThread[Append, {Ki, border}], Append[border, 0]], Append[li - border/total, 0]]];
null = Transpose[NullSpace[{border}]];
inner = {Transpose[null].Ki.null, Transpose[null].Mi.null, Transpose[null].li};
{zfull, zparts} = Together /@ {li.LinearSolve[Ki + 3 Mi, li], 1/(3 total) + inner[[3]].LinearSolve[inner[[1]] + 3 inner[[2]], inner[[3]]]};
(* 5. Uniform cylinder with heat transfer, g = k/(h a), symbolic in g. *)
times[u_, v_] := Table[Together[Sum[u[[j]] v[[i - j + 1]], {j, i}]], {i, Length[u]}];
inverse[z_List] := Module[{b = {Together[1/z[[1]]]}},
  Do[AppendTo[b, Together[-Sum[z[[j + 1]] b[[i - j + 1]], {j, i}]/z[[1]]]], {i, Length[z] - 1}]; b];
mean = Rest[-times[Table[4^-i/(i! (i + 1)!), {i, 0, 12}],
     inverse[Table[4^-i/i!^2 + g If[i == 0, 0, 2 4^-i/((i - 1)! i!)], {i, 0, 12}]]]]/Pi;
convection = Module[{z = mean, y, rr = {}, cc = {}},
  Do[AppendTo[rr, z[[1]]]; y = Rest[inverse[z]]; AppendTo[cc, y[[1]]];
    If[i < 6, z = Rest[inverse[y]]], {i, 6}]; {rr, cc}];
pn[n_] := 1 + 2 n (n + 1) g; bn[n_] := 1 + 2 n (n + 2) g + 4/3 (n (n + 2) g)^2;
formula = {Table[pn[n] pn[n + 1]/(8 Pi (n + 1)^5 bn[n]^2), {n, 0, 5}],
   Table[Pi (n + 1)^2 (n + 2)^2 bn[n] bn[n + 1]/((2 n + 3) pn[n + 1]^2), {n, 0, 5}]};
warm = Module[{t = (1 - r^2)/(4 Pi) + g/(2 Pi)}, (* steady temperature of unit heating *)
  {2 Pi Integrate[r t/Pi, {r, 0, 1}], 2 Pi Integrate[r D[t, r]^2, {r, 0, 1}], 2 Pi (t /. r -> 1)^2/g}];
impedanceOne = (1 - 2 BesselI[1, q]/(q (BesselI[0, q] + g q BesselI[1, q])))/(Pi q^2);
separated = FullSimplify[1/impedanceOne - Pi q^2 - 1/(g/(2 Pi) + BesselI[2, q]/(2 Pi q BesselI[1, q]))] === 0;
(* 6. Insulated body plus cooling added afterwards, exact in h. *)
surface = UnitVector[17, 17];
solveBody[f_] := Most[LinearSolve[Append[MapThread[Append, {Ki, border}], Append[border, 0]], Append[f, 0]]];
wq = solveBody[li - border/total]; ws = solveBody[surface - border/total];
span = Transpose[{one, wq, ws, solveBody[Mi.wq], solveBody[Mi.ws]}];
body = {Transpose[span].Ki.span, Transpose[span].Mi.span, Transpose[span].li, Transpose[span].surface};
steady[k_, l_] := l.LinearSolve[k, l];
cooled[h_] := Ki + h KroneckerProduct[surface, surface];
cooledBody[h_] := body[[1]] + h KroneckerProduct[body[[4]], body[[4]]];
steadyExact = And @@ Table[steady[cooledBody[h], body[[3]]] === steady[cooled[h], li], {h, {1/10, 1, 10, 100, 1000}}];
outside = Association[Table[Module[{h = pair[[2]], v, t, pts},
    v = LinearSolve[cooled[h], li]; t = (v.Mi.v)/(li.v); pts = I 10^(Range[-2, 6]/2)/t;
    pair[[1]] -> Max[Abs[impedance[{cooledBody[h], body[[2]], body[[3]]}, #]/impedance[{cooled[h], Mi, li}, #] - 1 & /@ pts]]],
   {pair, {{"0.1", 1/10}, {"1", 1}, {"10", 10}, {"100", 100}, {"1000", 1000}}}]];
(* 7. The steps of the proof for every n, with symbolic n. *)
sn[n_] := (n + 1)^2 bn[n]; lead = -(2 n + 1) pn[n]/(4 (n + 1)^2 (2 (2 n + 1)/(n + 1)) sn[n]);
everyStage = sn[0] === 1 && Simplify[{sn[n] - sn[n - 1] - (2 n + 1) pn[n]^2,
     -lead pn[n + 1]/sn[n]/Pi - pn[n] pn[n + 1]/(8 Pi (n + 1)^5 bn[n]^2),
     Pi/(1/sn[n] - 1/sn[n + 1]) - Pi (n + 1)^2 (n + 2)^2 bn[n] bn[n + 1]/((2 n + 3) pn[n + 1]^2)}] === {0, 0, 0};
symbolic = <|"elements_for_every_n" -> everyStage, "convection_elements" -> (Simplify[convection - formula] === ConstantArray[0, {2, 6}]),
  "surface_loss_completes_R0" -> TrueQ[Simplify[warm[[1]] - warm[[2]] - warm[[3]]] === 0 && Simplify[warm[[2]]/warm[[1]] - 1/(1 + 4 g)] === 0],
  "separated_heat_transfer" -> separated, "steady_for_every_h" -> steadyExact,
  "only_multiples_of_K" -> onlyMultiple, "uniform_cylinder" -> uniform,
  "pairing" -> (Values[pairing] === {1, 1, 1}),
  "constants_changed_together" -> (constants["first and K changed together"] === 1),
  "insulated_split" -> (zfull === zparts), "internal_resistance" -> (w0.Ki.w0 === li.w0),
  "uniform_state_has_no_loss" -> (Ki.one === 0 one)|>;
record = Join[<|"symbolic" -> symbolic|>, N[<|"tau" -> tau, "R0" -> R0, "pairing" -> pairing, "constants" -> constants,
  "port_spread" -> <|"first stage kept" -> (spread[gram[ordered, #]] & /@ weights),
    "SVD of all snapshots" -> (spread[svd[shots, #, 4]] & /@ weights)|>,
  "cln" -> cln, "pod" -> pod, "R0_of_plain_svd/R0" -> plain[[3]].LinearSolve[plain[[1]], plain[[3]]]/R0,
  "largest_error" -> <|"cln" -> worst[ladderZ[cln, #] &], "pod" -> worst[ladderZ[pod, #] &],
    "plain svd" -> worst[impedance[plain, #] &]|>,
  "convection" -> <|"R" -> (formula[[1]] /. g -> 1), "C" -> (formula[[2]] /. g -> 1)|>, "cooling_outside" -> outside,
  "insulated" -> Join[<|"capacity" -> total, "R1" -> w0.Ki.w0, "port_of_w0" -> li.w0|>,
    fraction[moments[Sequence @@ inner, 8], 4]]|>, MachinePrecision]];
record = record /. v_Real /; Abs[v] < 10^-30 -> 0.;
stream = OpenWrite[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], BinaryFormat -> True];
BinaryWrite[stream, ToCharacterCode[
    StringReplace[StringTrim[ExportString[record, "RawJSON"]], {"\r\n" -> "\n", "\r" -> "\n"}] <> "\n",
    "UTF-8"], "Byte"];
Close[stream];
