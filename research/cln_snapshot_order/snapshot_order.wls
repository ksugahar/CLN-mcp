(* Independent evaluation: three-term recursion for the CLN vectors, Hankel determinants for the
   ladder numbers and direct singular value decompositions of energy-weighted snapshots. *)
ClearAll[number, plane, angles, tilts, band, hankel, scaled, pick];
cells = 8; stages = 5; samples = 5; digits = 90;
stiff = SparseArray[{{i_, i_} /; i < cells -> 2 cells, {cells, cells} -> cells,
    {i_, j_} /; Abs[i - j] == 1 -> -cells}, {cells, cells}] // Normal;
mass = SparseArray[{{i_, i_} /; i < cells -> 4, {cells, cells} -> 2,
    {i_, j_} /; Abs[i - j] == 1 -> 1}, {cells, cells}]/(6 cells) // Normal;
start = LinearSolve[stiff, UnitVector[cells, cells]];
tau = start.mass.start/(start.stiff.start);
operator = LinearSolve[stiff, mass]/tau;
derivatives = NestList[operator.# &, start, stages + 1];
number[x_] := ToString[CForm[N[x, 20]]];

(* Monic three-term recursion in the energy product, exact rational numbers. *)
monic = {start};
Do[Module[{p = Last[monic], image, next},
   image = operator.p;
   next = image - (p.stiff.image)/(p.stiff.p) p;
   If[Length[monic] > 1, With[{q = monic[[-2]]},
     next -= (p.stiff.p)/(q.stiff.q) q]];
   AppendTo[monic, next]], {stages - 1}];
weight[plain_] := If[plain, N[IdentityMatrix[cells], digits], CholeskyDecomposition[N[stiff, digits]]];
cln[plain_] := Normalize[weight[plain].#] & /@ N[monic, digits];

(* Rows are vectors. Angles between the spaces of the first n rows, and of each row on its own. *)
angles[a_, b_] := Table[Module[{r = a[[;; n]] - (a[[;; n]].Transpose[b[[;; n]]]).b[[;; n]]},
    Sqrt[Max[0, Max[Eigenvalues[r.Transpose[r]]]]]], {n, Length[a]}];
tilts[a_, b_] := MapThread[Norm[#1 - (#1.#2) #2] &, {a, b}];
band[top_, plain_ : False] := Module[{w = weight[plain], full},
   full = Table[With[{theta = top j^2/samples^2},
      LinearSolve[IdentityMatrix[cells] + I theta operator, start]], {j, samples}];
   N[w.#, digits] & /@ Prepend[Flatten[{Re[#], Im[#]} & /@ full, 1], start]];
modes[rows_] := Module[{u, s, v}, {u, s, v} = SingularValueDecomposition[Transpose[rows], UpTo[cells]];
   {Transpose[u][[;; stages]], Diagonal[s]^2}];
pick[rows_] := Module[{rest = rows, basis = {}, order = {}, j, q},
   Do[j = First[Ordering[Norm /@ rest, -1]]; q = Normalize[rest[[j]]];
     q = Normalize[q - Total[(#.q) # & /@ basis]];
     AppendTo[basis, q]; AppendTo[order, j - 1];
     rest = Nest[(# - Outer[Times, #.q, q]) &, rest, 2], {stages}];
   {basis, order}];

(* c_k from moment determinants. *)
moments = Table[derivatives[[Quotient[j, 2] + 1]].stiff.derivatives[[j - Quotient[j, 2] + 1]], {j, 0, 2 stages - 1}];
hankel[n_, shift_] := If[n == 0, 1, Det[Table[moments[[i + j + shift + 1]], {i, 0, n - 1}, {j, 0, n - 1}]]];
numbers = Table[With[{n = Quotient[k, 2]},
    If[OddQ[k], hankel[n + 1, 1] hankel[n, 0]/(hankel[n + 1, 0] hankel[n, 1]),
      hankel[n + 1, 0] hankel[n - 1, 1]/(hankel[n, 0] hankel[n, 1])]], {k, 1, 2 stages - 1}];

reference = cln[False]; weighted = N[weight[False].#, digits] & /@ derivatives[[;; stages]];
{derivativeModes, ignore} = modes[weighted];
rows = Association[Table[
    Module[{x = band[ToExpression[top]], u, energy, u1, e1, g, order},
      {u, energy} = modes[x]; {u1, e1} = modes[Normalize /@ x]; {g, order} = pick[x];
      name -> <|"svd_mode" -> number /@ tilts[u, reference], "svd_space" -> number /@ angles[u, reference],
        "sigma_squared" -> number /@ (energy[[;; stages]]/First[energy]),
        "equal_length_mode" -> number /@ tilts[u1, reference],
        "equal_length_space" -> number /@ angles[u1, reference],
        "greedy_mode" -> number /@ tilts[g, reference],
        "greedy_space" -> number /@ angles[g, reference], "greedy_picks" -> order|>],
    {pair, {{"1/1000", "1e-3"}, {"1/100", "1e-2"}, {"1/10", "1e-1"}, {"1", "1"}, {"10", "10"}}},
    {top, {pair[[1]]}}, {name, {pair[[2]]}}] // Flatten];
result = <|"cells" -> cells, "samples" -> samples,
   "derivatives_in_order" -> number /@ tilts[Orthogonalize[weighted], reference],
   "derivatives_svd" -> <|"mode" -> number /@ tilts[derivativeModes, reference],
      "space" -> number /@ angles[derivativeModes, reference]|>,
   "derivatives_reversed" -> number /@ angles[Orthogonalize[Reverse[weighted]], reference],
   "band" -> rows, "ladder_hankel" -> (ToString[InputForm[#]] & /@ numbers),
   "mutation_plain_inner_product" -> number /@ tilts[First[modes[band[1/1000, True]]], cln[True]]|>;

(* Symbolic: the first SVD mode tilts by the sum of omega^2. x1 and x2 are in general position:
   axis 1 is x0, x1 lies in the plane of axes 1 and 2, x2 anywhere in the space of the three. *)
realPart[j_] := {d, 0, 0} - w[j]^2 {a2, p2, r2}; imaginaryPart[j_] := -w[j] {a1, p1, 0};
gram = Outer[Times, {d, 0, 0}, {d, 0, 0}] + Sum[Outer[Times, realPart[j], realPart[j]]
      + Outer[Times, imaginaryPart[j], imaginaryPart[j]], {j, 2}] /. w[j_] :> eps v[j];
mode = {1, 0, 0} + eps^2 (v[1]^2 + v[2]^2)/(3 d) {0, a1 p1/d - p2, -r2};
(* The mode must solve the eigenvalue equation up to terms of order eps^4 across x0. *)
proof = Simplify[Normal[Series[(gram.mode - (gram.mode)[[1]] mode)[[2 ;;]], {eps, 0, 3}]]];
If[proof =!= {0, 0}, Print["tilt formula failed: ", proof]; Exit[1]];
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], result, "RawJSON"];
Print["tilt formula verified; records written"];
