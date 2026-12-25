(* The locally heated cylinder of radiation.py with ring cells and the midpoint
   rule. No finite elements, no modes and a different time integration. *)
a = 0.025; length = 0.05; k = 30.; c = 7800*650.; ambient = 293.15; stefan = 5.670374*^-8;
h = 15.; e = 0.8; depth = 0.004; width = 0.015;
law[x_] := h x + e stefan ((x + ambient)^4 - ambient^4);
slope[x_] := h + 4 e stefan (x + ambient)^3;
primitive[r_] := Exp[2 (r - a)/depth] (r depth/2 - depth^2/4);
chain[g_] := SparseArray[{Band[{1, 1}] -> Append[g, 0.] + Prepend[g, 0.], Band[{1, 2}] -> -g, Band[{2, 1}] -> -g}, {1, 1} (Length[g] + 1)];
solve[nr_, nz_, steps_] := Module[{dt = 120./steps, rf, zf, rc, zc, ring, dz, volume, heat, conduct, behind, area, half, pick, face,
    t, m, delta, y, power, jac, out = {}, even},
  rf = a (1 - (1 - Range[0, nr]/nr)^1.6); zf = length Range[0, nz]/nz;
  {rc, zc} = (Most[#] + Rest[#])/2. & /@ {rf, zf}; ring = Pi (Rest[rf]^2 - Most[rf]^2); dz = Differences[zf];
  volume = Flatten[KroneckerProduct[ring, dz]];
  heat = Flatten[KroneckerProduct[Differences[primitive /@ rf], Differences[Erf[zf/width]]]]; heat = heat/Total[heat];
  conduct = KroneckerProduct[chain[2 Pi k rf[[2 ;; nr]]/Differences[rc]], DiagonalMatrix[SparseArray[dz]]] +
    KroneckerProduct[DiagonalMatrix[SparseArray[ring]], chain[k/Differences[zc]]];
  (* Cells behind the side and behind the end face; the corner cell has both. *)
  behind = Join[(nr - 1) nz + Range[nz], nz Range[nr]]; area = Join[2 Pi a dz, ring];
  half = k/Join[ConstantArray[a - Last[rc], nz], ConstantArray[length - Last[zc], nr]];
  pick = SparseArray[Transpose[{Range[nr + nz], behind}] -> 1., {nr + nz, nr nz}];
  face[x_] := Nest[# - (law[#] - half (x - #))/(slope[#] + half) &, x, 8];
  even[{u_, v_}, {p_, q_}] := u + (u - v) p^2/(q^2 - p^2);     (* value on a symmetry line *)
  t = ConstantArray[0., nr nz];
  Do[power = If[n dt < 60 + dt/2, 4000. (1 + 0.4 Sign[Sin[2 Pi (n - 1/2) dt/10]]), 0.];
   m = t; delta = {1.};
   Do[y = face[pick . m];
    jac = conduct + DiagonalMatrix[SparseArray[2 c volume/dt + (area slope[y] half/(slope[y] + half)) . pick]];
    delta = LinearSolve[jac, 2 c volume (m - t)/dt + conduct . m - power heat + (area law[y]) . pick];
    m = m - delta; If[Max[Abs[delta]] < 10.^-7, Break[]], {20}];
   If[Max[Abs[delta]] >= 10.^-7, Abort[]];
   t = 2 m - t;
   If[n == steps/2 || n == steps, y = face[pick . t];
    AppendTo[out, {even[y[[{1, 2}]], zc[[{1, 2}]]], Interpolation[Transpose[{zc, y[[;; nz]]}], length/2],
      even[y[[nz + {1, 2}]], rc[[{1, 2}]]]}]], {n, steps}];
  out];
LaunchKernels[2]; DistributeDefinitions["Global`"];
{coarse, fine} = ParallelMap[solve @@ # &, {{20, 22, 960}, {40, 44, 1440}}, Method -> "FinestGrained"];
CloseKernels[];
record = <|"places" -> fine, "grid_change" -> Max[Abs[fine - coarse]]|>;
stream = OpenWrite[FileNameJoin[{DirectoryName[$InputFileName], "billet_mathematica.json"}], BinaryFormat -> True];
BinaryWrite[stream, ToCharacterCode[
    StringReplace[StringTrim[ExportString[record, "RawJSON"]], {"\r\n" -> "\n", "\r" -> "\n"}] <> "\n",
    "UTF-8"], "Byte"];
Close[stream];
