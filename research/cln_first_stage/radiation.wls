(* The heated cylinder of radiation.py by control volumes and an adaptive ODE
   solver. No finite elements, no modes and a different time integration. *)
a = 0.025; k = 30.; c = 7800*650.; ambient = 293.15; stefan = 5.670374*^-8; depth = 0.004;
primitive[r_] := Exp[2 (r - a)/depth] (r depth/2 - depth^2/4);
solve[n_, h_, e_] := Module[{face, center, area, volume, heat, exchange, rhs, u, run, hot, cold, surface, port, flux},
  face = a (1 - (1 - Range[0, n]/n)^1.5); center = (Most[face] + Rest[face])/2.;
  area = 2 Pi face; volume = Pi (Rest[face]^2 - Most[face]^2);
  heat = Differences[primitive /@ face]; heat = heat/Total[heat];
  exchange = k area[[2 ;; n]]/Differences[center];
  flux[t_] := h t + e stefan ((t + ambient)^4 - ambient^4);
  (* Surface temperature: conduction over the last half cell equals the flux. *)
  surface[t_?NumericQ] := Module[{x = t}, Do[x = x - (flux[x] - k (t - x)/(a - Last[center]))/
        (h + 4 e stefan (x + ambient)^3 + k/(a - Last[center])), {8}]; x];
  rhs[v_?VectorQ, p_] := Module[{q = exchange Differences[v]},
    (Append[q, -Last[area] flux[surface[Last[v]]]] - Prepend[q, 0.] + p heat)/(c volume)];
  run[v0_, p_, t0_, t1_] := NDSolveValue[{u'[t] == rhs[u[t], p], u[t0] == v0}, u, {t, t0, t1},
    Method -> "BDF", AccuracyGoal -> 6, PrecisionGoal -> 8, MaxSteps -> 10^5];
  hot = run[ConstantArray[0., n], 190000., 0, 40]; cold = run[hot[40], 0., 40, 120];
  With[{states = {hot[10], hot[40], cold[60], cold[120]}},
   <|"surface" -> (surface[Last[#]] & /@ states), "port" -> (heat.# & /@ states)|>]];
case[h_, e_] := With[{coarse = solve[100, h, e], fine = solve[200, h, e]},
  Join[fine, <|"grid_change" -> Max[Abs[fine["surface"] - coarse["surface"]]]|>]];
LaunchKernels[3];
DistributeDefinitions[solve, case, a, k, c, ambient, stefan, depth, primitive];
record = AssociationThread[{"convection", "radiation", "both strong"} ->
   ParallelMap[case @@ # &, {{15., 0.}, {15., 0.8}, {2000., 0.8}}, Method -> "FinestGrained"]];
CloseKernels[];
stream = OpenWrite[FileNameJoin[{DirectoryName[$InputFileName], "radiation_mathematica.json"}], BinaryFormat -> True];
BinaryWrite[stream, ToCharacterCode[
    StringReplace[StringTrim[ExportString[record, "RawJSON"]], {"\r\n" -> "\n", "\r" -> "\n"}] <> "\n",
    "UTF-8"], "Byte"];
Close[stream];
