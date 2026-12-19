(* Small circular and isolated-tile controls without an FE assembly. *)
circle[z_] := If[z == 0, 1, 2 BesselI[1, Sqrt[z]]/(Sqrt[z] BesselI[0, Sqrt[z]])];
a = 2;
mode[x_, y_] := (2/a) (Sin[Pi x/a] Sin[2 Pi y/a] - Sin[2 Pi x/a] Sin[Pi y/a]);
integral = Integrate[Integrate[mode[x, y], {y, 0, x}], {x, 0, a}];
eigenvalue = 5 Pi^2/a^2;
weight = integral^2;
zeros = Table[BesselJZero[0, j], {j, 1, 4}];
spectrum = Transpose[{zeros^2, 4 Pi/zeros^2}];
heat[terms_, t_] := Total[Map[#[[2]] Exp[-t #[[1]]] &, terms]];
record = <|
  "circle" -> Map[N[ReIm[circle[#]], MachinePrecision] &, {0, I/2, 2 I}],
  "tile" -> N[{eigenvalue, weight, weight Exp[-eigenvalue/4]}, MachinePrecision],
  "disk" -> N[spectrum, MachinePrecision],
  "diskHeat" -> N[heat[spectrum, 1/4], MachinePrecision]
|>;
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], record, "RawJSON"];
