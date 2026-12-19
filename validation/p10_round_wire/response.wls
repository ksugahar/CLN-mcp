(* Independent physical round-wire reference, using modified Bessel functions. *)
wireImpedance[s_, a_, sigma_, mu_] := Module[{z = s mu sigma a^2, rdc},
  rdc = 1/(Pi sigma a^2);
  If[z == 0, rdc, rdc Sqrt[z] BesselI[0, Sqrt[z]]/(2 BesselI[1, Sqrt[z]])]
];
wireElements[n_, a_, sigma_, mu_] := Table[
  If[EvenQ[j], (j + 1)/(Pi sigma a^2), mu/(4 Pi (j + 1))],
  {j, 0, n}
];
cases = {
  {0, 2, 3, 5, 0},
  {1/120000000, 2, 3, 5, 2},
  {1/1200000, 2, 3, 5, 4},
  {1/7 + 2 I/5, 3/2, 4, 1/3, 5}
};
exactJSON[x_] := N[x, MachinePrecision];
record = Map[
  Function[c, With[{s = c[[1]], a = c[[2]], sigma = c[[3]], mu = c[[4]], n = c[[5]]},
    <|"s" -> exactJSON[ReIm[s]], "radius" -> exactJSON[a],
      "sigma" -> exactJSON[sigma], "mu" -> exactJSON[mu], "n" -> n,
      "z" -> exactJSON[ReIm[wireImpedance[s, a, sigma, mu]]],
      "elements" -> exactJSON[wireElements[n, a, sigma, mu]]|>
  ]],
  cases
];
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], record, "RawJSON"];
