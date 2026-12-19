(* Evaluate the finite coax response and an independent field-energy balance. *)
{a, b, h, sigma, mu} = {2, 5, 3, 7, 1/3};
omega = 1/30;
kappa = Sqrt[I omega mu sigma];
j[r_] := kappa BesselI[0, kappa r]/(2 Pi a BesselI[1, kappa a]);
mag[r_] := BesselI[1, kappa r]/(2 Pi a BesselI[1, kappa a]);
wall = mu h Log[b/a]/(2 Pi);
impedance = h j[a]/sigma + I omega wall;
loss = h/sigma NIntegrate[Abs[j[r]]^2 2 Pi r, {r, 0, a}, WorkingPrecision -> 40];
internal = mu h NIntegrate[Abs[mag[r]]^2 2 Pi r, {r, 0, a}, WorkingPrecision -> 40];
external = mu h NIntegrate[1/(2 Pi r), {r, a, b}, WorkingPrecision -> 40];
record = <|
  "geometry" -> N[{a, b, h, sigma, mu}, MachinePrecision],
  "omega" -> N[omega, MachinePrecision],
  "dc" -> N[h/(Pi a^2 sigma), MachinePrecision],
  "dcSlope" -> N[mu h/(8 Pi) + wall, MachinePrecision],
  "impedance" -> N[ReIm[impedance], MachinePrecision],
  "field" -> N[{loss, internal, external}, MachinePrecision]
|>;
Export[FileNameJoin[{DirectoryName[$InputFileName], "mathematica.json"}], record, "RawJSON"];
