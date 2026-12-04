ClearAll[s, l1, l2, r1, r2, g1, g2, jacobi, impedance, tail, checks];
{g1, g2} = {1/r1, 1/r2};
jacobi = {{l1 g1, -g1 Sqrt[l1 l2]}, {-g1 Sqrt[l1 l2], l2 (g1 + g2)}};
impedance = s l1 Inverse[IdentityMatrix[2] + s jacobi][[1, 1]];
tail = r1 + 1/(1/(s l2) + 1/r2);
checks = FullSimplify[
  {impedance == 1/(1/(s l1) + 1/tail),
   jacobi[[1, 2]]^2/(l1 g1^2) == l2,
   jacobi[[2, 2]]/l2 - g1 == g2},
  Assumptions -> s > 0 && l1 > 0 && l2 > 0 && r1 > 0 && r2 > 0];
If[checks =!= {True, True, True}, Print[checks]; Exit[1]];
Print["Two-stage Cauer impedance and inverse map verified."];
