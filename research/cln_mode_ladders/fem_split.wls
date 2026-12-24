(* Assemble the weak diffusion equation from individual triangular cells. *)
ClearAll[cell, experiment, reference, reciprocal];
cell[xy_] := Module[{basis, det, area, gradients},
  basis = Prepend[#, 1] & /@ xy;
  det = Det[basis];
  area = Abs[det]/2;
  gradients = Inverse[basis][[2 ;; 3]];
  {area Transpose[gradients].gradients,
   area (IdentityMatrix[3] + ConstantArray[1, {3,3}])/12}
];
reference[u_?NumericQ] := If[u==0,1/Pi,Sqrt[u] BesselI[0,Sqrt[u]]/(2 Pi BesselI[1,Sqrt[u]])];
reciprocal[a_List] := Module[{b = {1/First[a]}},
  Do[AppendTo[b, -Sum[a[[j+1]] b[[k-j+1]], {j,1,k}]/First[a]], {k,1,Length[a]-1}];
  b
];
experiment[nr_, correct_] := Module[
  {m=4 nr, points, triangles, node, coords, cells, pairs, matrices, k, mass,
   load, area, i, solve, moments, vector, series, coeff, zh, samples, errors,
   crossings, values, scale, cut},
  node[r_, j_] := 2+(r-1)m+Mod[j,m];
  scale = If[correct,Sqrt[2 Pi/(m Sin[2 Pi/m])],1];
  coords[r_,j_] := N[scale r/nr {Cos[2 Pi j/m],Sin[2 Pi j/m]}];
  points = Prepend[Flatten[Table[coords[r,j],{r,nr},{j,0,m-1}],1],{0.,0.}];
  triangles = Join[
    Table[{1,node[1,j],node[1,j+1]},{j,0,m-1}],
    Flatten[Table[{{node[r,j],node[r+1,j],node[r+1,j+1]},
                    {node[r,j],node[r+1,j+1],node[r,j+1]}},
                  {r,nr-1},{j,0,m-1}],2]];
  cells = cell[points[[#]]] & /@ triangles;
  pairs = Flatten[(Tuples[#,2]& /@ triangles),1];
  matrices = Table[
    SparseArray[Normal[GroupBy[MapThread[Rule,{pairs,Flatten[cells[[All,t]]]}],First->Last,Total]],
      {Length[points],Length[points]}], {t,2}];
  {k,mass}=matrices;
  load = mass.ConstantArray[1.,Length[points]];
  area = Total[load];
  i = 1+(nr-1)m;
  load = Take[load,i];
  k=k[[1;;i,1;;i]];
  mass=mass[[1;;i,1;;i]];
  solve=LinearSolve[k];
  vector=solve[load];
  moments = Prepend[Table[With[{m0=-load.vector},vector=-solve[mass.vector];m0],{5}],area];
  series=reciprocal[moments];
  coeff=Table[With[{c=First[series]},If[Length[series]>1,series=reciprocal[Rest[series]]];c],{6}];
  zh[u_?NumericQ] := 1/(area-u load.LinearSolve[k+u mass,load]);
  cut[u_,n_] := Fold[#2+u/#1&,coeff[[n]],Reverse[Take[coeff,n-1]]];
  samples=Table[.01 (200/.01)^(j/31),{j,0,31}];
  errors=(zh[#]-reference[#])& /@ samples;
  crossings=Cases[Partition[Transpose[{samples,errors}],2,1],
    {{a_,ea_},{b_,eb_}} /; ea eb<0 :>
      (u /. FindRoot[zh[u]-reference[u],{u,a,b},Method->"Brent"])];
  values=Table[With[{h=zh[u],z=N[reference[u]]},
    {h,z,Table[{cut[u,n]-h,h-z,cut[u,n]-z},{n,{4,5}}]}],{u,{0.,1.,8.,40.}}];
  <|"nr"->nr,"corrected"->correct,"moments"->moments,"elements"->coeff,
    "values"->values,"crossings"->crossings,"crossings_per_second"->N[crossings/(4 Pi 10^-5)]|>
];
json = ExportString[Flatten[Table[experiment[nr,correct],{nr,{10,20,40}},{correct,{False,True}}],1],"RawJSON"];
output = OpenWrite[FileNameJoin[{DirectoryName[$InputFileName],"fem_mathematica.json"}],BinaryFormat->True];
BinaryWrite[output,ToCharacterCode[StringReplace[json,FromCharacterCode[{13,10}]->FromCharacterCode[10]],"UTF-8"]];
Close[output];
