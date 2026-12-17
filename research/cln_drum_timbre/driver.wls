Needs["NDSolve`FEM`"];
SetSystemOptions["ParallelOptions" -> "MKLThreadNumber" -> 4];
$HistoryLength = 0;
$IterationLimit = Infinity;

gww1 = {{-3,1},{-1,3},{-1,1},{3,1},{3,-1},{1,-3},{1,-1},{-1,-1}};
gww2 = {{-3,1},{-3,3},{-1,3},{-1,1},{1,1},{3,-1},{1,-1},{1,-3}};
square = {{0,0},{1,0},{1,1},{0,1}};
times = N[10^Subdivide[-3, 0, 24]];

(* The union-jack grid is preserved by the reflections of the base tiles. *)
crossed[vertices_, n_, order_] := Module[{lo, hi, triangles, points, ids, cells, member},
  {lo, hi} = Transpose[MinMax /@ Transpose[vertices]];
  member = RegionMember[Polygon[N[vertices]]];
  triangles = Flatten[Table[
    With[{corners = {{i,j},{i+1,j},{i+1,j+1},{i,j+1}}/n,
          center = {i+1/2,j+1/2}/n},
      ({center, #[[1]], #[[2]]} &) /@ Partition[Append[corners, First[corners]], 2, 1]],
    {i,n lo[[1]],n hi[[1]]-1}, {j,n lo[[2]],n hi[[2]]-1}], 2];
  triangles = Select[triangles, member[N[Mean[#]]] &];
  points = DeleteDuplicates[Flatten[triangles, 1]];
  ids = AssociationThread[points, Range[Length[points]]];
  cells = Map[ids, triangles, {2}];
  MeshOrderAlteration[ToElementMesh["Coordinates" -> N[points],
    "MeshElements" -> {TriangleElement[cells]}], order]
];

assemble[mesh_] := Module[{nr, vd, sd, coeff, data, coords, free},
  nr = ToNumericalRegion[mesh];
  vd = NDSolve`VariableData[{"DependentVariables", "Space"} -> {{u}, {x,y}}];
  sd = NDSolve`SolutionData["Space" -> nr];
  coeff = InitializePDECoefficients[vd, sd, "DiffusionCoefficients" -> {{-IdentityMatrix[2]}},
    "LoadCoefficients" -> {{1}}, "MassReactionCoefficients" -> {{1}}];
  data = DiscretizePDE[coeff, InitializePDEMethodData[vd, sd], sd];
  coords = mesh["Coordinates"];
  free = Complement[Range[Length[coords]], Union[Flatten[ElementIncidents[mesh["BoundaryElements"]]]]];
  {data, free}
];

run[mesh_, count_] := Module[{data, free, k, m, b, solver, rhs, sol, direct, residuals, total},
  {data, free} = assemble[mesh];
  k = data["StiffnessMatrix"][[free,free]];
  m = data["MassMatrix"][[free,free]];
  b = Normal[Flatten[data["LoadVector"]]][[free]];
  total = Total[Flatten[data["LoadVector"]]];
  solver = LinearSolve[k, Method -> "Multifrontal"];
  rhs = b;
  residuals = {};
  direct = Table[
    sol = solver[rhs];
    AppendTo[residuals, Norm[k.sol-rhs]/Norm[rhs]];
    rhs = m.sol;
    b.sol, {6}];
  Export[FileNameJoin[{out, "stiffness.mtx"}], k, "MTX"];
  Export[FileNameJoin[{out, "mass.mtx"}], m, "MTX"];
  If[Max[residuals] > 10^-6, Print["Residual failure"]; Exit[2]];
  <|"dofs" -> Length[free], "area" -> total, "load" -> b,
    "moments" -> direct, "linear_residuals" -> residuals|>
];

If[!TrueQ[drumDefinitionsOnly],
args = Rest[$ScriptCommandLine];
out = ExpandFileName[First[args]];
py = FileNameJoin[{Directory[], "spectrum.py"}];
cases = <|"gww1" -> gww1, "gww2" -> gww2, "square" -> square,
  "chapman_square" -> square, "chapman_rect" -> {{0,0},{2,0},{2,1},{0,1}},
  "chapman_tri1" -> {{0,0},{2,0},{0,2}}, "chapman_tri2" -> {{0,0},{2,0},{1,1}}|>;
Do[
  {n,p} = level;
  Print[{name,n,p}];
  mesh = If[name == "disk", ToElementMesh[Disk[], MaxCellMeasure -> 1./(4 n^2), "MeshOrder" -> p],
    crossed[cases[name], n, p]];
  If[mesh["MeshOrder"] != p, Print["Unexpected mesh order"]; Exit[2]];
  If[name == "gww1" && n == 4 && p == 1,
    Export[FileNameJoin[{out, "mesh.json"}], <|"points" -> mesh["Coordinates"],
      "triangles" -> First[ElementIncidents[mesh["MeshElements"]]]|>, "RawJSON"]];
  row = Join[<|"name" -> name, "n" -> n, "order" -> p, "version" -> $Version|>, run[mesh, If[n == 16, 240, 100]]];
  If[StringStartsQ[name, "gww"] && n == 4 && p == 1,
    {ev, ef} = NDEigensystem[{-Laplacian[u[x,y], {x,y}],
       DirichletCondition[u[x,y] == 0, True]}, u, Element[{x,y}, mesh], 30,
       Method -> {"SpatialDiscretization" -> {"FiniteElement", "InterpolationOrder" -> {u -> p}}}];
    AssociateTo[row, "wolfram_lambda" -> Sort[ev]]];
  Export[FileNameJoin[{out, "direct.json"}], row, "RawJSON"];
  proc = RunProcess[{"python", py, out, ToString[If[n == 12, 160, 100]]}];
  If[proc["ExitCode"] != 0, Print[proc]; Exit[2]];
  CopyFile[FileNameJoin[{out, "eigen.json"}],
    FileNameJoin[{out, StringRiffle[{name, ToString[n], ToString[p]}, "-"] <> ".json"}],
    OverwriteTarget -> True],
  {name, Rest[args]}, {level, {{4,1},{4,2},{8,2},{12,2}}}];
];
