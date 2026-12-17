Needs["NDSolve`FEM`"];
SetSystemOptions["ParallelOptions" -> "MKLThreadNumber" -> 4];
$HistoryLength = 0;
$IterationLimit = Infinity;

(* Load the shared mesh and assembly definitions without running the study. *)
drumDefinitionsOnly = True;
Get["driver.wls"];
root = ExpandFileName[First[Rest[$ScriptCommandLine]]];

Do[
  Print[name];
  If[StringStartsQ[name, "gww"],
    mesh = crossed[If[name == "gww1", gww1, gww2], 4, 1];
    point = Null,
    input = Import[FileNameJoin[{root, name <> "-input.json"}], "RawJSON"];
    mesh = ToElementMesh["Coordinates" -> input["points"],
      "MeshElements" -> {TriangleElement[input["cells"]]}];
    point = input["point"]];
  {data, free} = assemble[mesh];
  Export[FileNameJoin[{root, name <> "-k.mtx"}],
    data["StiffnessMatrix"][[free,free]], "MTX"];
  Export[FileNameJoin[{root, name <> "-m.mtx"}],
    data["MassMatrix"][[free,free]], "MTX"];
  Export[FileNameJoin[{root, name <> ".json"}],
    <|"points" -> mesh["Coordinates"], "free" -> free, "point" -> point,
      "cells" -> First[ElementIncidents[mesh["MeshElements"]]]|>, "RawJSON"],
  {name, {"gww1", "gww2", "point1", "point2"}}];
