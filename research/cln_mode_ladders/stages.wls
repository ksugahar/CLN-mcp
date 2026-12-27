(* Legendre tau on [0,1]. Suppress just the highest residual mode. *)
SetDirectory[DirectoryName[$InputFileName]];
n = 48;
prec = 150;
eye = IdentityMatrix[n];
der = SparseArray[Band[{1,2}] -> Range[n-1], {n,n}];
leg = CoefficientList[LegendreP[n-1,2 x-1],x];
project = Most[eye] - Outer[Times,Most[leg]/Last[leg],Last[eye]];
zero = ConstantArray[0,n];
surface = ConstantArray[1,n];
gram = N[HilbertMatrix[n],prec];
mid = N[2^-Range[0,n-1],prec];
norm[y_] := y.gram.y;
fields[type_, parity_] := Module[
  {op,bc,solve,e=zero,h=zero,other=zero,source=zero,delta,r,l,rows},
  op = ArrayFlatten[{{der,-4 eye},{-eye,der}}];
  bc = {If[parity=="E",Join[zero,First[eye]],Join[First[eye],zero]],
        If[type==2,Join[surface,zero],Join[zero,surface]]};
  solve = LinearSolve[N[Join[project.Take[op,n],project.Take[op,-n],bc],prec]];
  rows = Table[
    delta = solve[Join[project.If[type==2,source,zero],
                       project.If[type==1,source,zero],{0,Boole[j==1]}]];
    e += Take[delta,n];
    h += Take[delta,-n];
    If[type==2,
      r = 1/(norm[e]+4 norm[h]);
      other += r h;
      l = norm[other];
      source = other/l;
      {r,1/l,mid.e,mid.h,mid.other},
      l = norm[h]+norm[e]/4;
      other += e/(4 l);
      r = 1/norm[other];
      source = r other;
      {1/l,r,mid.h,mid.e/4,mid.other}],
    {j,3}];
  If[Abs[rows[[1,1]]-2 If[Xor[type==1,parity=="H"],Tanh[2],Coth[2]]]>10^-43,Exit[2]];
  rows];
(* Scale entire branch families independently and differentiate the port. *)
areas[type_,co_] := Module[{z=0,i,branch},
  Do[If[Xor[OddQ[i],type==1],
    z += a co[[i]] If[type==1,u/(u-4),1],
    branch = b If[type==2,u-4,u]/co[[i]];
    z = If[z===0,branch,z branch/(z+branch)]],{i,Length[co],1,-1}];
  {D[z,a],D[z,b],u D[z,u]} /. {a->1,b->1,u->8}];
data = <||>;
Do[rows = fields[type,p];
   data[p<>ToString[type]] = rows;
   data["tiles"<>p<>ToString[type]] = areas[type,Flatten[rows[[All,1;;2]]]],
   {type,{1,2}},{p,{"E","H"}}];
data["ordinary"] = areas[0,Range[1,11,2]];
(* Condense four identical two-node elements from the free end. *)
diag = 4+u/12;
off = -4+u/24;
zh = Cancel[u/Nest[diag-off^2/(diag+#)&,0,4]];
line = Normal[Series[zh,{u,4,1}]];
dc = zh /. u->4;
data["fe"] = Table[{u,zh,dc,line} /. u->s,{s,{2,4,8}}];
data["crossing"] = u /. FindRoot[Sqrt[u] Coth[Sqrt[u]]==dc,{u,4},WorkingPrecision->65];
Export["stages_mathematica.json",N[data,MachinePrecision],"RawJSON"];
