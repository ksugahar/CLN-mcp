(* Independent symbolic radial profiles and Cauer series extraction. *)
modes = {"slab E","slab H","cylinder E","cylinder H","cylinder Hn","sphere Hnm"};
params[mode_,n_] := Switch[mode,
 "slab E",{0,0,0,0},"slab H",{0,1,0,0},
 "cylinder E",{1,0,0,0},"cylinder H",{1,1,1,0},
 "cylinder Hn",{1,n,0,n^2},"sphere Hnm",{2,n,1,n(n+1)}];
startsR[mode_] := StringEndsQ[mode," E"];
regular[p_,l_,u_,x_] := x^l Hypergeometric0F1[(p+2 l+1)/2,u x^2/4];
zexact[mode_,u_,n_] := Module[{p,l,c,a,f},
 {p,l,c,a}=params[mode,n];
 f=regular[p,l,u,x];
 u (f /. x->1)/((D[f,x]+c f/x) /. x->1)
];
stages[mode_,n_,count_] := Module[{p,l,c,a,k=0,potential,e,h,r,energy},
 {p,l,c,a}=params[mode,n];
 potential=If[startsR[mode],0,x^l/(l+c)];
 Table[
  If[OddQ[i]===startsR[mode],
   e=Expand[x^l JacobiP[k,0,(p+2 l-1)/2,2 x^2-1]];
   If[k==0,potential=0]; k++;
   energy=Integrate[Expand[x^p e^2],{x,0,1}];
   potential+=Sum[Coefficient[e,x,j](x^(j+2)-x^l)/
     (energy ((j+2)(j+p+1)-l(l+p-1))),{j,l,Exponent[e,x],2}];
   {"R",e,0,1/energy},
   h=Expand[D[potential,x]+c potential/x];
   r=If[a==0,0,Expand[potential/x]];
   {"L",h,r,Integrate[Expand[x^p(h^2+a r^2)],{x,0,1}]}
  ],{i,count}]
];
cf[cs_,y_] := Fold[#2+y/#1&,Last[cs],Reverse[Most[cs]]];
shifted[mode_,n_,s0_,form_,count_,precision_] := Module[
 {u,g,series,order,base,data={},p0,l0,c0,a0,b0,derivative,surface},
 u=If[form=="v",s0/(1+y),s0+y];
 (* Expand the radial solution about u0 using its differential equation. *)
 {p0,l0,c0,a0}=params[mode,n];
 b0=(p0+2 l0+1)/2;
 base=Table[N[Hypergeometric0F1[b0+j,s0/4]/(4^j Pochhammer[b0,j] j!),precision],
            {j,0,count}];
 order=count-1;
 g=Sum[base[[j+1]] (u-s0)^j,{j,0,count}];
 derivative=Sum[(j+1)base[[j+2]] (u-s0)^j,{j,0,order}];
 surface=(l0+c0)g+2 u derivative;
 series=Switch[form,"q",surface/g,"v",g/surface,_,u g/surface];
 series=Series[series,{y,0,order}];
 While[order>=0,
   AppendTo[data,SeriesCoefficient[series,{y,0,0}]];
   If[order>0,series=1/Sum[SeriesCoefficient[series,{y,0,j}] y^(j-1),{j,1,order}] + O[y]^order];
   order--];
 data
];
fieldValues[mode_,n_,u_,x0_,count_,data_] := Module[
 {cs,z,v=1,i,e=0,h=0,r=0,first,second,weight,kind,energy},
 cs=(If[#[[1]]=="R",#[[4]],1/#[[4]]]& /@ Take[data,count]);
 z=cf[cs,u];
 i=If[startsR[mode],1/z,z/u];
 Do[
   {kind,first,second,energy}=data[[j]] /. x->x0;
   If[kind=="R",
      weight=If[j<=count,i cs[[j]],v]; e+=weight first; v-=weight,
      weight=If[j<=count,v cs[[j]]/u,i]; h+=weight first; r+=weight second; i-=weight
   ],{j,count+1}];
 {e,h,r}
];
exactFields[mode_,n_,u_,x0_] := Module[{p,l,c,a,e},
 {p,l,c,a}=params[mode,n];
 e=regular[p,l,u,x]/regular[p,l,u,1];
 {e,(D[e,x]+c e/x)/u,If[a==0,0,e/(x u)]} /. x->x0
];
pair[z_] := N[{Re[z],Im[z]}];
modeRecord[mode_,n_] := Module[{data,cs,z,u0,point,bounds,shiftData},
 data=stages[mode,n,25];
 cs=(If[#[[1]]=="R",#[[4]],1/#[[4]]]& /@ data);
 z[u_,k_] := If[startsR[mode],cf[Take[cs,k],u],u/cf[Take[cs,k],u]];
 bounds=Table[N[(z[200,k]-zexact[mode,N[200,70],n]) ,40],{k,2,11}];
 shiftData=Table[
   Table[With[{co=shifted[mode,n,u0,form,9,80]},
       <|"shift"->N[u0],"form"->form,"coefficients"->N[co],
         "cuts"->Table[With[{c=cf[Take[co,k],If[form=="v",u0/point-1,point-u0]]},
           N[Switch[form,"q",point/c,"v",point c,_,c]]],{point,{3 u0/10,4 u0}},{k,9}]|>],
     {form,{"2","q","v"}}],{u0,{1/100,10}}];
 <|"mode"->mode,"n"->n,"kappas"->Take[cs,24],
   "energy"->N[data[[1;;8,4]]],
   "impedance"->pair[N[zexact[mode,50 I,n],70]],
   "ladder"->pair[N[z[50 I,24],70]],
   "bounds"->N[bounds,MachinePrecision],
   "complex_errors"->N[N[Table[f[z[I,k]]-f[zexact[mode,I,n]],{f,{Abs,Re,Im}},{k,3}],60],MachinePrecision],
   "shifts"->Flatten[shiftData,1],
   "stages"->N[Table[(#[[2;;3]] /. x->x0)& /@ Take[data,8],{x0,{1/5,3/5,1}}]],
   "fields"->N[N[Table[{fieldValues[mode,n,12,x0,14,data],
                       exactFields[mode,n,12,x0]},{x0,{1/5,3/5,1}}],70],MachinePrecision]|>
];
cases=Join[Thread[{Take[modes,4],ConstantArray[1,4]}],
           Flatten[Table[{mode,n},{mode,Drop[modes,4]},{n,{1,2,3,5}}],1]];
json = ExportString[(modeRecord@@#& /@ cases),"RawJSON"];
output = OpenWrite[FileNameJoin[{DirectoryName[$InputFileName],"mathematica.json"}],BinaryFormat->True];
BinaryWrite[output,ToCharacterCode[StringReplace[json,FromCharacterCode[{13,10}]->FromCharacterCode[10]],"UTF-8"]];
Close[output];
