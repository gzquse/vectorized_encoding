(* ::Package:: *)

BeginPackage["myLibrary06`"]

(* from Adam CNOT on a pair of qubits for larger system *)
makeCNOT[control_, target_, nqubits_] := 
    Module[{n1, n2, n3, id1, id2, id3},
      If[control < target,
        (n1 = control;
          n2 = target - control - 1;
          n3 = nqubits - target - 1),
        (n1 = target;
          n2 = control - target - 1;
          n3 = nqubits - control - 1)
        ];
      id1 = IdentityMatrix[2^n1];
      id2 = IdentityMatrix[2^n2];
      id3 = IdentityMatrix[2^n3];
      If[control < target,
        KroneckerProduct[id1, DiagonalMatrix[{1, 0}], id2, 
            IdentityMatrix[2], id3] + 
          KroneckerProduct[id1, DiagonalMatrix[{0, 1}], id2, 
            PauliMatrix[1], id3], 
        KroneckerProduct[id1, IdentityMatrix[2], id2, 
            DiagonalMatrix[{1, 0}], id3] + 
          KroneckerProduct[id1, PauliMatrix[1], id2, 
            DiagonalMatrix[{0, 1}], id3]
        ]];
makeCNOT[0, 1, 2]//MatrixForm


(* ::Subsubsection:: *)
(*basic gates*)


CNOT={{1,0,0,0},{0,1,0,0},{0,0,0,1},{0,0,1,0}};
CZ = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, -1}};
I1=IdentityMatrix[2];  (* I-nqubits convention *)
I2=IdentityMatrix[4];
I3=IdentityMatrix[8];I4=IdentityMatrix[16];I5=IdentityMatrix[32];
SWAP={{1,0,0,0},{0,0,1,0},{0,1,0,0},{0,0,0,1}};
NOT={{0,1},{1,0}};
H={{1,1},{1,-1}}/\[Sqrt]2;
X = {{0, 1}, {1, 0}};
NOT==X
Y = {{0, -I}, {I, 0}};
Z1 = {{1, 0}, {0, -1}}; (* Z-gate *)
Sg = {{1, 0}, {0, Exp[I Pi/2]}}; (* S-gate = sqrt(Z) *)
Sdg = {{1, 0}, {0, Exp[-I Pi/2]}}; (*S\[Dagger] (S dagger) Gate*)
Tg = {{1, 0}, {0, Exp[I Pi/4]}}; (* T-gate = sqrt(S) *)
Tofl=IdentityMatrix[8]; Tofl[[8,8]]=0; Tofl[[8,7]]=1; Tofl[[7,7]]=0; Tofl[[7,8]]=1; 


(* ::Subsubsection:: *)
(*TensorProduct of matrices*)


P_\[CircleTimes]Q_:=Flatten[Table[Flatten[Table[Part[Outer[Times,P,Q],i,j,k],
{j,Dimensions[P][[2]]}]],
{i,Dimensions[P][[1]]},{k,Dimensions[Q][[1]]}],1] 
(* P and Q are 2D matrices - output is alsos 2D matrix *)


(* ::Subsubsection:: *)
(*controlled gate*)


(* ::Subsubsection:: *)
(*Block - diagonal matrics*)


P_\[CirclePlus] Q_:=ArrayFlatten[{{P,0},{0,Q}}]


(* ::Subsubsection:: *)
(*1 - qubit rotations*)


Ry[x_]:={{Cos[x/2],-Sin[x/2]},{Sin[x/2],Cos[x/2]}};
Rx[x_]:={{Cos[x/2],-I Sin[x/2]},{-I Sin[x/2],Cos[x/2]}} //Simplify;
Rz[x_]:={{Exp[-I x/2],0},{ 0, Exp[I x/2]}} //Simplify;
U3[theta_, phi_, lambda_] := {
  {Cos[theta/2], -Exp[I lambda] Sin[theta/2]},
  {Exp[I phi] Sin[theta/2], Exp[I (phi + lambda)] Cos[theta/2]}
}
I1\[CircleTimes]Rz[Pi/2]//MatrixForm


(* ::Text:: *)
(*Controlled gates*)


CRy[theta_] := 
  Module[{ cry},(*Define the Ry gate for a single qubit*)
   cry = SparseArray[{{1, 1} -> 1, {2, 2} -> 
       1,(*Identity operation when control qubit is 0*){3, 3} -> 
       Cos[theta/2], {3, 
        4} -> -Sin[
         theta/2],(*Ry operation when control qubit is 1*){4, 3} -> 
       Sin[theta/2], {4, 4} -> Cos[theta/2]}, {4, 4}];
   cry]; 
          
makeCZ[control_, target_, nqubits_] := 
  Module[{n1, n2, n3, id1, id2, id3},
    If[control < target,
      (n1 = control;
        n2 = target - control - 1;
        n3 = nqubits - target - 1;),
      (n1 = target;
        n2 = control - target - 1;
        n3 = nqubits - control - 1;)
      ];
    id1 = IdentityMatrix[2^n1];
    id2 = IdentityMatrix[2^n2];
    id3 = IdentityMatrix[2^n3];
    
    (* The control projector onto |0> and |1> *)
    
  If[control < target,
      KroneckerProduct[
          id1, DiagonalMatrix[{1, 0}], id2, IdentityMatrix[2], 
     id3] + 
        KroneckerProduct[
          id1, DiagonalMatrix[{0, 1}], id2, PauliMatrix[3], id3],
      KroneckerProduct[
          id1, IdentityMatrix[2], id2, DiagonalMatrix[{1, 0}], 
     id3] + 
        KroneckerProduct[
          id1, PauliMatrix[3], id2, DiagonalMatrix[{0, 1}], id3]
      ]
    ]
(*control phase gate*)
makeCR[control_, target_, theta_, nqubits_] := Module[
  {n1, n2, n3, id1, id2, id3, Rgate, proj0, proj1},
  
  (* Identity segments *)
  If[control < target,
   n1 = control;
   n2 = target - control - 1;
   n3 = nqubits - target - 1,
   n1 = target;
   n2 = control - target - 1;
   n3 = nqubits - control - 1
  ];
  
  id1 = IdentityMatrix[2^n1];
  id2 = IdentityMatrix[2^n2];
  id3 = IdentityMatrix[2^n3];
  
  Rgate = DiagonalMatrix[{1, Exp[I theta]}]; (* single qubit phase gate *)
  proj0 = DiagonalMatrix[{1, 0}];
  proj1 = DiagonalMatrix[{0, 1}];
  
  If[control < target,
   KroneckerProduct[id1, proj0, id2, IdentityMatrix[2], id3] +
   KroneckerProduct[id1, proj1, id2, Rgate, id3],
   KroneckerProduct[id1, IdentityMatrix[2], id2, proj0, id3] +
   KroneckerProduct[id1, Rgate, id2, proj1, id3]
  ]
]



(* ::Subsubsection:: *)
(*TensorProduct of qubit state*)


TensorState[xl_]:= 
Module[{X},
X=1;
Do[X=Flatten[TensorProduct[X,xl[[i]]] ] ,{i,Length[xl]}]; 
X]


(* ::Text:: *)
(*Multi-qubit state vector*)


SV[i_] := If[i == 0, {1, 0}, {0, 1}]; 
S2V[i_, j_] := Flatten[KroneckerProduct[SV[i], SV[j]]]; 
SnV[args___] := Flatten[Fold[KroneckerProduct, SV /@ {args}]];
S2V[0, 0]


(* ::Text:: *)
(*Multi-qubit Measurement Operator*)


MO[i_]:= Module[{state}, state = If[i == 0, {{1}, {0}}, {{0}, {1}}];
   state . ConjugateTranspose[state]];
M2O[i_, j_]:= KroneckerProduct[MO[i], MO[j]];
MnO[args___]:= Fold[KroneckerProduct, MO /@ {args}];
(* All possible  measurement projection matrices  for 1,2,3-qubit system *)
M0=MO[0]; M1=MO[1]; (* 1q measurement operator *)
{" meas 1q:",M0//MatrixForm,M1//MatrixForm}
M0a = MO[0]\[CircleTimes]I1; M1a = MO[1]\[CircleTimes]I1; 
Ma0 = I1\[CircleTimes]MO[0]; Ma1 = I1\[CircleTimes]MO[1]; 
{ "meas 2q:",M0a // MatrixForm, M1a // MatrixForm, Ma0 // MatrixForm, 
 Ma1 // MatrixForm}
 M01 = MO[0]\[CircleTimes]MO[1]; M11 = MO[1]\[CircleTimes]MO[1];
 M1aa = (MO[1]\[CircleTimes]I1)\[CircleTimes]I1; Ma1a = (I1\[CircleTimes]MO[1])\[CircleTimes]I1; Maa1 = I2\[CircleTimes]MO[1]; Maa0 = I2\[CircleTimes]MO[0];
{"meas 3q:",M1aa // MatrixForm, Ma1a // MatrixForm, Maa1 // MatrixForm}


(* ::Text:: *)
(*Multi-qubit expectation value operators*)
(*Z** - 2 qubit exp.val, 'a' means any value for given bit*)


Z1a=Z1\[CircleTimes]I1; Za1=I1\[CircleTimes]Z1; Z11=Z1\[CircleTimes]Z1;  (* 2-q*)
Z1aa=Z1a\[CircleTimes]I1; Za1a=Za1\[CircleTimes]I1; Zaa1=I1\[CircleTimes]Za1;  (* 3-q*)
Z1aaa=Z1aa\[CircleTimes]I1; Za1aa=Za1a\[CircleTimes]I1; Zaa1a=Zaa1\[CircleTimes]I1; Zaaa1=I1\[CircleTimes]Zaa1; (* 4-q*)


(* ::Text:: *)
(*Evolution of density matrix*)


Evol[U_,rho_] := U . rho . ConjugateTranspose[U]


(* ::Text:: *)
(*Measure  expectation value of  given state vector for qubit defined by M*)


MSV[M_,S_]:=ConjugateTranspose[S] . M . S //FullSimplify


(* ::Text:: *)
(*Special purpose functions: *)
(*1) helps with arccos(cos(x))*)
(*2) helps with removing Conjugate(..) if values are bound *)


noTrigTry1[y_]:=FullSimplify[y,TransformationFunctions->{Automatic,RationalFunctionExpand},ComplexityFunction->(StringLength[ToString[#]]&)]
dropAbsX[y_]:=PiecewiseExpand[y,-1<=x0<=1&&-1<=x1<=1&&0<=w<=1]


(* ::Text:: *)
(*Replacement rules*)


repHalfAng = {Sin[x_/2] :> Sqrt[1/2 (1 - Cos[x])], 
   Cos[x_/2] :> Sqrt[1/2 (1 + Cos[x])]};


(* ::Subsubsection:: *)
(*Export   Rule = {y -> f (x1, x2, ...}   as Python equation*)


ruleAsPython[eq_]:=Module[{raw,xx,L,R},
n=Length[eq];
If[n!=2,Return[ {"bad input len:",n}]];
L=eq[[1]]; R=eq[[2]];
xx=ToString@CForm[L]; xx=StringReplace[xx,"Subscript"->""];
 xx=StringDrop[xx, -1];xx=StringDrop[xx, 1];
raw=xx<>"="<>ToString@CForm[R];
StringReplace[raw,{"\[Theta],"->"t_","\[Phi],"->"p_","\[Alpha]"->"a_","u,"->"u_","Subscript"->""}]
]; 


EndPackage[]
