(* ::Package:: *)

Get[FileNameJoin[{If[$InputFileName=!="",DirectoryName@$InputFileName,NotebookDirectory[]],"util.m"}]];


(*

Pole types: 
* 1 is the 2st order pole of 1st family with order (2J+2k+2)
* 2 is the 1st order pole of 1st family with orders (2J+2k+2, 2J+k+2, k) [this is referred below as subresidues]
* 3 is the 1st order pole of 3rd family (k)

*)


(*

Selection rules for type 1 and 2.1

Pochhammer[(1-k-\[CapitalDelta]12)/2, 1+J+k]\[Equal] 0 if \[CapitalDelta]12 \[Element] {1-k,3-k,5-k,...,1+k+2J}
Pochhammer[(1-k+\[CapitalDelta]12)/2, 1+J+k]\[Equal] 0 if \[CapitalDelta]12 \[Element] {k-1,k-3,k-5,...,-1-k-2J}

Pochhammer[(1-k+\[CapitalDelta]12)/2, 1+J+k]Pochhammer[(1-k-\[CapitalDelta]12)/2, 1+J+k]\[Equal] 0 if \[CapitalDelta]12 \[Element] {-1-k-2J, 1-k-2J, ..., 1+k+2J}

*)

(*

Selection rules for type 2.2

Pochhammer[(-1-2J-k+\[CapitalDelta]12)/2,2+2J+k]\[Equal]0 if \[CapitalDelta]12 \[Element] {1+2J+k,-1+2J+k,...,-1-2J-k}

this is the same as type 1

*)

(*

Selection rules for types 2.3 and 3

Pochhammer[(1-k+\[CapitalDelta]12)/2, k]\[Equal]0 if \[CapitalDelta]12 \[Element] {k-1,k-3,...,1-k}

*)


(*PartialFractionToFunction[PartialFraction[poly_,poles_]]:=poly+Sum[
	If[Length[p]\[Equal]2,p[[2]]/(Delta-p[[1]]),p[[3]]/(Delta-p[[1]])^2+p[[2]]/(Delta-p[[1]])]
,{p,poles}];*)


(* ::Chapter:: *)
(*Solving recursion relations*)


(* PartialFraction[poly,{{p,r1,r2},...}] = poly + r1/(Delta-p) + r2/(Delta-p)^2 *)
(* Use {p,r1} to indicate simple pole *)


(* A matrix representing the action of multiplication by r^Delta on a set of (r,\[Eta]) derivatives, with an overall factor of r^Delta stripped off. *)
rDeltaMatrix[nmax_]:=Module[{exprs,basis},
exprs=Table[FunctionExpand[r^-Delta D[r^Delta f[r],{r,m}]],{m,0,2nmax-1}];
basis=Table[D[ f[r],{r,m}],{m,0,2nmax-1}];
CoefficientArrays[exprs,basis][[2]]
];

(* To get g from h, we must multiply by r^Delta.  This function performs that transformation on the PoleSeries of derivatives, resulting in a list of PartialFractions. (Derivatives of r^Delta result in polynomials in Delta, which is why we have PartialFractions.) *)
restoreRDelta[PartialFraction[const_,poles_],nmax_,r0_]:=Module[{rDeltaM,pols,poleProducts,pq1,pq2,pq3,i},
rDeltaM=Normal[rDeltaMatrix[nmax]]/.r->r0;
poleProducts=Table[
pq1=PolynomialQuotientRemainder[#,Delta-p[[1]],Delta]&/@(rDeltaM.p[[2]]);
If[Length[p]==3,
	pq2=PolynomialQuotientRemainder[#,(Delta-p[[1]])^2,Delta]&/@(rDeltaM.p[[3]]);
	pq3=PolynomialQuotientRemainder[#[[2]],Delta-p[[1]],Delta]&/@pq2;
	Table[
		{pq1[[i,1]]+pq2[[i,1]],pq1[[i,2]]+pq3[[i,1]],pq3[[i,2]]}
	,{i,Length@pq1}]
	,
	pq1
]//Transpose
,{p,poles}
];
pols=rDeltaM.const+Total[First/@poleProducts];
Table[PartialFraction[Expand[pols[[k]]],Table[{poles[[i,1]]}~Join~poleProducts[[i,2;;-1,k]],{i,Length@poles}]],{k,2nmax}]
];


(* order has to be at least to for the protected poles at unitarity bound to be included in the list *)
poleList[L_,order_,a_,b_]:=Module[
{
Delta12=-2a,
Delta34=2b,
residueSelector,residueDelta,residueOrder,
residues
},
residueSelector[{1,n_}]:=!(
	(EvenQ[Delta12+1+n+2L]&&Abs[Delta12]<=1+n+2L)||
	(EvenQ[Delta34+1+n+2L]&&Abs[Delta34]<=1+n+2L)
);

residueSelector[{3,n_}]:=!(
	(EvenQ[Delta12+n-1]&&Abs[Delta12]<=n-1)||
	(EvenQ[Delta34+n-1]&&Abs[Delta34]<=n-1)
);

residueDelta[{1,n_}]:=1-L-n;
residueDelta[{2,n_}]:=1-L-n;
residueDelta[{3,n_}]:=3+L-n;

residueOrder[{1,_}]:=2;
residueOrder[{2|3,_}]:=1;

residueSelector[{2,n_}]:=residueSelector[{1,n}]||residueSelector[{3,n}];
residues=Select[Join[
Table[{1,n},{n,1,1/2 order-L-1}],
Table[{2,n},{n,1,order}],
Table[{3,n},{n,1,Min[order,L]}],
Table[{3,n},{n,L+2,Min[order,2L+2]}]
],residueSelector];

residues={residueDelta@#,residueOrder@#}&/@residues;
residues=MaximalBy[#,Last][[1]]&/@GatherBy[residues,First]
];


poleListLegacy[a__]:=Flatten[ConstantArray[#[[1]],#[[2]]]&/@poleList[a]]


computeBlocks[LMax_,Delta12_,Delta34_,nmax_,order_]:=Module[
{
	residues,
	LMaxRecursion,
	maxPoleOrder,
	newResidues,
	residueSelector,residueTypes,subresidueSelector,
	residueL,residueDelta,residueShift,residueOrder,
	alpha,
	rType,rShift,rShifts,rL,rDelta,ralpha,
	Deltavector,deltaVector,
	hInfinity,coefficientsToDerivsAroundRho,consts,poles,
	hInfinityContribution,hInf,residueMap,
	nu=1,p,n,L,i,polesInRational
},

LMaxRecursion=LMax+order;
maxPoleOrder[L_]:=Min[order,LMaxRecursion-L];

(* Selector functions are responsible for determining which poles have non-zero residues *)
(* Several subresidues only exist for type 2 are the three D[G,Delta], reg G, reg G pieces *)

residueSelector[L_][{1,n_}]:=!(
	(EvenQ[Delta12+1+n+2L]&&Abs[Delta12]<=1+n+2L)||
	(EvenQ[Delta34+1+n+2L]&&Abs[Delta34]<=1+n+2L)
);

residueSelector[L_][{3,n_}]:=!(
	(EvenQ[Delta12+n-1]&&Abs[Delta12]<=n-1)||
	(EvenQ[Delta34+n-1]&&Abs[Delta34]<=n-1)
);

residueSelector[L_][{2,n_}]:=residueSelector[L][{1,n}]||residueSelector[L][{3,n}];

subresidueSelector[L_][{1,n_}][_]:=residueSelector[L][{1,n}];
subresidueSelector[L_][{3,n_}][_]:=residueSelector[L][{3,n}];
subresidueSelector[L_][{2,n_}][1|2]:=residueSelector[L][{1,n}];
subresidueSelector[L_][{2,n_}][3]:=residueSelector[L][{3,n}];

(* This function produces all the poles which exist at given r-order maxPoleOrder[L] *)

residueTypes[L_]:=residueTypes[L]=Select[Join[
Table[{1,n},{n,1,1/2 maxPoleOrder[L]-L-1}],
Table[{2,n},{n,1,maxPoleOrder[L]}],
Table[{3,n},{n,1,Min[maxPoleOrder[L],L]}],
Table[{3,n},{n,L+2,Min[maxPoleOrder[L],2L+2]}]
],residueSelector[L]];

(* Residues of the poles at all spins and split into different r-orders *)
(* residues[[L+1, order+1, residueType index]] *)
(* all elements are numbers *)

residues=Table[
ConstantArray[0,{order+1,Length[residueTypes[L]]}],
{L,0,LMaxRecursion}
];

(* r4=r/4, is used as expansion variable because of the normalization I use for blocks and residue coefficients *)

hInfinity=PadRight[Series[(1-r4/4)^(-1+Delta12-Delta34-nu) (1+r4/4)^(-1-Delta12+Delta34-nu),{r4,0,order}][[3]],order+1];

(* The magical formulas for even-dimensional recursion *)
(* alpha[spin, residueType][subresidue] *)

alpha[L_,{1,n_}][1]:=alpha[L,{1,n}][1]=
	-((Pochhammer[(1 - Delta12 - n)/2, 1 + L + n]*Pochhammer[(1 + Delta12 - n)/2, 1 + L + n]*Pochhammer[(1 - Delta34 - n)/2, 1 + L + n]*
   Pochhammer[(1 + Delta34 - n)/2, 1 + L + n])/((-1 + n)!*n!*(1 + 2*L + n)!*(2 + 2*L + n)!));
alpha[L_,{2,n_}][1]:=-alpha[L,{1,n}][1];
alpha[L_,{2,n_}][2]:=alpha[L,{2,n}][2]=((-1)^n*Pochhammer[(-1 + Delta12 - 2*L - n)/2, 2 + 2*L + n]*Pochhammer[(-1 + Delta34 - 2*L - n)/2, 2 + 2*L + n])/((1 + 2*L + n)!*(2 + 2*L + n)!);
alpha[L_,{2,n_}][3]:=alpha[L,{2,n}][3]=((-1)^(1 + n)*n*Pochhammer[(1 + Delta12 - n)/2, n]*Pochhammer[(1 + Delta34 - n)/2, n])/n!^2;
alpha[L_,{3,n_}][1]:=If[L-n>=0,1,-1]alpha[L,{2,n}][3];

(* The properties of residues and subresidues *)

residueL[L_,{1,n_}]:={L};
residueL[L_,{2,n_}]:={L,L+n,L+n};
residueL[L_,{3,n_}]:=If[L-n>=0,{L-n},{-2-(L-n)}];

residueDelta[L_,{1,n_}]:=1-L-n;
residueDelta[L_,{2,n_}]:=1-L-n;
residueDelta[L_,{3,n_}]:=3+L-n;

residueShift[L_,{1,n_}]:={2+2L+2n};
residueShift[L_,{2,n_}]:={2+2L+2n,2+2L+n,n};
residueShift[L_,{3,n_}]:={n};

residueOrder[_,{1,_}]:=2;
residueOrder[_,{2|3,_}]:=1;

(* This computes a vector v such that residues[[spin+1, order+1]].v gives 
block of spin spin at r^order, and an appropriate value of Delta. See usage below.
In case of subresidues instead of the block we are computing 
either D[G,Delta] or reg G *)

deltaVector[L_,{t_,n_}][i_]:=Module[{rDe,rJ,rT},
	rDe=residueDelta[L,{t,n}]+residueShift[L,{t,n}][[i]];
	rJ=residueL[L,{t,n}][[i]];
	Switch[t,
	1|3,Table[(rDe-residueDelta[rJ,rT])^(-residueOrder[rJ,rT]),{rT,residueTypes[rJ]}],
	2,Switch[i,
		1,Table[-residueOrder[rJ,rT](rDe-residueDelta[rJ,rT])^(-residueOrder[rJ,rT]-1),{rT,residueTypes[rJ]}],
		2|3,Table[If[rDe!=residueDelta[rJ,rT],(rDe-residueDelta[rJ,rT])^(-residueOrder[rJ,rT]),0],{rT,residueTypes[rJ]}]
	  ]
	]
];

(* This normalizes hInfinity properly (again, some factors because of our block normalization)
 and gives 0 for the subresidue D[G,Delta] *)

hInfinityContribution[L_,rT:{1|3,_}][i_]:=(-1)^residueL[L,rT][[i]] (residueL[L,rT][[i]]+1)hInfinity;
hInfinityContribution[L_,rT:{2,_}][i:(2|3)]:=(-1)^residueL[L,rT][[i]] (residueL[L,rT][[i]]+1)hInfinity;
hInfinityContribution[L_,rT:{2,_}][1]:=Table[0,Length@hInfinity];

(* Given all the preparatory work recursion is now kind of straightforward *)

WriteString["stdout","\nPerforming recursion."];
WriteString["stdout","\nRecursion order: "];
Do[
	WriteString["stdout",p,", "];
	Do[
		Do[
			rType=residueTypes[L][[n]];
			rShifts=residueShift[L,rType];
			Do[
				If[rShifts[[i]]<=maxPoleOrder[L]&&rShifts[[i]]<=p&&subresidueSelector[L][rType][i],
				Deltavector=deltaVector[L,rType][i];
				rShift=rShifts[[i]];
				rL=residueL[L,rType][[i]];
				ralpha=alpha[L,rType][i];
				hInf=hInfinityContribution[L,rType][i];
				residues[[L+1,p+1,n]]+=ralpha(hInf[[p-rShift+1]]+residues[[rL+1,p-rShift+1]].Deltavector);
				];,
			{i,Length[rShifts]}
			];,
		{n,Length[residueTypes[L]]}
		];,
	{L,0,LMaxRecursion-p+1}
	];,
{p,order}
];


WriteString["stdout","\nEvaluating derivatives using series expansion."];

Do[Do[
	residueMap[L][residueTypes[L][[i]]]=i;
,{i,Length@residueTypes[L]}],
{L,0,LMax}];
residueMap[_][_]:=-1;

coefficientsToDerivsAroundRho=Table[If[m>=n,m!/(m-n)! 4^m rCrossing^(m-n),0],{n,0,2nmax-1},{m,0,order}];
consts=coefficientsToDerivsAroundRho.hInfinity;
Table[
poles=Transpose[coefficientsToDerivsAroundRho.residues[[L+1]]];
polesInRational=Table[
	If[rT[[1]]==3,
		{residueDelta[L,rT],poles[[residueMap[L][rT]]]},
		If[residueMap[L][{1,rT[[2]]}]!=-1,
			{residueDelta[L,rT],poles[[residueMap[L][rT]]],poles[[residueMap[L][{1,rT[[2]]}]]]},
			{residueDelta[L,rT],poles[[residueMap[L][rT]]]}
		]
	]
,{rT,Cases[residueTypes[L],{2|3,_}]}];
restoreRDelta[PartialFraction[(-1)^L(L+1)consts,polesInRational],nmax,rCrossing],
{L,0,LMax}
]

(*coefficientsToDerivsAroundRho=Table[(4 rCrossing)^m,{m,0,order}];
Table[
(-1)^L*(L+1)hInfinity.coefficientsToDerivsAroundRho+coefficientsToDerivsAroundRho.residues[[L+1]].Table[
(Delta-residueDelta[L,rT])^-residueOrder[L,rT]
,{rT,residueTypes[L]}]
,{L,0,LMax}]*)

];


(* ::Chapter:: *)
(*Polynomial truncation*)


(* from and to are both of the from {position, residue} or {position, residue1, residue2} *)
(*shiftPoles[from_,to_,basepoint_]:=Module[{n=Total[(Length/@to)-1],to1st,to2nd,A,B,solution},
	(* Equating derivatives at Delta=infty and Delta=basepoint *)
	to1st=Cases[to,a_/;Length[a]\[Equal]2];
	to2nd=Cases[to,a_/;Length[a]\[Equal]3];
	A=Transpose@Table[SetPrecision[p[[1]]-basepoint,prec]^m,{m,-Floor[n/2],n-1-Floor[n/2]},{p,to1st}];
	A=Transpose@Join[A,
		Transpose@Table[Flatten[Table[{SetPrecision[p[[1]]-basepoint,prec]^m,m SetPrecision[p[[1]]-basepoint,prec]^(m-1)},{p,to2nd}]],{m,-Floor[n/2],n-1-Floor[n/2]}]
	];
	B=Table[
	Sum[p[[2]]SetPrecision[p[[1]]-basepoint,prec]^m+If[Length@p\[Equal]3,m p[[3]]SetPrecision[p[[1]]-basepoint,prec]^(m-1),0],{p,from}]
	,{m,-Floor[n/2],n-1-Floor[n/2]}];
	solution=LinearSolve[A,B];
	Table[{to1st[[i,1]],solution[[i]]+to1st[[i,2]]},{i,Length@to1st}]~Join~
	Table[{to2nd[[i,1]],solution[[Length@to1st+2i-1]]+to2nd[[i,2]],solution[[Length@to1st+2i]]+to2nd[[i,3]]},{i,Length@to2nd}]
]*)


(* from is of the from {position, residue} or {position, residue1, residue2} *)
(* to is of the form {position, order}, order=1 or 2 *)
shiftPoles[from_,to_,basepoint_]:=Module[{n=Total[Last/@to],to1st,to2nd,A,B,solution},
	(* Equating derivatives at Delta=infty and Delta=basepoint *)
	to1st=Cases[to,{_,1}];
	to2nd=Cases[to,{_,2}];
	A=Transpose@Table[SetPrecision[p[[1]]-basepoint,prec]^m,{m,-Floor[n/2],n-1-Floor[n/2]},{p,to1st}];
	A=Transpose@Join[A,
		Transpose@Table[Flatten[Table[{SetPrecision[p[[1]]-basepoint,prec]^m,m SetPrecision[p[[1]]-basepoint,prec]^(m-1)},{p,to2nd}]],{m,-Floor[n/2],n-1-Floor[n/2]}]
	];
	B=Table[
	Sum[p[[2]]SetPrecision[p[[1]]-basepoint,prec]^m+If[Length@p==3,m p[[3]]SetPrecision[p[[1]]-basepoint,prec]^(m-1),0],{p,from}]
	,{m,-Floor[n/2],n-1-Floor[n/2]}];
	solution=LinearSolve[A,B];
	Table[{to1st[[i,1]],solution[[i]]},{i,Length@to1st}]~Join~
	Table[{to2nd[[i,1]],solution[[Length@to1st+2i-1]],solution[[Length@to1st+2i]]},{i,Length@to2nd}]
]


Complement[{1,1,2},{2}]


(* Factors must contain all poles with correct mutiplicities *)
togetherWithFactors[factors_,x_][PartialFraction[poly_,rs_]]:=Module[{mult},
mult=Product[x-f,{f,factors}];

N[poly*mult+Sum[
	If[Length[r]==2,r[[2]]*Product[If[f!=r[[1]],x-f,1],{f,factors}],
	((x-r[[1]])r[[2]]+r[[3]])*Product[If[f!=r[[1]],x-f,1],{f,factors}]]
,{r,rs}],prec]//Expand
];

(* We protect poles only on the basis of their positions *)
(* polesToKeep contains {position, order}, order = 1,2 *)
polynomialTruncate[PartialFraction[polynomial_,polePart_],protectPole_,polesToKeep_,basepoint_,x_]:=Module[
{protected,unprotected,keep,allKeptPoles},
protected=Select[polePart,protectPole[First[#]]&];
unprotected=Select[polePart,!protectPole[First[#]]&];
keep=Select[polesToKeep,!protectPole[First[#]]&];
allKeptPoles=Join[protected,shiftPoles[unprotected,keep,basepoint]];
togetherWithFactors[Flatten[If[Length[#]==2,{#[[1]]},{#[[1]],#[[1]]}]&/@allKeptPoles],x][PartialFraction[polynomial, allKeptPoles]]
];


blockPolynomials[block_,L_,a_,b_,keptPoleOrder_]:=Module[{
keep=poleList[L,keptPoleOrder,a,b],
protect=Function[p,p==If[L==0,1,L+3]]
},
polynomialTruncate[#,protect,keep,If[L==0,1,L+3],Delta]&/@block
];
(* compute blockPolynomials for each spin L *)
blockTablePolynomials[blocks_,a_,b_,keptPoleOrder_]:=Table[
blockPolynomials[blocks[[L+1]],L,a,b,keptPoleOrder],
{L,0,Length[blocks]-1}
];


(* ::Chapter:: *)
(*Casimir Equation Recursion*)


(* lambda = Delta (Delta - d) + L (L + d - 2) *)
half=SetPrecision[1/2,prec];

casimirRecursionTable[d_,Delta12_,Delta34_,nmax_]:=Module[{CR},
CR[m_,n_/;n<0]:=0;
CR[m_/;m<0,n_]:=0;
CR[m_,0]:=aDeriv[m];
CR[m_,n_]:=CR[m,n]=Expand[
m (2-3 m+m^2) CR[-3+m,n]+(-1+m) m CR[-2+m,n]+(1/(2 (-3+d+2 n)))m (20+m^2+d (1+m-2 n)-30 n+12 n^2+5 Delta12-4 n Delta12-5 Delta34+4 n Delta34-Delta12 Delta34+m (-15+12 n-Delta12+Delta34)) CR[-1+m,-1+n]-m CR[-1+m,n]+(1/(2 (-3+d+2 n)))(2+m^2-6 n+4 n^2+2 d (-1+m+n)+4 Delta12-4 n Delta12-4 Delta34+4 n Delta34-Delta12 Delta34+m (-9+8 n-2 Delta12+2 Delta34)+2 lambda) CR[m,-1+n]+((-1+n) (-4-d+3 m+4 n-Delta12+Delta34) CR[1+m,-2+n])/(2 (-3+d+2 n))+((4+d-m-4 n-Delta12+Delta34) CR[1+m,-1+n])/(2 (-3+d+2 n))+((-1+n) CR[2+m,-2+n])/(2 (-3+d+2 n))+CR[2+m,-1+n]/(6-2 d-4 n)
];
Flatten[Table[abDeriv[m,n]->CR[m,n],{n,0,2nmax-1},{m,0,2nmax-1-n}],1]
];

zzbToABTable[nmax_]:=Flatten[Table[
zzbDeriv[j,k]->Sum[
((-1)^(j-m) abDeriv[j+k-2 n,n] j! k! (2 n)!)/((j-m)! m! (j+k-m-2 n)! n! (-j+m+2 n)!),
{n,0,(j+k)/2},
{m,0,j+k-2n}
],
{j,0,2nmax-1},
{k,0,Min[2nmax-1-j,j]}
],1];

rhoFn[z_]:=z/(1+Sqrt[1-z])^2;
lambda[z_]:=Sqrt[rhoFn[z]/rhoFn[1/2]];
Clear[lambdaSeries];
lambdaSeries[order_]:=lambdaSeries[order]=Series[lambda[z],{z,half,order}];
Clear[alphaSeries];
alphaSeries[p_,order_]:=alphaSeries[p,order]=If[
p==0,
Prepend[ConstantArray[0,order],1],
(lambdaSeries[order]^p)[[3]]
];

aDerivExpr[n_]:=Module[{alpha},
alpha[q_,p_]:=q!alphaSeries[p,n][[q+1]];
Sum[
2^-n rcDeriv[k,0]/k! rhoFn[half]^k Sum[(-1)^(k-j) Binomial[k,j]alpha[n,2j],{j,0,k}],
{k,0,n}
]
];
aToRcTable[nMax_]:=Table[aDeriv[n]->aDerivExpr[n],{n,0,4nMax}];

zzbToRcCasimirTable[d_,Delta12_,Delta34_,nMax_]:=(
  zzbToABTable[nMax]/.casimirRecursionTable[d,Delta12,Delta34,nMax]//Collect[#,aDeriv[_],Expand]&
  )/.aToRcTable[nMax]//Collect[#,rcDeriv[_,_],Expand]&;
  
zip[xs_,ys_]:=Transpose[{xs,ys}];

(* Derivatives with respect to r and \[Eta] (respectively) corresponding to nmax. Note that Max[m] was here shifted to 2nmax-1 rather than 2nmax compared to the earlier file. *)
mnDerivSet[nmax_]:=Table[{m,0},{m,0,2 nmax - 1}];

(* Turn a vector of derivatives into a set of rules of the form rcDeriv[m,n]\[Rule]x *)
vectorToRules[v_,nmax_]:=Rule@@#&/@zip[rcDeriv@@#&/@mnDerivSet[nmax],v];
(* Transform back from a set of rules to a vector *)
rulesToVector[rules_,nmax_]:=(rcDeriv@@#&/@mnDerivSet[nmax])/.rules;



xtToABTable[nmax_]:=Flatten[Table[
Htt[{0,0},dimpatt,{j,k}]->2^j*4^k*abDeriv[j,k],
{j,0,2nmax-1},
{k,0,(2nmax-1-j)/2}
]];

xtToRcCasimirTable[d_,Delta12_,Delta34_,nMax_]:=(
  xtToABTable[nMax]/.casimirRecursionTable[d,Delta12,Delta34,nMax]//Collect[#,aDeriv[_],Expand]&
  )/.aToRcTable[nMax]//Collect[#,rcDeriv[_,_],Expand]&;


(* ::Chapter:: *)
(*Outputting Tables*)


(*

4d refactoring -- known issues:
1) possibly need to add z<->zb set of derivatives (right now should be outputting only half)
2) actually we might be using x,t derivatives for scalar blocks already....
3) old code outputs a single spin, this one does all of them
4) old code does not accept "order" parameter
 
*)



reportMemory[msg_] := writeLog[
                                  "\n- memory in use: ", MemoryInUse[]/2^30., "GB (", msg, ")",
                                  "\n- max memory used: ", MaxMemoryUsed[]/2^30., "GB (", msg, ")"];

(* Accuracy of blocks goes like 10^(-1.3*keptPoleOrder) *)
(* Correctness of coefficients in polynomial truncations goes like 10^(-0.67*order) *)
(* Precision of numbers goes like 10^(-0.5*keptPoleOrder) *)
writeScalarBlockTables4D[filenameFunction_][\[CapitalLambda]_,keptPoleOrders_,order_,spins_,aLowPrecision_,bLowPrecision_]:= Module[
    {
        Lmax = Max[spins],
        nmax = Ceiling[(\[CapitalLambda]+1)/2],
        blocksOnDiagonal, shiftedblocksPols, casimirRules,
        a=highPrecision[aLowPrecision],
        b=highPrecision[bLowPrecision],
        delta12,
        delta34,
        file
    },
    delta12 = -2a;
    delta34 = 2b;
    
    reportMemory["start"];
    WriteString["stdout", "\nComputing blocks on the diagonal."];
    Print[Timing[blocksOnDiagonal = computeBlocks[Lmax, delta12, delta34, nmax, order];]];
    reportMemory["after diagonal"];

    WriteString["stdout", "\nUsing casimir to compute off-diagonal derivatives."];
    Print[Timing[casimirRules = xtToRcCasimirTable[4, delta12, delta34, nmax];]];
    reportMemory["after casimir rules"];

    Do[
        WriteString["stdout", "\nDoing polynomial truncation: keptPoleOrder = ", keptPoleOrder];
        Print[Timing[shiftedblocksPols=blockTablePolynomials[blocksOnDiagonal, a, b, keptPoleOrder];]];
        reportMemory["after pol truncation"];

        Do[
            file=filenameFunction[L,keptPoleOrder];
            WriteString["stdout", "\nWriting file: ", file, " ... "];
            Print[Timing[safeExport[
                file,
                ((casimirRules
                  /. lambda -> L*(-2+4+L)+(dimval)*(dimval-4))
                 /. vectorToRules[shiftedblocksPols[[L+1]],nmax]/.Delta->dimval) // Expand];]];
            ,
            {L,spins}];,
        {keptPoleOrder,keptPoleOrders}];
];


writeScalarBlockTables4DAutoName[\[CapitalLambda]_,keptPoleOrder_,order_,spins_,aLowPrecision_,bLowPrecision_]:=
	writeScalarBlockTables4D[
	scalarBlockTableFileName[\[CapitalLambda],#2,order,#1,aLowPrecision,bLowPrecision]&
	][
	\[CapitalLambda],
	{keptPoleOrder},
	order,
	spins,
	aLowPrecision,
	bLowPrecision
	]
