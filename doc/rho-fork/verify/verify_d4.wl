#!/usr/bin/env wolframscript
(* Independent d=4 check via the Dolan-Osborn / Casimir raising operator
   acting on the d=2 closed form (tests/even_d_derivatives.m:29-98).
   G^{4}_{Delta,L} = (dold-1)/(2(Deltaold-1) Lold (Lold+dold-2)) * Ezzb[ G^{2}_{Deltaold,Lold} ]
   with dold=2, Lold=L+1, Deltaold=Delta-1.  So the prefactor is
   1/(2 (Delta-2) (L+1) (L+1)). *)

wp = 130;
vdir = "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/verify/";

g4Closed[De_, L_, D12_, D34_, zval_, zbval_] :=
 Module[{a = -D12/2, b = D34/2, Deltaold = De - 1, Lold = L + 1, kf, g2, Dz,
   ezzb, z, zb},
  kf[beta_, x_] := x^(beta/2) Hypergeometric2F1[(beta - D12)/2,
     (beta + D34)/2, beta, x];
  g2[zz_, zbb_] := (4^(-Deltaold)/2) (kf[Deltaold + Lold, zz] kf[Deltaold - Lold, zbb]
       + kf[Deltaold + Lold, zbb] kf[Deltaold - Lold, zz]);
  Dz[expr_, x_] := x^2 (1 - x) D[expr, {x, 2}] - (a + b + 1) x^2 D[expr, x]
     - a b x expr;
  ezzb = (z zb)/(z - zb) (Dz[g2[z, zb], z] - Dz[g2[z, zb], zb]);
  (1/(2 (De - 2) (L + 1) (L + 1)))
    * N[ezzb /. {z -> zval, zb -> zbval}, wp]];

cases = {
  {"blockValues-d4-delta12-0.8791-delta34-1.5791-Delta-3.124151-zzbar-0.3-0.2-order150.m",
   0, 3124151/1000000, 8791/10000, 15791/10000, 3/10, 1/5},
  {"blockValues-d4-delta12-0.8791-delta34-1.5791-Delta-4.5-zzbar-0.3-0.2-order150.m",
   2, 45/10, 8791/10000, 15791/10000, 3/10, 1/5},
  {"blockValues-d4-delta12-0-delta34-0-Delta-3.7-zzbar-0.25-0.15-order150.m",
   1, 37/10, 0, 0, 25/100, 15/100}
};

Do[Module[{c = cases[[i]], file, L, De, D12, D34, z, zb, data, newv, cf, rel},
   {file, L, De, D12, D34, z, zb} = c;
   data = Get[vdir <> file];
   newv = SetPrecision[blockValue[L] /. data, wp];
   cf = g4Closed[De, L, D12, D34, z, zb];
   rel = Abs[(newv - cf)/cf];
   Print["case ", i, "  d=4 L=", L, " Delta=", N[De], " z=", N[z], " zb=", N[zb],
     "  rel.diff = ", ScientificForm[N[rel, 5]]];
   ], {i, Length[cases]}];
