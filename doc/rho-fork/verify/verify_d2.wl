#!/usr/bin/env wolframscript
(* Independent d=2 closed-form check of the rho/rhobar evaluation fork. *)
(* G^{2d}_{Delta,L}(z,zb) = (4^-Delta/2)[k_{Delta+L}(z) k_{Delta-L}(zb) + (z<->zb)] *)
(* k_beta(x) = x^(beta/2) 2F1((beta-D12)/2,(beta+D34)/2;beta;x)                    *)

wp = 130;
kf[beta_, x_, D12_, D34_] :=
  x^(beta/2) Hypergeometric2F1[(beta - D12)/2, (beta + D34)/2, beta, x];
G2d[De_, L_, D12_, D34_, z_, zb_] :=
  (4^(-De)/2) (kf[De + L, z, D12, D34] kf[De - L, zb, D12, D34]
             + kf[De + L, zb, D12, D34] kf[De - L, z, D12, D34]);

vdir = "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/verify/";

(* {file, L, Delta, D12, D34, z, zb} -- exact rationals for inputs *)
cases = {
  {"blockValues-d2-delta12-0.8791-delta34-1.5791-Delta-3.124151-zzbar-0.5-0.5-order150.m",
   0, 3124151/1000000, 8791/10000, 15791/10000, 1/2, 1/2},
  {"blockValues-d2-delta12-0.8791-delta34-1.5791-Delta-3.124151-zzbar-0.3-0.2-order150.m",
   2, 3124151/1000000, 8791/10000, 15791/10000, 3/10, 1/5},
  {"blockValues-d2-delta12-0-delta34-0-Delta-2.0-zzbar-0.4-0.1-order150.m",
   1, 2, 0, 0, 2/5, 1/10}
};

Do[
  Module[{c = cases[[i]], file, L, De, D12, D34, z, zb, data, newv, cf, rel},
   {file, L, De, D12, D34, z, zb} = c;
   data = Get[vdir <> file];
   newv = SetPrecision[blockValue[L] /. data, wp];
   cf = N[G2d[De, L, D12, D34, z, zb], wp];
   rel = Abs[(newv - cf)/cf];
   Print["case ", i, "  d=2 L=", L, " z=", N[z], " zb=", N[zb],
         "  rel.diff = ", ScientificForm[N[rel, 5]]];
  ], {i, Length[cases]}];
