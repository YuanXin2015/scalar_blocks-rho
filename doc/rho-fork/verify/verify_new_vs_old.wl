#!/usr/bin/env wolframscript
(* EXACT new-vs-old check at the crossing-symmetric point z=zb=1/2 (rho=rhobar=r0).
   The old code's block value there is zzbDeriv[0,0]; reconstruct it with the
   repo's own recipe (tests/even_d_derivatives.m:118-138):
     g_old(1/2,1/2) = (3-2 Sqrt[2])^Delta / Q(Delta) * P_{0,0}(x=Delta-(L+dim-2)),
   with Q the kept-pole product (all poles kept since keptPoleOrder==order).
   Compare to the new code's direct value g_new(rho=rhobar=r0). *)

wp = 190;
r0 = 3 - 2 Sqrt[2];
oldDir = "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/verify/nvo/old/";
newDir = "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/verify/nvo/new/";

(* generic-d simple-pole product (CBFromRecursion-4-24-14.m:262-267) *)
Qgeneric[De_, nu_, L_, order_] :=
  Times @@ ((De - #) & /@ Join[
     Table[1 - L - n, {n, 1, order}],
     Table[1 + nu - k, {k, 1, Floor[order/2]}],
     Table[L + 2 nu + 1 - n, {n, 1, Min[order, L]}]]);

(* even-d product with double poles (even_d_derivatives.m:118-123) *)
Qeven[De_, dim_, L_, order_] := Module[{nu = (dim - 2)/2},
   Product[(De - (1 - L - k))^If[2 nu + 2 L + 2 k <= order, 2, 1], {k, 1, order}]
    * Product[De - (1 + nu - k), {k, 1, Min[nu - 1, order/2]}]
    * Product[If[k > L && k < L + 2 nu, 1, De - (1 + 2 nu + L - k)],
       {k, 1, Min[2 L + 2 nu, order]}]];

(* {oldfile, newfile, dim, L, Delta, evenQ} *)
cases = {
  {"zzbDerivTable-d2-delta12-0.8791-delta34-1.5791-L0-nmax2-keptPoleOrder60-order60.m",
   "blockValues-d2-delta12-0.8791-delta34-1.5791-Delta-3.124151-zzbar-0.5-0.5-order60.m",
   2, 0, 3124151/1000000, True},
  {"zzbDerivTable-d3-delta12-0.8791-delta34-1.5791-L2-nmax2-keptPoleOrder60-order60.m",
   "blockValues-d3-delta12-0.8791-delta34-1.5791-Delta-3.7-zzbar-0.5-0.5-order60.m",
   3, 2, 37/10, False},
  {"zzbDerivTable-d4-delta12-0.8791-delta34-1.5791-L1-nmax2-keptPoleOrder60-order60.m",
   "blockValues-d4-delta12-0.8791-delta34-1.5791-Delta-4.3-zzbar-0.5-0.5-order60.m",
   4, 1, 43/10, True},
  {"zzbDerivTable-d6-delta12-0.8791-delta34-1.5791-L0-nmax2-keptPoleOrder60-order60.m",
   "blockValues-d6-delta12-0.8791-delta34-1.5791-Delta-5.3-zzbar-0.5-0.5-order60.m",
   6, 0, 53/10, True}
};
order = 60;

Do[Module[{c = cases[[i]], oldf, newf, dim, L, De, evenQ, nu, oldData, P00,
    Q, gOld, newData, gNew, rel},
   {oldf, newf, dim, L, De, evenQ} = c;
   nu = (dim - 2)/2;
   oldData = Get[oldDir <> oldf];
   P00 = (zzbDeriv[0, 0] /. oldData) /. x -> (De - (L + dim - 2));
   Q = If[evenQ, Qeven[De, dim, L, order], Qgeneric[De, nu, L, order]];
   gOld = N[r0^De / Q * P00, wp];
   newData = Get[newDir <> newf];
   gNew = SetPrecision[blockValue[L] /. newData, wp];
   rel = Abs[(gNew - gOld)/gOld];
   Print["case ", i, "  d=", dim, " L=", L, " Delta=", N[De],
     "  new-vs-old rel.diff = ", ScientificForm[N[rel, 5]]];
   ], {i, Length[cases]}];
