#!/usr/bin/env wolframscript
(* Geometric convergence of the radial sum: compare g(order) to the highest-order
   reference; the error should scale like r0^order, r0 = 3-2 Sqrt[2]. *)
wp = 200;
r0 = N[3 - 2 Sqrt[2], wp];
dir = "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/verify/conv2/";
orders = {20, 40, 60, 80, 100, 120, 150};
val[ord_] := SetPrecision[blockValue[0] /.
   Get[dir <> "blockValues-d3-delta12-0-delta34-0-Delta-1.5-zzbar-0.5-0.5-order"
       <> ToString[ord] <> ".m"], wp];
ref = val[Last[orders]];
Print["order   |g(order)-g(150)|/|g(150)|     r0^order (predicted)"];
Do[Module[{e = Abs[(val[o] - ref)/ref]},
   Print[PaddedForm[o, 4], "    ", ScientificForm[N[e, 4]], "       ",
     ScientificForm[N[r0^o, 4]]]], {o, Most[orders]}];
