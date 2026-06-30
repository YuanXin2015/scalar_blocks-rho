#!/usr/bin/env wolframscript
(* Independent check of --delta-list and --eval-rho-symbolic against the exact
   d=2 / d=4 closed forms (fully independent of the recursion). *)

wp = 130;
V = "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/verify/feat/";
z = 3/10; zb = 1/5; D12 = 8791/10000; D34 = 15791/10000;

kf[b_, x_] := x^(b/2) Hypergeometric2F1[(b - D12)/2, (b + D34)/2, b, x];
G2d[De_, L_] := (4^(-De)/2) (kf[De + L, z] kf[De - L, zb] + kf[De + L, zb] kf[De - L, z]);
g4[De_, L_] := Module[{a = -D12/2, b = D34/2, Do = De - 1, Lo = L + 1, k2, g2f, Dz, ez, zz, zbb},
   k2[bb_, x_] := x^(bb/2) Hypergeometric2F1[(bb - D12)/2, (bb + D34)/2, bb, x];
   g2f[u_, v_] := (4^(-Do)/2) (k2[Do + Lo, u] k2[Do - Lo, v] + k2[Do + Lo, v] k2[Do - Lo, u]);
   Dz[e_, x_] := x^2 (1 - x) D[e, {x, 2}] - (a + b + 1) x^2 D[e, x] - a b x e;
   ez = (zz zbb)/(zz - zbb) (Dz[g2f[zz, zbb], zz] - Dz[g2f[zz, zbb], zbb]);
   (1/(2 (De - 2) (L + 1) (L + 1))) N[ez /. {zz -> z, zbb -> zb}, wp]];

(* reconstruct G(Delta) from a symbolic file *)
reconstruct[file_, L_, De_] := Module[{data, A, poles, rval},
   data = Get[file];
   rval = SetPrecision[r /. (metadata /. data), wp];
   A = SetPrecision[blockConst[L] /. data, wp];
   poles = SetPrecision[blockPoles[L] /. data, wp];
   rval^De (A + Total[(#[[2]]/(De - #[[1]]) + #[[3]]/(De - #[[1]])^2) & /@ poles])];

maxrel = 0;
Print["=== symbolic reconstruction vs closed form ==="];
Do[Module[{file, cf, fn},
   fn = If[d == 2, G2d, g4];
   file = V <> "blockValues-d" <> ToString[d] <>
     "-delta12-0.8791-delta34-1.5791-symbolic-zzbar-0.3-0.2-order120.m";
   Do[Module[{gnew = reconstruct[file, L, De], gcf = N[fn[De, L], wp], rel},
      rel = Abs[(gnew - gcf)/gcf]; maxrel = Max[maxrel, rel];
      Print["  d=", d, " L=", L, " Delta=", N[De], "  rel.diff = ",
        ScientificForm[N[rel, 4]]];
      ], {L, 0, 2}, {De, {13/5, 37/10, 53/10}}];
   ], {d, {2, 4}}];

Print["=== delta-list vs closed form (d=2) ==="];
Module[{data, file},
  file = V <> "blockValues-d2-delta12-0.8791-delta34-1.5791-deltalist-zzbar-0.3-0.2-order120.m";
  data = Get[file];
  Do[Module[{ds, De, gnew, gcf, rel},
     ds = {"2.6", "3.124151", "4.3"}[[i]];
     De = {26/10, 3124151/1000000, 43/10}[[i]];
     gnew = SetPrecision[blockValue[ds, L] /. data, wp];
     gcf = N[G2d[De, L], wp]; rel = Abs[(gnew - gcf)/gcf]; maxrel = Max[maxrel, rel];
     Print["  d=2 L=", L, " Delta=", ds, "  rel.diff = ", ScientificForm[N[rel, 4]]];
     ], {i, 3}, {L, 0, 2}]];

Print["=== MAX rel.diff over all cases = ", ScientificForm[N[maxrel, 4]], " ==="];
