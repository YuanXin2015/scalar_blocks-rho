#!/usr/bin/env python3
"""Independent verification of the scalar_blocks `--eval-rho-symbolic` feature.

The symbolic output gives, per spin L, an analytic-in-Delta decomposition
    G(Delta, L) = r^Delta * ( blockConst[L]
                              + sum_{p,c1,c2 in blockPoles[L]} c1/(Delta-p)
                                                              + c2/(Delta-p)^2 )

For each (dim, point) case this script:
  1. runs `--eval-rho-symbolic`, parses blockConst[L] and blockPoles[L],
  2. reconstructs G(Delta, L) for several generic Delta (away from poles),
  3. compares the reconstruction to
       (a) `--eval-rho --delta Delta` numeric   (same algorithm -> < 1e-90),
       (b) an INDEPENDENT oracle:
             d=2 -> exact d=2 closed form        (truncation-limited tol),
             d=4 -> exact d=4 closed form         (truncation-limited tol),
             d=3 -> from-scratch radial recursion (same order -> < 1e-90).
  It also checks the metadata r against an independent recomputation from z,zb.

Run (after the feature is built):
  PREFIX=/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/deps
  LD_LIBRARY_PATH=$PREFIX/lib python3 check_symbolic.py
    [--order 80] [--dps 140] [--precision 500] [--threads 8]
"""

import os
import sys
import argparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import featcheck_oracles as O
from mpmath import mp, mpf

TOL_NUM = mpf(10) ** (-90)    # reconstruction vs numeric --eval-rho (same algo)
TOL_REC = mpf(10) ** (-90)    # generic-d recursion oracle (same order)
TOL_RMETA = mpf(10) ** (-90)  # metadata r vs independent recomputation


def rel(a, b):
    return abs((a - b) / b) if b != 0 else abs(a - b)


CASES = [
    dict(dim=2, label="diagonal    ", z="0.5", zb="0.5", D12="0.8791", D34="1.5791"),
    dict(dim=2, label="off-diagonal", z="0.3", zb="0.2", D12="0", D34="0"),
    dict(dim=3, label="diagonal    ", z="0.5", zb="0.5", D12="0", D34="0"),
    dict(dim=3, label="off-diagonal", z="0.3", zb="0.2", D12="0.8791", D34="1.5791"),
    dict(dim=4, label="diagonal    ", z="0.5", zb="0.5", D12="0", D34="0"),
    dict(dim=4, label="off-diagonal", z="0.3", zb="0.2", D12="0.4", D34="0.25"),
]
DELTAS = ["3.317", "4.631", "5.913"]   # generic, away from all unitarity poles
SPINS = [0, 1, 2]


def oracle_value(dim, L, delta, D12, D34, z, zb, order):
    r, _ = O.r_eta_from_z(mpf(z), mpf(zb))
    if dim == 2:
        return O.g2d(delta, L, D12, D34, z, zb), O.closed_tol(r, order), "closed"
    if dim == 4:
        return O.g4_closed(delta, L, D12, D34, z, zb), O.closed_tol(r, order), "closed"
    ev, _, _ = O.build_recursion(3, D12, D34, z, zb, order, max(SPINS))
    return ev(L, delta), TOL_REC, "recursion"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--order", type=int, default=80)
    ap.add_argument("--dps", type=int, default=140)
    ap.add_argument("--precision", type=int, default=500,
                    help="binary working precision in bits")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--skip-recursion-oracle", action="store_true",
                    help="skip the (slow) from-scratch d=3 recursion oracle; "
                         "d=2/d=4 closed-form oracles and all reconstruction-vs-"
                         "numeric checks still run")
    args = ap.parse_args()
    O.set_precision(args.dps)

    print("=== check_symbolic.py  (order=%d, mp.dps=%d, prec=%d bits) ==="
          % (args.order, args.dps, args.precision))
    print("Binary: %s" % O.BIN)
    ok, lines = O.selftest()
    for ln in lines:
        print(ln)
    if not ok:
        print("Oracle self-test FAILED -- aborting.")
        print("=== RESULT: FAIL ===")
        return 1
    print()

    allpass = True
    for c in CASES:
        dim, lab = c["dim"], c["label"]
        z, zb, D12, D34 = c["z"], c["zb"], c["D12"], c["D34"]
        print("--- d=%d %s  z=%s zb=%s  D12=%s D34=%s ---"
              % (dim, lab.strip(), z, zb, D12, D34))

        base = O.base_eval_args(dim, args.order, args.precision, args.threads,
                                D12, D34, z, zb, spin_ranges="0-2")

        # 1. symbolic run.
        try:
            symf = O.run_binary(base + ["--eval-rho-symbolic"],
                                tag="sym_d%d" % dim, allow_eval_rho_retry=True)
            sym = O.parse_symbolic(symf)
            r_meta, _ = O.parse_metadata_r_eta(O.read_m(symf))
        except Exception as e:
            print("  RUN/PARSE ERROR (--eval-rho-symbolic): %s" % e)
            print("  -> FAIL (case)\n")
            allpass = False
            continue

        # metadata r sanity vs independent recomputation.
        r_calc, _ = O.r_eta_from_z(mpf(z), mpf(zb))
        if r_meta is None:
            print("  [r] metadata r missing -> FAIL")
            allpass = False
            r_use = r_calc
        else:
            rd = rel(r_meta, r_calc)
            good = rd < TOL_RMETA
            allpass = allpass and good
            print("  [r] metadata r vs recompute  rel=%s  %s"
                  % (mp.nstr(rd, 3), "PASS" if good else "FAIL"))
            r_use = r_meta

        # numeric --eval-rho per Delta (covers all spins at once).
        numvals = {}
        for d in DELTAS:
            try:
                nf = O.run_binary(base + ["--eval-rho", "--delta", d],
                                  tag="num_d%d" % dim)
                numvals[d] = O.parse_block_values_single(nf)
            except Exception as e:
                print("  RUN/PARSE ERROR (--delta %s): %s" % (d, e))
                allpass = False

        for d in DELTAS:
            for L in SPINS:
                if L not in sym:
                    print("  MISSING blockConst[%d] -> FAIL" % L)
                    allpass = False
                    continue
                A, poles = sym[L]
                grec = O.reconstruct(r_use, d, A, poles)

                # (a) reconstruction vs numeric --eval-rho.
                if d in numvals and L in numvals[d]:
                    rd = rel(grec, numvals[d][L])
                    good = rd < TOL_NUM
                    allpass = allpass and good
                    print("  [a] recon-vs-numeric delta=%-7s L=%d  rel=%s  %s"
                          % (d, L, mp.nstr(rd, 3), "PASS" if good else "FAIL"))
                else:
                    print("  [a] numeric value missing delta=%s L=%d -> FAIL" % (d, L))
                    allpass = False

                # (b) reconstruction vs independent oracle.
                if dim == 3 and args.skip_recursion_oracle:
                    continue
                if dim == 4 and mpf(z) == mpf(zb):
                    # d=4 closed form is singular on the diagonal; [a] covers it.
                    continue
                ov, tol, kind = oracle_value(dim, L, d, D12, D34, z, zb, args.order)
                rd = rel(grec, ov)
                good = rd < tol
                allpass = allpass and good
                print("  [b] recon-vs-oracle(%s) delta=%-7s L=%d  rel=%s  (tol=%s)  %s"
                      % (kind, d, L, mp.nstr(rd, 3), mp.nstr(tol, 2),
                         "PASS" if good else "FAIL"))
        print()

    print("=== RESULT:", "ALL PASS" if allpass else "FAIL", "===")
    return 0 if allpass else 1


if __name__ == "__main__":
    raise SystemExit(main())
