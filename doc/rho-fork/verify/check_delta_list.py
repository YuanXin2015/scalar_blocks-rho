#!/usr/bin/env python3
"""Independent verification of the scalar_blocks `--delta-list` feature.

For each (dim, point) case it:
  1. runs the binary once with `--delta-list "d1,d2,d3"`,
  2. runs the binary separately with `--eval-rho --delta d` for each d,
  3. asserts every (delta, L) value from the list equals the single-run value
     to < 1e-100 (same algorithm, must match to the precision floor),
  4. cross-checks the list values against a fully INDEPENDENT oracle:
       d=2 -> exact d=2 closed form        (truncation-limited tolerance)
       d=4 -> exact d=4 closed form         (truncation-limited tolerance)
       d=3 -> from-scratch radial recursion (same order -> precision floor)

Run (after the feature is built):
  PREFIX=/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/deps
  LD_LIBRARY_PATH=$PREFIX/lib python3 check_delta_list.py
    [--order 80] [--dps 140] [--precision 500] [--threads 8]
(LD_LIBRARY_PATH is also set internally, so a bare `python3 check_delta_list.py`
works too.)
"""

import os
import sys
import argparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import featcheck_oracles as O
from mpmath import mp, mpf

TOL_SAME = mpf(10) ** (-100)   # delta-list vs single --delta (same algorithm)
TOL_REC = mpf(10) ** (-90)     # generic-d recursion oracle (same order)


def rel(a, b):
    return abs((a - b) / b) if b != 0 else abs(a - b)


CASES = [
    dict(dim=3, label="diagonal    ", z="0.5", zb="0.5",
         D12="0", D34="0", deltas=["1.7", "3.317", "4.631"]),
    dict(dim=3, label="off-diagonal", z="0.3", zb="0.2",
         D12="0.8791", D34="1.5791", deltas=["3.317", "4.631", "5.913"]),
    dict(dim=4, label="diagonal    ", z="0.5", zb="0.5",
         D12="0", D34="0", deltas=["3.317", "4.631", "5.913"]),
    dict(dim=4, label="off-diagonal", z="0.3", zb="0.2",
         D12="0.4", D34="0.25", deltas=["3.317", "4.631", "5.913"]),
    dict(dim=2, label="diagonal    ", z="0.5", zb="0.5",
         D12="0.8791", D34="1.5791", deltas=["3.317", "4.631"]),
    dict(dim=2, label="off-diagonal", z="0.3", zb="0.2",
         D12="0", D34="0", deltas=["3.317", "4.631"]),
]
SPINS = [0, 1, 2]


def oracle_value(dim, L, delta, D12, D34, z, zb, order):
    """Independent block value; returns (value, tolerance, kind)."""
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
                         "d=2/d=4 closed-form oracles and all same-algorithm "
                         "checks still run")
    args = ap.parse_args()
    O.set_precision(args.dps)

    print("=== check_delta_list.py  (order=%d, mp.dps=%d, prec=%d bits) ==="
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
        deltas = c["deltas"]
        hdr = ("--- d=%d %s  z=%s zb=%s  D12=%s D34=%s  deltas=%s ---"
               % (dim, lab.strip(), z, zb, D12, D34, ",".join(deltas)))
        print(hdr)

        base = O.base_eval_args(dim, args.order, args.precision, args.threads,
                                D12, D34, z, zb, spin_ranges="0-2")
        try:
            lf = O.run_binary(base + ["--delta-list", ",".join(deltas)],
                              tag="dl_d%d" % dim, allow_eval_rho_retry=True)
            listvals = O.parse_block_values_list(lf)
        except Exception as e:
            print("  RUN/PARSE ERROR (--delta-list): %s" % e)
            print("  -> FAIL (case)")
            allpass = False
            print()
            continue

        # (A) delta-list vs three separate --delta runs.
        for d in deltas:
            try:
                sf = O.run_binary(base + ["--eval-rho", "--delta", d],
                                  tag="sd_d%d" % dim)
                singvals = O.parse_block_values_single(sf)
            except Exception as e:
                print("  RUN/PARSE ERROR (--delta %s): %s" % (d, e))
                allpass = False
                continue
            for L in SPINS:
                if (mpf(d), L) not in listvals:
                    print("  [A] MISSING list key (delta=%s, L=%d)  -> FAIL" % (d, L))
                    allpass = False
                    continue
                if L not in singvals:
                    print("  [A] MISSING single key L=%d (delta=%s)  -> FAIL" % (L, d))
                    allpass = False
                    continue
                a = listvals[(mpf(d), L)]
                b = singvals[L]
                rd = rel(a, b)
                good = rd < TOL_SAME
                allpass = allpass and good
                print("  [A] list-vs-single delta=%-7s L=%d  rel=%s  %s"
                      % (d, L, mp.nstr(rd, 3), "PASS" if good else "FAIL"))

        # (B) delta-list vs independent oracle.
        if dim == 3 and args.skip_recursion_oracle:
            print("  [B] recursion oracle SKIPPED (--skip-recursion-oracle)")
            print()
            continue
        if dim == 4 and mpf(z) == mpf(zb):
            # The d=4 Casimir-raising closed form has a (z*zb)/(z-zb) prefactor,
            # singular on the diagonal.  [A] (list-vs-single) covers the diagonal;
            # off-diagonal d=4 is cross-checked against the closed form below.
            print("  [B] closed-form oracle SKIPPED (d=4 form singular on the diagonal)")
            print()
            continue
        for d in deltas:
            for L in SPINS:
                if (mpf(d), L) not in listvals:
                    continue
                a = listvals[(mpf(d), L)]
                ov, tol, kind = oracle_value(dim, L, d, D12, D34, z, zb, args.order)
                rd = rel(a, ov)
                good = rd < tol
                allpass = allpass and good
                print("  [B] oracle(%s) delta=%-7s L=%d  rel=%s  (tol=%s)  %s"
                      % (kind, d, L, mp.nstr(rd, 3), mp.nstr(tol, 2),
                         "PASS" if good else "FAIL"))
        print()

    print("=== RESULT:", "ALL PASS" if allpass else "FAIL", "===")
    return 0 if allpass else 1


if __name__ == "__main__":
    raise SystemExit(main())
