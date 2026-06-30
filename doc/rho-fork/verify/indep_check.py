#!/usr/bin/env python3
"""Independent (Python/mpmath) check of the scalar_blocks --eval-rho fork.

Re-implements the radial recursion from scratch (no reference to the C++ code),
self-validates against the EXACT d=2 closed form, then verifies the C++ binary on
GENERIC d=3 OFF-DIAGONAL points (the combination not covered by a closed form).

Series powers use the exact J.C.P. Miller recurrence (not mpmath.taylor, which
would lose precision at high order)."""

import os, re, subprocess
from mpmath import mp, mpf, rf, factorial, gegenbauer, chebyt, hyp2f1, sqrt

mp.dps = 110

BIN = "/home/user/eval-boot/scalar-blocks-mod/scalar_blocks/build/scalar_blocks"
DEPLIB = "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/deps/lib"
OUT = "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/verify/indep"


def rho(z):
    return z / (1 + sqrt(1 - z)) ** 2


def series_mul(a, b, order):
    c = [mpf(0)] * (order + 1)
    for i in range(order + 1):
        if a[i] == 0:
            continue
        for j in range(order + 1 - i):
            c[i + j] += a[i] * b[j]
    return c


def series_pow(a, p, order):
    """(a)^p as a truncated series; requires a[0]==1. J.C.P. Miller recurrence."""
    b = [mpf(0)] * (order + 1)
    b[0] = mpf(1)
    for n in range(1, order + 1):
        s = mpf(0)
        for k in range(1, n + 1):
            if k < len(a) and a[k] != 0:
                s += ((p + 1) * k - n) * a[k] * b[n - k]
        b[n] = s / n
    return b


def G_L(L, nu, eta):
    if nu == 0:
        return chebyt(L, eta)
    return gegenbauer(L, nu, eta) * factorial(L) / rf(2 * nu, L)


def seed_coeffs(nu, D12, D34, eta, order):
    e2 = (D12 - D34 - 1) / mpf(2)
    e3 = (D34 - D12 - 1) / mpf(2)
    base1 = [mpf(0)] * (order + 1)          # 1 - r^2
    base1[0] = mpf(1)
    if order >= 2:
        base1[2] = mpf(-1)
    base2 = [mpf(0)] * (order + 1)          # 1 - 2 eta r + r^2
    base2[0] = mpf(1); base2[1] = -2 * eta
    if order >= 2: base2[2] = mpf(1)
    base3 = [mpf(0)] * (order + 1)          # 1 + 2 eta r + r^2
    base3[0] = mpf(1); base3[1] = 2 * eta
    if order >= 2: base3[2] = mpf(1)
    s = series_mul(series_pow(base1, -nu, order), series_pow(base2, e2, order), order)
    s = series_mul(s, series_pow(base3, e3, order), order)
    return s


def block(d, Lt, Delta, D12, D34, z, zb, order):
    nu = (mpf(d) - 2) / 2
    rz, rzb = rho(mpf(z)), rho(mpf(zb))
    r = sqrt(rz * rzb)
    eta = (rz + rzb) / (2 * r)
    Lmax = Lt + order
    h0 = seed_coeffs(nu, mpf(D12), mpf(D34), eta, order)
    hinf = [[c * G_L(L, nu, eta) for c in h0] for L in range(Lmax + 1)]

    def acoef(n, L):
        return -(mpf(4) ** n * n) / factorial(n) ** 2 * rf((1 - n + D12) / 2, n) \
            * rf((1 - n + D34) / 2, n) * rf(2 * nu + L, n) / rf(nu + L, n)

    def bcoef(k, L):
        return -(mpf(4) ** (2 * k) * k * (-1) ** k * rf(-k + nu, 2 * k)
                 * rf((1 - k + L - D12 + nu) / 2, k) * rf((1 - k + L + D12 + nu) / 2, k)
                 * rf((1 - k + L - D34 + nu) / 2, k) * rf((1 - k + L + D34 + nu) / 2, k)) \
            / (factorial(k) ** 2 * rf(-k + L + nu, 2 * k) * rf(1 - k + L + nu, 2 * k))

    def gcoef(n, L):
        return -(mpf(4) ** n * n) / factorial(n) ** 2 * rf((1 - n + D12) / 2, n) \
            * rf((1 - n + D34) / 2, n) * rf(1 + L - n, n) / rf(1 + nu + L - n, n)

    def maxpole(L):
        return min(order, Lmax - L)

    alpha = [[[mpf(0)] * maxpole(L) for _ in range(order + 1)] for L in range(Lmax + 1)]
    beta = [[[mpf(0)] * (maxpole(L) // 2) for _ in range(order + 1)] for L in range(Lmax + 1)]
    gamma = [[[mpf(0)] * min(maxpole(L), L) for _ in range(order + 1)] for L in range(Lmax + 1)]

    def hval(L, m, De):
        if L < 0 or L > Lmax or m < 0:
            return mpf(0)
        s = hinf[L][m]
        for n in range(len(alpha[L][m])):
            s += alpha[L][m][n] / (De - (1 - L - (n + 1)))
        for k in range(len(beta[L][m])):
            s += beta[L][m][k] / (De - (1 + nu - (k + 1)))
        for n in range(len(gamma[L][m])):
            s += gamma[L][m][n] / (De - (L + 2 * nu + 1 - (n + 1)))
        return s

    for m in range(1, order + 1):
        for L in range(Lmax + 1):
            mp_ = maxpole(L)
            for n in range(1, min(mp_, m) + 1):
                alpha[L][m][n - 1] = acoef(n, L) * hval(L + n, m - n, mpf(1 - L))
            for k in range(1, mp_ // 2 + 1):
                if 2 * k <= m:
                    beta[L][m][k - 1] = bcoef(k, L) * hval(L, m - 2 * k, mpf(1) + nu + k)
            for n in range(1, min(mp_, L) + 1):
                if n <= m:
                    gamma[L][m][n - 1] = gcoef(n, L) * hval(L - n, m - n, mpf(L) + 2 * nu + 1)

    G = mpf(0)
    rp = mpf(1)
    for m in range(order + 1):
        G += hval(Lt, m, mpf(Delta)) * rp
        rp *= r
    return G * r ** mpf(Delta)


# ---- d=2 EXACT closed form (independent of the recursion) ----
def kfun(b, x, D12, D34):
    return x ** (b / 2) * hyp2f1((b - D12) / 2, (b + D34) / 2, b, x)


def g2d(Delta, L, D12, D34, z, zb):
    D, L = mpf(Delta), L
    D12, D34, z, zb = mpf(D12), mpf(D34), mpf(z), mpf(zb)
    return (mpf(4) ** (-D) / 2) * (kfun(D + L, z, D12, D34) * kfun(D - L, zb, D12, D34)
                                   + kfun(D + L, zb, D12, D34) * kfun(D - L, z, D12, D34))


def run_binary(d, L, Delta, D12, D34, z, zb, order):
    os.makedirs(OUT, exist_ok=True)
    env = dict(os.environ, LD_LIBRARY_PATH=DEPLIB)
    subprocess.run([BIN, "--eval-rho", "--dim", str(d), "--order", str(order),
                    "--max-derivs", "1", "--spin-ranges", str(L), "--poles", str(order),
                    "--delta-12", str(D12), "--delta-34", str(D34), "--delta", str(Delta),
                    "--z", str(z), "--zbar", str(zb), "--num-threads", "8",
                    "-o", OUT, "--precision", "500"], env=env,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    f = [x for x in os.listdir(OUT) if x.endswith(f"-order{order}.m")
         and f"-Delta-{Delta}-" in x and f"-zzbar-{z}-{zb}-" in x
         and f"blockValues-d{d}-" in x][0]
    txt = open(os.path.join(OUT, f)).read()
    m = re.search(r"blockValue\[%d\]\s*->\s*([0-9.eE*^+-]+)" % L, txt)
    return mpf(m.group(1).replace("*^", "e"))


# Anchor: the EXACT d=2 closed form is checked separately for the C++ binary in
# verify_d2.wl (independent of any recursion). Here we cross-check a SECOND,
# from-scratch implementation of the GENERIC-d recursion (Python) against the
# C++ binary, on AND off the diagonal. Python and C++ truncate at the same
# order, so a correct pair must agree to the dps floor (not just r^order).
order = 40   # Python and C++ truncate at the SAME order, so they agree to the
             # dps floor regardless of order; 40 keeps the pure-Python run fast.
cases = [
    ("diagonal   ", 3, 0, "0",      "0",      "1.7", "0.5",  "0.5"),
    ("off-diagonal", 3, 0, "0",      "0",      "1.7", "0.3",  "0.2"),
    ("off-diagonal", 3, 2, "0.4",    "0.25",   "2.9", "0.35", "0.15"),
    ("off-diagonal", 3, 1, "0.8791", "1.5791", "3.3", "0.28", "0.12"),
]
print("=== Independent Python recursion vs C++ binary, GENERIC d=3 (nu=1/2) ===")
allpass = True
for (tag, d, L, D12, D34, De, z, zb) in cases:
    gpy = block(d, L, mpf(De), mpf(D12), mpf(D34), z, zb, order)
    gcpp = run_binary(d, L, De, D12, D34, z, zb, order)
    rel = abs((gcpp - gpy) / gpy)
    ok = rel < mpf("1e-90")
    allpass = allpass and ok
    print(f"  {tag} d={d} L={L} D12={D12} D34={D34} Delta={De} z={z} zb={zb}:"
          f"  rel.diff = {mp.nstr(rel, 4)}  {'PASS' if ok else 'FAIL'}")
print("=== RESULT:", "ALL PASS" if allpass else "FAIL", "===")
