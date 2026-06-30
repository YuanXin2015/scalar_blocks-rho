#!/usr/bin/env python3
"""Shared, INDEPENDENT oracle + parsing/runner infrastructure for verifying the
two new scalar_blocks options `--delta-list` and `--eval-rho-symbolic`.

This module re-implements the physics from scratch (no reference to the C++):
  * the EXACT d=2 closed form (verify_d2.wl convention),
  * the EXACT d=4 closed form via the Dolan-Osborn / Casimir raising operator
    (verify_d4.wl convention), with an analytic-derivative implementation that
    is self-checked at runtime against a fully numerical (mpmath.diff) one,
  * the generic-d radial recursion (J.C.P. Miller series powers), copied
    verbatim from the already-validated design/verify/indep_check.py, plus a
    build-once/evaluate-many refactor (block_multi) that is self-checked against
    the verbatim version.

It also provides robust Mathematica `.m` parsing (handles the `*^` exponent and
arbitrary whitespace/newlines, including numbers wrapped across lines) and a
binary runner that writes each invocation into a fresh directory.

Nothing here runs the binary at import time.  The check scripts call set_*().
"""

import os
import re
import glob
import shutil
import subprocess

from mpmath import mp, mpf, rf, factorial, gegenbauer, chebyt, hyp2f1, sqrt, diff

# --------------------------------------------------------------------------
# Paths (overridable from the environment so the master can relocate things).
# --------------------------------------------------------------------------
BIN = os.environ.get(
    "SB_BIN",
    "/home/user/eval-boot/scalar-blocks-mod/scalar_blocks/build/scalar_blocks")
DEPLIB = os.environ.get(
    "SB_DEPLIB",
    "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/deps/lib")
OUTBASE = os.environ.get(
    "SB_OUTBASE",
    "/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/verify/featcheck")

_run_counter = 0


def set_precision(dps):
    mp.dps = int(dps)


# --------------------------------------------------------------------------
# Coordinates (must match src/.../eval_rho/rho_to_r_eta.hxx exactly).
# --------------------------------------------------------------------------
def rho_of_z(z):
    return mpf(z) / (1 + sqrt(1 - mpf(z))) ** 2


def r_eta_from_z(z, zb):
    rz, rzb = rho_of_z(z), rho_of_z(zb)
    r = sqrt(rz * rzb)
    eta = (rz + rzb) / (2 * r)
    return r, eta


# ==========================================================================
# EXACT d=2 closed form  (verify_d2.wl convention).
#   G2d = (4^-Delta/2)[ k_{D+L}(z) k_{D-L}(zb) + (z<->zb) ]
#   k_b(x) = x^(b/2) 2F1((b-D12)/2, (b+D34)/2; b; x)
# ==========================================================================
def kf(beta, x, D12, D34):
    beta = mpf(beta)
    return x ** (beta / 2) * hyp2f1((beta - D12) / 2, (beta + D34) / 2, beta, x)


def g2d(Delta, L, D12, D34, z, zb):
    D = mpf(Delta)
    L = mpf(L)
    D12, D34, z, zb = mpf(D12), mpf(D34), mpf(z), mpf(zb)
    return (mpf(4) ** (-D) / 2) * (
        kf(D + L, z, D12, D34) * kf(D - L, zb, D12, D34)
        + kf(D + L, zb, D12, D34) * kf(D - L, z, D12, D34))


# ==========================================================================
# EXACT d=4 closed form via the Casimir raising operator (verify_d4.wl):
#   G^{4}_{De,L} = 1/(2(De-2)(L+1)^2) * Ezzb[ G^{2}_{De-1,L+1} ]
#   Ezzb = (z zb)/(z-zb) ( Dz[.,z] - Dz[.,zb] )
#   Dz[f,x] = x^2 (1-x) f'' - (a+b+1) x^2 f' - a b x f,   a=-D12/2, b=D34/2
# Implemented with ANALYTIC derivatives of k_beta (g4_closed) and, for the
# runtime self-check, with fully numerical mpmath.diff derivatives
# (g4_closed_numeric).  The two must agree -> validates the analytic oracle.
# ==========================================================================
def _kf_derivs(beta, x, D12, D34):
    """Return (f, f', f'') of k_beta(x) wrt x, analytically."""
    beta = mpf(beta)
    x = mpf(x)
    p = (beta - D12) / 2
    q = (beta + D34) / 2
    c = beta
    F0 = hyp2f1(p, q, c, x)
    F1 = (p * q / c) * hyp2f1(p + 1, q + 1, c + 1, x)
    F2 = (p * (p + 1) * q * (q + 1) / (c * (c + 1))) \
        * hyp2f1(p + 2, q + 2, c + 2, x)
    e = beta / 2
    xe = x ** e
    f0 = xe * F0
    f1 = e * x ** (e - 1) * F0 + xe * F1
    f2 = e * (e - 1) * x ** (e - 2) * F0 + 2 * e * x ** (e - 1) * F1 + xe * F2
    return f0, f1, f2


def g4_closed(Delta, L, D12, D34, z, zb):
    De = mpf(Delta)
    L = int(L)
    D12, D34, z, zb = mpf(D12), mpf(D34), mpf(z), mpf(zb)
    a = -D12 / 2
    b = D34 / 2
    Deltaold = De - 1
    Lold = L + 1
    A = Deltaold + Lold     # beta of the "+" k-factor
    B = Deltaold - Lold     # beta of the "-" k-factor
    C = mpf(4) ** (-Deltaold) / 2
    fA0z, fA1z, fA2z = _kf_derivs(A, z, D12, D34)
    fB0z, fB1z, fB2z = _kf_derivs(B, z, D12, D34)
    fA0b, fA1b, fA2b = _kf_derivs(A, zb, D12, D34)
    fB0b, fB1b, fB2b = _kf_derivs(B, zb, D12, D34)
    # g2(z,zb) = C ( fA(z) fB(zb) + fA(zb) fB(z) )
    # derivatives wrt first argument z (zb held fixed):
    h0 = C * (fA0z * fB0b + fA0b * fB0z)
    h1 = C * (fA1z * fB0b + fA0b * fB1z)
    h2 = C * (fA2z * fB0b + fA0b * fB2z)
    Dz_z = z ** 2 * (1 - z) * h2 - (a + b + 1) * z ** 2 * h1 - a * b * z * h0
    # derivatives wrt second argument zb (z held fixed):
    g1 = C * (fA0z * fB1b + fA1b * fB0z)
    g2v = C * (fA0z * fB2b + fA2b * fB0z)
    Dz_zb = zb ** 2 * (1 - zb) * g2v - (a + b + 1) * zb ** 2 * g1 \
        - a * b * zb * h0
    ezzb = (z * zb) / (z - zb) * (Dz_z - Dz_zb)
    return ezzb / (2 * (De - 2) * (L + 1) ** 2)


def g4_closed_numeric(Delta, L, D12, D34, z, zb):
    """Same d=4 block, but the z/zb derivatives are taken numerically with
    mpmath.diff -> independent of the analytic _kf_derivs.  Used only to
    self-validate g4_closed (no binary involved)."""
    De = mpf(Delta)
    L = int(L)
    D12, D34, z, zb = mpf(D12), mpf(D34), mpf(z), mpf(zb)
    a = -D12 / 2
    b = D34 / 2
    Deltaold = De - 1
    Lold = L + 1

    def g2(zz, zbb):
        return (mpf(4) ** (-Deltaold) / 2) * (
            kf(Deltaold + Lold, zz, D12, D34) * kf(Deltaold - Lold, zbb, D12, D34)
            + kf(Deltaold + Lold, zbb, D12, D34) * kf(Deltaold - Lold, zz, D12, D34))

    fz = lambda x: g2(x, zb)
    Dz_z = z ** 2 * (1 - z) * diff(fz, z, 2) \
        - (a + b + 1) * z ** 2 * diff(fz, z, 1) - a * b * z * fz(z)
    fzb = lambda x: g2(z, x)
    Dz_zb = zb ** 2 * (1 - zb) * diff(fzb, zb, 2) \
        - (a + b + 1) * zb ** 2 * diff(fzb, zb, 1) - a * b * zb * fzb(zb)
    ezzb = (z * zb) / (z - zb) * (Dz_z - Dz_zb)
    return ezzb / (2 * (De - 2) * (L + 1) ** 2)


# ==========================================================================
# Generic-d radial recursion.  block_verbatim() is copied verbatim from
# design/verify/indep_check.py (already validated to the dps floor against the
# C++ binary on d=3 on/off diagonal).  build_recursion() is a build-once /
# evaluate-many refactor, self-checked against block_verbatim().
#
# NOTE: this recursion implements SINGLE poles only (alpha/beta/gamma); it is
# valid for GENERIC d (e.g. d=3, nu=1/2).  It is NOT used for even d (d=2,4),
# whose double poles need h_value -- those are covered by the closed forms.
# ==========================================================================
def _series_mul(a, b, order):
    c = [mpf(0)] * (order + 1)
    for i in range(order + 1):
        if a[i] == 0:
            continue
        for j in range(order + 1 - i):
            c[i + j] += a[i] * b[j]
    return c


def _series_pow(a, p, order):
    b = [mpf(0)] * (order + 1)
    b[0] = mpf(1)
    for n in range(1, order + 1):
        s = mpf(0)
        for k in range(1, n + 1):
            if k < len(a) and a[k] != 0:
                s += ((p + 1) * k - n) * a[k] * b[n - k]
        b[n] = s / n
    return b


def _G_L(L, nu, eta):
    if nu == 0:
        return chebyt(L, eta)
    return gegenbauer(L, nu, eta) * factorial(L) / rf(2 * nu, L)


def _seed_coeffs(nu, D12, D34, eta, order):
    e2 = (D12 - D34 - 1) / mpf(2)
    e3 = (D34 - D12 - 1) / mpf(2)
    base1 = [mpf(0)] * (order + 1)
    base1[0] = mpf(1)
    if order >= 2:
        base1[2] = mpf(-1)
    base2 = [mpf(0)] * (order + 1)
    base2[0] = mpf(1)
    base2[1] = -2 * eta
    if order >= 2:
        base2[2] = mpf(1)
    base3 = [mpf(0)] * (order + 1)
    base3[0] = mpf(1)
    base3[1] = 2 * eta
    if order >= 2:
        base3[2] = mpf(1)
    s = _series_mul(_series_pow(base1, -nu, order),
                    _series_pow(base2, e2, order), order)
    s = _series_mul(s, _series_pow(base3, e3, order), order)
    return s


def block_verbatim(d, Lt, Delta, D12, D34, z, zb, order):
    """VERBATIM copy of indep_check.py's block() (the validated reference)."""
    nu = (mpf(d) - 2) / 2
    rz, rzb = rho_of_z(mpf(z)), rho_of_z(mpf(zb))
    r = sqrt(rz * rzb)
    eta = (rz + rzb) / (2 * r)
    Lmax = Lt + order
    h0 = _seed_coeffs(nu, mpf(D12), mpf(D34), eta, order)
    hinf = [[c * _G_L(L, nu, eta) for c in h0] for L in range(Lmax + 1)]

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


_recursion_cache = {}


def build_recursion(d, D12, D34, z, zb, order, max_spin):
    """Build the Delta-independent recursion ONCE (shared Lmax = max_spin+order,
    exactly as the C++ binary does for a multi-spin run) and return an evaluator
    evaluate(Lt, Delta) -> G, plus (r, eta).  Cached per parameter tuple."""
    key = (str(d), str(D12), str(D34), str(z), str(zb), int(order),
           int(max_spin), mp.dps)
    if key in _recursion_cache:
        return _recursion_cache[key]

    nu = (mpf(d) - 2) / 2
    rz, rzb = rho_of_z(mpf(z)), rho_of_z(mpf(zb))
    r = sqrt(rz * rzb)
    eta = (rz + rzb) / (2 * r)
    D12m, D34m = mpf(D12), mpf(D34)
    Lmax = int(max_spin) + int(order)
    h0 = _seed_coeffs(nu, D12m, D34m, eta, order)
    hinf = [[c * _G_L(L, nu, eta) for c in h0] for L in range(Lmax + 1)]

    # The coefficients depend only on (n,L)/(k,L), not on m -- memoize so the
    # m-loop does not recompute them ~order times (large speedup at order 80).
    _ac, _bc, _gc = {}, {}, {}

    def acoef(n, L):
        key = (n, L)
        v = _ac.get(key)
        if v is None:
            v = -(mpf(4) ** n * n) / factorial(n) ** 2 * rf((1 - n + D12m) / 2, n) \
                * rf((1 - n + D34m) / 2, n) * rf(2 * nu + L, n) / rf(nu + L, n)
            _ac[key] = v
        return v

    def bcoef(k, L):
        key = (k, L)
        v = _bc.get(key)
        if v is None:
            v = -(mpf(4) ** (2 * k) * k * (-1) ** k * rf(-k + nu, 2 * k)
                  * rf((1 - k + L - D12m + nu) / 2, k) * rf((1 - k + L + D12m + nu) / 2, k)
                  * rf((1 - k + L - D34m + nu) / 2, k) * rf((1 - k + L + D34m + nu) / 2, k)) \
                / (factorial(k) ** 2 * rf(-k + L + nu, 2 * k) * rf(1 - k + L + nu, 2 * k))
            _bc[key] = v
        return v

    def gcoef(n, L):
        key = (n, L)
        v = _gc.get(key)
        if v is None:
            v = -(mpf(4) ** n * n) / factorial(n) ** 2 * rf((1 - n + D12m) / 2, n) \
                * rf((1 - n + D34m) / 2, n) * rf(1 + L - n, n) / rf(1 + nu + L - n, n)
            _gc[key] = v
        return v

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

    def evaluate(Lt, Delta):
        G = mpf(0)
        rp = mpf(1)
        De = mpf(Delta)
        for m in range(order + 1):
            G += hval(Lt, m, De) * rp
            rp *= r
        return G * r ** De

    out = (evaluate, r, eta)
    _recursion_cache[key] = out
    return out


# ==========================================================================
# Symbolic reconstruction:  G(Delta) = r^Delta ( A + sum c1/(D-p) + c2/(D-p)^2 )
# ==========================================================================
def reconstruct(r, Delta, A, poles):
    r = mpf(r)
    De = mpf(Delta)
    s = mpf(A)
    for (p, c1, c2) in poles:
        dd = De - mpf(p)
        s += mpf(c1) / dd + mpf(c2) / (dd * dd)
    return r ** De * s


# ==========================================================================
# Truncation-aware tolerance for closed-form (radially-truncated) comparisons.
# The binary truncates the radial series at `order`, so binary-vs-exact differs
# by ~ r^(order+1) (times slowly-growing coefficients).  We accept up to a
# generous ceiling that is still far below any real formula bug (which is O(1)).
# ==========================================================================
def closed_tol(r, order):
    floor = (mpf(r) ** (int(order) + 1)) * mpf(10) ** 14
    ceil = mpf(10) ** (-30)
    return floor if floor > ceil else ceil


# ==========================================================================
# Mathematica `.m` parsing -- mpmath only, fully whitespace/newline tolerant.
# ==========================================================================
# A Mathematica number literal, possibly with a `*^` exponent.
_NUM = r'[-+]?[0-9][0-9.]*(?:\*\^[-+]?[0-9]+)?'
_num_re = re.compile(_NUM)


def _to_mpf(tok):
    return mpf(tok.replace('*^', 'e'))


def normalize_m(text):
    """Strip (* comments *), join backslash-continued lines, and remove ALL
    whitespace (this also re-joins any number the writer wrapped across lines).
    Removing whitespace is safe: every structural token is whitespace-free and
    the only string literals (coord/dim strings) contain no spaces."""
    text = re.sub(r'\(\*.*?\*\)', '', text, flags=re.S)   # drop comments
    text = text.replace('\\\n', '').replace('\\\r\n', '')  # join continuations
    text = re.sub(r'\s+', '', text)                        # remove whitespace
    return text


def read_m(path):
    with open(path) as fh:
        return normalize_m(fh.read())


def parse_metadata_r_eta(text):
    """Return (r, eta) as mpf from the metadata.  Lookbehind avoids matching the
    'r->' inside 'order->' and the like."""
    out = {}
    for name in ('r', 'eta'):
        m = re.search(r'(?<![A-Za-z0-9_])' + name + r'->(' + _NUM + r')', text)
        out[name] = _to_mpf(m.group(1)) if m else None
    return out['r'], out['eta']


def parse_block_values_single(path):
    """Existing single-`--delta` format:  blockValue[L] -> num.
    Returns {int L: mpf value}."""
    text = read_m(path)
    res = {}
    for L, val in re.findall(r'blockValue\[(-?\d+)\]->(' + _NUM + r')', text):
        res[int(L)] = _to_mpf(val)
    if not res:
        raise ValueError("No blockValue[L] entries found in " + path)
    return res


def parse_block_values_list(path):
    """`--delta-list` format:  blockValue["<delta>", L] -> num.
    Returns {(mpf delta, int L): mpf value}."""
    text = read_m(path)
    res = {}
    for ds, L, val in re.findall(
            r'blockValue\["([^"]*)",(-?\d+)\]->(' + _NUM + r')', text):
        res[(mpf(ds), int(L))] = _to_mpf(val)
    if not res:
        raise ValueError('No blockValue["d", L] entries found in ' + path)
    return res


def _extract_braced(s, start):
    """Given s[start]=='{', return the balanced {...} substring."""
    depth = 0
    for i in range(start, len(s)):
        if s[i] == '{':
            depth += 1
        elif s[i] == '}':
            depth -= 1
            if depth == 0:
                return s[start:i + 1]
    raise ValueError("Unbalanced braces from index %d" % start)


def parse_symbolic(path):
    """`--eval-rho-symbolic` format:
         blockConst[L] -> A
         blockPoles[L] -> { {p,c1,c2}, ... }
    Returns {int L: (mpf A, [(mpf p, mpf c1, mpf c2), ...])}."""
    text = read_m(path)
    consts = {}
    for L, val in re.findall(r'blockConst\[(-?\d+)\]->(' + _NUM + r')', text):
        consts[int(L)] = _to_mpf(val)
    poles = {}
    for m in re.finditer(r'blockPoles\[(-?\d+)\]->', text):
        L = int(m.group(1))
        brace = _extract_braced(text, m.end())          # the whole {{...},...}
        plist = []
        # Each pole term is a flat {...} (no nested braces) inside the outer
        # list.  Accept either {p,c1,c2} or {p,c1} (c2 defaults to 0).
        for content in re.findall(r'\{([^{}]*)\}', brace[1:-1]):
            nums = _num_re.findall(content)
            if len(nums) < 2:
                raise ValueError("Malformed pole term {%s} for L=%d in %s"
                                 % (content, L, path))
            p = _to_mpf(nums[0])
            c1 = _to_mpf(nums[1])
            c2 = _to_mpf(nums[2]) if len(nums) >= 3 else mpf(0)
            plist.append((p, c1, c2))
        poles[L] = plist
    if not consts:
        raise ValueError("No blockConst[L] entries found in " + path)
    out = {}
    for L in consts:
        out[L] = (consts[L], poles.get(L, []))
    return out


# ==========================================================================
# Binary runner.  Each invocation writes into a fresh directory; we then glob
# the single `.m` it produced (so we never depend on the exact filename).
# For the new switches we optionally retry with `--eval-rho` prepended, in case
# the implementer required it alongside the new flag.
# ==========================================================================
def base_eval_args(dim, order, precision_bits, threads, D12, D34, z, zb,
                   spin_ranges="0-2"):
    return ["--dim", str(dim), "--order", str(order), "--max-derivs", "1",
            "--spin-ranges", spin_ranges, "--delta-12", str(D12),
            "--delta-34", str(D34), "--poles", str(order),
            "--num-threads", str(threads), "--precision", str(precision_bits),
            "--z", str(z), "--zbar", str(zb)]


def _invoke(arglist, outdir):
    os.makedirs(outdir, exist_ok=True)
    env = dict(os.environ, LD_LIBRARY_PATH=DEPLIB)
    return subprocess.run([BIN] + arglist + ["-o", outdir],
                          env=env, capture_output=True, text=True)


def _fresh_dir(tag):
    global _run_counter
    _run_counter += 1
    d = os.path.join(OUTBASE, "%s_%d_%d" % (tag, os.getpid(), _run_counter))
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(d, exist_ok=True)
    return d


def run_binary(arglist, tag, allow_eval_rho_retry=False):
    """Run the binary with arglist; return the path to the single `.m` written.
    Raises RuntimeError with captured stdout/stderr on any failure."""
    if not os.path.exists(BIN):
        raise RuntimeError("Binary not found: " + BIN +
                           " (build it first; LD_LIBRARY_PATH=" + DEPLIB + ")")

    attempts = [arglist]
    if allow_eval_rho_retry and "--eval-rho" not in arglist:
        attempts.append(["--eval-rho"] + arglist)

    errors = []
    for attempt in attempts:
        outdir = _fresh_dir(tag)
        p = _invoke(attempt, outdir)
        files = sorted(glob.glob(os.path.join(outdir, "*.m")))
        if p.returncode == 0 and len(files) == 1:
            return files[0]
        errors.append(
            "  args: %s\n  rc=%s, .m files=%s\n  stdout: %s\n  stderr: %s"
            % (" ".join(attempt), p.returncode, files,
               p.stdout.strip()[-800:], p.stderr.strip()[-800:]))
    raise RuntimeError("Binary run failed for tag '%s':\n%s"
                       % (tag, "\n--\n".join(errors)))


# ==========================================================================
# Oracle self-tests (NO binary): validate g4_closed and build_recursion.
# ==========================================================================
def selftest():
    """Validate the analytic oracles against independent computations.
    Returns (ok: bool, lines: list[str])."""
    lines = []
    ok = True

    # (1) analytic k_beta derivatives vs mpmath.diff.
    bmax = mpf(0)
    for (beta, x, D12, D34) in [(mpf("3.7"), mpf("0.3"), mpf(0), mpf(0)),
                                (mpf("5.2"), mpf("0.45"), mpf("0.8791"),
                                 mpf("1.5791"))]:
        f0, f1, f2 = _kf_derivs(beta, x, D12, D34)
        n1 = diff(lambda t: kf(beta, t, D12, D34), x, 1)
        n2 = diff(lambda t: kf(beta, t, D12, D34), x, 2)
        e1 = abs((f1 - n1) / n1)
        e2 = abs((f2 - n2) / n2)
        bmax = max(bmax, e1, e2)
    ok1 = bmax < mpf(10) ** (-30)
    ok = ok and ok1
    lines.append("  [selftest] k_beta analytic vs numeric derivs: max rel %s  %s"
                 % (mp.nstr(bmax, 3), "PASS" if ok1 else "FAIL"))

    # (2) full d=4 closed form: analytic vs numerical (mpmath.diff) derivatives.
    bmax = mpf(0)
    for (De, L, D12, D34, z, zb) in [
            (mpf("3.317"), 0, mpf(0), mpf(0), mpf("0.3"), mpf("0.2")),
            (mpf("4.631"), 2, mpf("0.4"), mpf("0.25"), mpf("0.35"), mpf("0.15"))]:
        ga = g4_closed(De, L, D12, D34, z, zb)
        gn = g4_closed_numeric(De, L, D12, D34, z, zb)
        bmax = max(bmax, abs((ga - gn) / gn))
    ok2 = bmax < mpf(10) ** (-30)
    ok = ok and ok2
    lines.append("  [selftest] d=4 analytic vs numeric Casimir op:  max rel %s  %s"
                 % (mp.nstr(bmax, 3), "PASS" if ok2 else "FAIL"))

    # (3) build_recursion vs verbatim block (generic d=3), dps floor.
    order = 24
    ev, _, _ = build_recursion(3, mpf("0.4"), mpf("0.25"), mpf("0.35"),
                               mpf("0.15"), order, 2)
    bmax = mpf(0)
    for (Lt, De) in [(0, mpf("3.317")), (2, mpf("4.631"))]:
        a = ev(Lt, De)
        b = block_verbatim(3, Lt, De, mpf("0.4"), mpf("0.25"), mpf("0.35"),
                           mpf("0.15"), order)
        bmax = max(bmax, abs((a - b) / b))
    ok3 = bmax < mpf(10) ** (-60)
    ok = ok and ok3
    lines.append("  [selftest] build_recursion vs verbatim block: max rel %s  %s"
                 % (mp.nstr(bmax, 3), "PASS" if ok3 else "FAIL"))

    return ok, lines


if __name__ == "__main__":
    set_precision(140)
    ok, lines = selftest()
    print("Oracle self-tests (mp.dps=%d):" % mp.dps)
    for ln in lines:
        print(ln)
    print("Oracle self-test:", "ALL PASS" if ok else "FAIL")
    raise SystemExit(0 if ok else 1)
