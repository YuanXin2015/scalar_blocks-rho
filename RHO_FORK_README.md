# `scalar_blocks` — (rho, rhobar) evaluation fork

This fork adds an `--eval-rho` mode that **evaluates a conformal block at a
user-specified point** `(rho, rhobar)` (equivalently `(r, eta)` or `(z, zbar)`)
and a chosen exchanged dimension `Delta`, returning the number
`G_{Delta,L}(rho, rhobar)` for each requested spin `L`.  Upstream `scalar_blocks`
instead produces a table of z,zbar derivatives at the crossing-symmetric point.

The block is computed by directly summing the radial (rho) expansion

```
G_{Delta,L}(rho, rhobar) = r^Delta * sum_{m=0}^{order} h^L_m(Delta, eta) * r^m,
r = sqrt(rho*rhobar),   eta = (rho + rhobar)/(2 r) = cos(theta).
```

**All poles in Delta are kept** (no pole-shifting, no truncation): the number of
kept poles and the radial truncation are both controlled by `--order`.  The
truncation error is `O(r^{order+1})`, so the result is exact to arbitrary
precision as `--order` grows (for any point with `sqrt(|rho*rhobar|) < 1`).

## How it works (one-paragraph theory)

The existing recursion already computes the radial-series coefficients
`h^L_m(Delta)` keeping all Delta-poles; it only ever needed the diagonal value
`eta = 1`.  The residue recursion (alpha/beta/gamma) is **eta-independent** — all
`eta` dependence sits in the `Delta -> infinity` seed `h_infinity`, which off the
diagonal becomes spin-dependent through a Gegenbauer factor
`G_L(eta) = C_L^{nu}(eta) L!/Pochhammer(2 nu, L)` (`G_L(1)=1`, `nu=(d-2)/2`).  The
fork therefore (i) builds the per-spin, eta-aware seed
(`compute_h_infinity_full`), (ii) runs the unchanged recursion, and (iii) sums
the series at the target `(r, eta)`.  On the diagonal (`eta=1`) it reduces
bit-for-bit to the legacy behavior.  See `design/DESIGN.md` and the verification
in `design/verify/VERIFICATION.md`.

## Usage

```
build/scalar_blocks --eval-rho \
   --dim 3 --delta-12 0 --delta-34 0 \
   --delta 1.5 \
   --spin-ranges 0-4 \
   --z 0.5 --zbar 0.5 \          # one coordinate pair (see below)
   --order 80 --poles 80 --max-derivs 1 \
   --num-threads 8 --precision 665 \
   -o output
```

Output `output/blockValues-...-order80.m` is a Mathematica-readable file:

```
{ metadata -> {dim->"3", delta12->"0", delta34->"0", Delta->"1.5",
               coordMode->"zzbar", coord1->"0.5", coord2->"0.5", order->80,
               r -> 0.171572..., eta -> 1.000000...},
  blockValue[0] -> 0.0733320850...,
  ...
  blockValue[4] -> ... }
```

### Coordinate pair (give exactly one)

* `--rho <a> --rhobar <b>`   — radial coordinates directly
* `--r <r> --eta <eta>`      — `r = sqrt(rho*rhobar)`, `eta = cos(theta)`
* `--z <z> --zbar <zbar>`    — cross-ratios; converted via `rho(z)=z/(1+sqrt(1-z))^2`

The symmetric point is `--z 0.5 --zbar 0.5` (`rho=rhobar=3-2sqrt2`, `eta=1`).
Inputs are exact base-10 (like all other parameters).

### Flags

* `--delta <Delta>` — **required**; the exchanged dimension. Output is a number.
* `--order <N>` — radial truncation depth = number of kept Delta-poles.
* `--spin-ranges` — which spins L to evaluate (one value emitted per L).
* `--max-derivs`, `--poles` — **ignored** in `--eval-rho` mode (kept for CLI
  compatibility; all poles are always kept, with count set by `--order`).

### Scope / notes

* First cut handles **real** `r` and **real** `eta`, which covers real `z,zbar`
  (`eta>=1`) and complex-conjugate `z,zbar` (`eta in [-1,1]`).  General complex
  `rho != conj(rhobar)` is not yet supported.
* Avoid choosing `Delta` exactly on a kept pole (e.g. the unitarity bound
  `Delta = L+d-2` in even d) — the block genuinely diverges there; the code
  reports `Division by zero`.  Physical evaluations use generic `Delta`.

## Build

See [`doc/rho-fork/BUILD.md`](doc/rho-fork/BUILD.md) for the full from-source recipe (no root
required).  Dependencies
(gmp, mpfr, boost, eigen, cmake, GNU m4, Trilinos/Sacado) are built into a local
prefix; configure with `./waf configure --boost-dir=$P --gmp-dir=$P
--eigen-incdir=$P/include/eigen3 --trilinos-dir=$P` then `./waf build`.
