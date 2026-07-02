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
bit-for-bit to the legacy behavior.  See [`doc/rho-fork/DESIGN.md`](doc/rho-fork/DESIGN.md)
and the verification in [`doc/rho-fork/verify/VERIFICATION.md`](doc/rho-fork/verify/VERIFICATION.md).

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

## Summing over many operators

The expensive residue recursion is **independent of the exchanged `Delta`** — it
depends only on the point `(rho, rhobar)`, `(Delta_12, Delta_34, dim)` and
`--order`.  So the block at a fixed point is a fixed rational function of `Delta`,

```
G_{Delta,L}(rho, rhobar) = r^Delta * ( A_L + sum_i ( c1_i/(Delta - p_i) + c2_i/(Delta - p_i)^2 ) )
```

with `Delta`-independent pole locations `p_i` (the unitarity/null-state poles;
`c2_i != 0` only in even `d`).  Two modes exploit this so an OPE/spectrum sum
`sum_a c_a^2 G_{Delta_a, L_a}` is cheap — build the recursion **once**, then each
operator costs only `O(#poles)`.

### `--delta-list "d1,d2,..."` — many `Delta`, one recursion build

```
build/scalar_blocks --eval-rho --dim 3 --delta-12 0 --delta-34 0 \
   --delta-list "1.5,2.7,3.7" --spin-ranges 0-2 --z 0.5 --zbar 0.5 \
   --order 80 --poles 80 --max-derivs 1 --num-threads 8 --precision 665 -o output
```

Output `output/blockValues-...-deltalist-...-order80.m`, keyed by
`blockValue["<delta>", <L>]`:

```
{ metadata -> {dim->"3", ..., r->..., eta->...},
  blockValue["1.5", 0] -> ..., blockValue["1.5", 2] -> ...,
  blockValue["2.7", 0] -> ..., ... }
```

Each value is identical (to full precision) to the corresponding single `--delta`
run; you just pay for the recursion once instead of per `Delta`.

### `--eval-rho-symbolic` — the analytic-in-`Delta` form

Emits `A_L` and the pole list per spin (no `Delta` substituted), so a downstream
consumer can evaluate/sum at any `Delta` itself:

```
build/scalar_blocks --eval-rho-symbolic --dim 4 --delta-12 0 --delta-34 0 \
   --spin-ranges 0-2 --z 0.3 --zbar 0.2 \
   --order 80 --poles 80 --max-derivs 1 --num-threads 8 --precision 665 -o output
```

Output `output/blockValues-...-symbolic-...-order80.m`:

```
(* G[Delta,L] = r^Delta * ( blockConst[L]
     + Sum over {p,c1,c2} in blockPoles[L] of c1/(Delta-p) + c2/(Delta-p)^2 ) *)
{ metadata -> {..., r->..., eta->...},
  blockConst[0] -> <A_0>,
  blockPoles[0] -> { {<p>, <c1>, <c2>}, ... },
  blockConst[2] -> ..., blockPoles[2] -> ... }
```

`c2 = 0` for single poles (always in generic `d`); even `d` carries genuine
double poles.  Reconstructing `G(Delta)` from this reproduces the numeric
`--eval-rho` (and the exact d=2/d=4 closed forms) to the precision floor.

Exactly one of `--delta`, `--delta-list`, `--eval-rho-symbolic` may be given.

### Scope / notes

* First cut handles **real** `r` and **real** `eta`, which covers real `z,zbar`
  (`eta>=1`) and complex-conjugate `z,zbar` (`eta in [-1,1]`).  General complex
  `rho != conj(rhobar)` is not yet supported.
* Avoid choosing `Delta` exactly on a kept pole (e.g. the unitarity bound
  `Delta = L+d-2` in even d) — the block genuinely diverges there; the code
  reports `Division by zero`.  Physical evaluations use generic `Delta`.

## Install & build

See [`doc/rho-fork/INSTALL.md`](doc/rho-fork/INSTALL.md) for cross-platform
installation (macOS via Homebrew, Linux via apt, or Linux without root).
Required: a C++17 compiler, Boost, GMP, Eigen, Trilinos/Sacado, and Python 3 (for
the bundled `waf`); MPFR is not required.  The full no-root from-source recipe
(build every dependency into a local prefix) is in
[`doc/rho-fork/BUILD.md`](doc/rho-fork/BUILD.md).  In short:
`python3 ./waf configure [--boost-dir/--gmp-dir/--eigen-incdir/--trilinos-dir ...]`
then `python3 ./waf build`.
