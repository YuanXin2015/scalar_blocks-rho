# DESIGN: a (rho, rhobar) evaluation fork of `scalar_blocks`

Status: design (implementer-ready). Author: synthesis of expert findings A/B/D + first-hand
re-read of the C++ chain and the Mathematica reference `tests/CBFromRecursion-4-24-14.m`.
All `file:line` citations are under
`/home/user/eval-boot/scalar-blocks-mod/scalar_blocks/`.

---

## 0. Goal and scope

Upstream `scalar_blocks` produces, for each spin `L`, a table of **z,zbar derivatives of the
block at the crossing-symmetric point** `z = zbar = 1/2`, packaged as polynomials `P(x)` with a
factored-out pole denominator `Q(Delta)` and prefactor `r0^Delta`
(`doc/conventions.tex:47-59`).

This fork instead **evaluates the conformal block at a user-specified point** given as
`(rho, rhobar)` (equivalently `(r, eta)` or `(z, zbar)`), returning a number
`G_{Delta,L}(rho, rhobar)` for a user-specified exchanged dimension `Delta`. It must:

1. be **exact to arbitrary precision** as the recursion order `N = --order` increases (error
   decays geometrically as `~ r^{N+1}`), at any fixed point with `sqrt(|rho*rhobar|) < 1`;
2. **keep all poles** (no pole truncation, no pole-shifting): `kept_pole_order == order`;
3. be **verifiable** against the old code to full working precision on the diagonal, and against
   independent closed forms off the diagonal.

The design is driven by one structural fact (Section 1.4): the existing recursion already
computes exactly the object we need; the only thing the old code does that we must *undo* is
(i) converting the r-series into r-derivatives-at-`r0` folded with `r^Delta`, and (ii) restricting
to `eta = 1`. We never touch the residue recursion math (alpha/beta/gamma), which is
eta-independent.

---

## 1. Precise math

### 1.1 Block normalization (authoritative)

`scalar_blocks` computes `G^{D12,D34}_{Delta,J}(z, zbar)` with `Dij = Delta_i - Delta_j`,
normalized on the diagonal (`doc/conventions.tex:38-45`):

```
G_{Delta,J}(z, z) ~ r^Delta ~ 4^{-Delta} z^Delta      (z << 1),
r = z / (1 + sqrt(1-z))^2.
```

This is the **`r^Delta`** convention (leading diagonal coefficient is exactly `1`, with **no**
`N_{d,L}`, no `Geg_L(1)`, no `4^Delta`). Relative to a Dolan-Osborn block normalized
`g_DO(z,z) ~ z^Delta`, the code's block is `G = 4^{-Delta} g_DO` at leading order. The factor
`4^{-Delta}` appears literally in the d=2 reference (`tests/even_d_derivatives.m:74`).

`nu = (d-2)/2` (`doc/conventions.tex:106`) sets the Gegenbauer order, the recursion coefficients,
and the pole positions. `d - 2 = 2 nu`.

### 1.2 Radial expansion and the maps

Write the block as a stripped function `h` times the prefactor:

```
G_{Delta,L}(r, eta) = r^Delta * h_{Delta,L}(r, eta),
h_{Delta,L}(r, eta) = sum_{m=0}^inf  h^L_m(Delta, eta) * r^m.
```

The leading coefficient is the (code-normalized) Gegenbauer factor

```
h^L_0(Delta, eta) = G_L(eta) := GegenbauerC[L, nu, eta] * L! / Pochhammer[2 nu, L],
G_L(1) = 1.
```

This is read directly off the Mathematica reference `hInfinity`
(`tests/CBFromRecursion-4-24-14.m:109-122`): `hL = h0 * GegenbauerC[L,nu,eta] * L!/Pochhammer[2nu,L]`.

**Inhomogeneous (Delta -> infinity) term, full eta dependence**
(`tests/CBFromRecursion-4-24-14.m:111`):

```
h_inf^L(r, eta) = (1 - r^2)^(-nu)
               * (1 + r^2 - 2 r eta)^( (D12 - D34 - 1)/2 )
               * (1 + r^2 + 2 r eta)^( (D34 - D12 - 1)/2 )
               * G_L(eta).
```

Sanity check vs the code's diagonal-only `compute_h_infinity`
(`src/compute_blocks/compute_h_infinity.cxx:11-12`): set `eta = 1`, use `(1 +- r)^2` and
`(1 - r^2)^{-nu} = (1-r)^{-nu}(1+r)^{-nu}`, and `G_L(1) = 1`:

```
h_inf^L(r, 1) = (1-r)^(-1 + D12 - D34 - nu) * (1+r)^(-1 - D12 + D34 - nu),
```

which is *exactly* `pow(1-r, -1+D12-D34-nu) * pow(1+r, -1-D12+D34-nu)` from
`compute_h_infinity.cxx:11-12`. The current code is spin-independent **only because `eta = 1`
makes `G_L(1) = 1` for every `L`.** For general `eta` the inhomogeneous term is spin-dependent.

**Coordinate maps** (numerically verified; `doc/conventions.tex:42-45`, `tests/rc_to_zzb.m:24-52`):

```
rho(z)  = z / (1 + sqrt(1-z))^2          (the |rho| < 1 root),
z(rho)  = 4 rho / (1 + rho)^2            (inverse),
r       = sqrt(rho * rhobar),
eta     = (rho + rhobar) / (2 sqrt(rho * rhobar)).
```

Equivalently `rho = r e^{i theta}`, `rhobar = r e^{-i theta}`, `eta = cos theta`. The diagonal
`z = zbar` is `rho = rhobar = r` real and `eta = 1`. For real distinct `z, zbar` both `rho, rhobar`
are real and `eta >= 1` (AM-GM). For a complex-conjugate pair `zbar = conj(z)`, `r` is real and
`eta = cos theta in [-1, 1]`. In both physical cases **`eta` is real**, so all Gegenbauers
`C_L^nu(eta)` are real numbers.

**Crossing point:** `z = zbar = 1/2  =>  eta = 1, rho = rhobar = r0 = 3 - 2 sqrt(2) ~ 0.171572875`.
Hard-coded as `r_crossing(3 - 2*sqrt(Bigfloat(2)))` in `compute_blocks.cxx:47` and `main.cxx:112`.

**Convergence:** the radial series converges for `|rho| < 1` and `|rhobar| < 1`, i.e. the whole
`z`-plane minus the cut `[1, +inf)`. Truncating at `m <= N` gives error `O(r^{N+1})` which decays
geometrically in `N`. This is the sense in which the method is "exact to arbitrary precision as
the order increases".

### 1.3 What "evaluate at (rho, rhobar)" computes

Given user inputs `(Delta, L, D12, D34, dim, rho, rhobar, N = --order, P = --precision)`:

```
r   = sqrt(rho * rhobar)
eta = (rho + rhobar) / (2 r)
G_{Delta,L}(rho, rhobar) = r^Delta * sum_{m=0}^{N}  h^L_m(Delta, eta) * r^m.     (EVAL)
```

The single new ingredient relative to the existing code is the coefficient extractor
`h^L_m(Delta, eta)` (the m-th r-power coefficient of the stripped block at fixed spin `L` and
fixed numerical `Delta`, with **all poles kept**). Section 1.4 shows this is *already computed* by
the existing recursion, up to restoring the `eta` dependence.

### 1.4 Diagonal vs off-diagonal: recommended approach (RESOLVED)

There is a single, uniform, exact method; the diagonal is just its `eta = 1` special case.

**RECOMMENDED (approach A): full radial series evaluated at the numerical `eta`.**
The residue coefficients alpha/beta/gamma are **eta-independent** (verified:
`append_residues.cxx:8-37`, MMA `CBFromRecursion-4-24-14.m:137-144` -- no `eta` anywhere). All
`eta` dependence enters through the inhomogeneous term `h_inf^L(r, eta)` and through the
Gegenbauer factor `G_L(eta)` that each spin's block (and each spin-shifted sub-block referenced by
the recursion) carries. Therefore, **at a fixed numerical `eta` the entire recursion stays
scalar**, exactly like the present diagonal code, with one change: `h_inf` becomes
**spin-dependent**, `h_inf -> h_inf^L`, because `G_L(eta) != 1` off the diagonal.

This is exact (only error is radial truncation `O(r^{N+1})`), works at any fixed point with
`sqrt(|rho rhobar|) < 1`, and **reuses the entire alpha/beta/gamma recursion and the existing
coefficient extractors `h_dot` / `h_value` verbatim** (Section 3).

**Key reuse fact.** The existing function

```
Bigfloat h_dot(h_infinity, residues, nu, recursion_level, rL, rDelta, rShift)   // h_dot.cxx
```

with `rShift = 0`, `rL = L`, `rDelta = Delta`, `recursion_level = m` returns **exactly**
`h^L_m(Delta, eta=1)`:

```
h_dot(.., m, L, Delta, 0)
  = h_infinity[m]
    + sum_n alpha[L][m][n] / (Delta - (1 - L - (n+1)))
    + sum_k beta [L][m][k] / (Delta - (1 + nu - (k+1)))
    + sum_n gamma[L][m][n] / (Delta - (L + 2 nu + 1 - (n+1))).
```

The pole locations match `fill_result.cxx:25,41,57` one-for-one, and the sum runs over **all**
residue entries (no truncation) -- i.e. it already realises "keep all poles". The even-`d`
analogue `h_value` (`process_single_spin/h_value.cxx:4-45`) does the same and additionally sums the
**double**-pole family `alpha2` (`1/(Delta - .)^2`). Both already exist and already keep all poles.

For general `eta`, the only modification is to make `h_infinity` **per-spin** and feed
`h_infinity[rL]` into `h_dot`/`h_value` (Section 3.3). At `eta = 1` the per-spin array collapses to
the present spin-independent one, so the diagonal path is bit-for-bit the old behavior.

**FALLBACK (approach B): Casimir from the diagonal.** Run the existing diagonal r-series at fixed
`Delta`, get the diagonal a-derivatives, then use the quadratic-Casimir transverse recursion
`compute_ab_derivs` (`write_spins/compute_ab_derivs.cxx`, eigenvalue
`lambda = Delta(Delta-d) + L(L+d-2)`, `write_spins.cxx:76-77`) to build the Taylor expansion in
`b = (z - zbar)^2` around the diagonal, then resum at the target `(z, zbar)`. This **reuses even
more existing code** but is only **locally convergent** (radius set by the nearest singularity,
e.g. the lightcone `z -> 1`); it is **not** exact at a far off-diagonal point. Use B only as a
cross-check (Section 5) or for points near the diagonal; do not ship it as the primary path.

**Verdict:** implement **A**. It is exact to arbitrary precision at any fixed point, it is the
literal statement "put back the `eta` dependence the code discards by hard-coding `eta = 1`", and
it reuses the verified recursion. The diagonal `rho = rhobar` is the exact-verifiable special case
(`eta = 1`, `G_L(1) = 1`), and on the diagonal it requires *zero* new recursion math -- just call
`h_dot`/`h_value` with `rShift = 0`.

---

## 2. Data-flow map of the existing code and the fork insertion point

### 2.1 Top-level call chain (with file:line)

```
main.cxx:135                      write_zzb(...)
  write_zzb.cxx:41-43               compute_blocks(derivs, L_max, nu, D12, D34, n_max, order, ...)
                                      |-- compute_h_infinity.cxx               -> h_infinity[m]      (eta=1, spin-indep)
                                      |-- Residues.cxx (append_residues*)      -> residues.{alpha,beta,gamma,alpha2}[L][m][o]
                                      |-- compute_blocks.cxx:58-65             -> derivs_around_rho(n,m) = d_r^n r^m |_{r0}
                                      |-- compute_blocks.cxx:67 (dot)          -> partial_polynomial[n] = d_r^n h_inf |_{r0}
                                      |-- r_delta_matrices.cxx                 -> r_delta (folds in r^Delta derivatives)
                                      `-- fill_result.cxx / fill_result_even_dim.cxx + restore_r_delta.cxx
                                                                               -> result[L][m] : Delta_Fraction
  write_zzb.cxx:63-67               shift_blocks(blocks, nu, kept_pole_order, user_poles, need_to_shift_poles,...)
                                      shift_blocks.cxx: shift_fraction (x = Delta-(L+2nu)) , shift_poles (pole-shift),
                                      together_with_factors -> Single_Spin{ numerator(=P), denominators(=Q roots) }
  write_zzb.cxx:75-81               write_spins(...)  (per thread, per spin)
    write_spins.cxx:62-74             a_derivs[n] = sum_r shifted.numerator[r] * a_deriv_coefficients(n)[r]
    write_spins.cxx:79-81             compute_ab_derivs(...)   (n=0 diagonal seed; n>0 Casimir recursion)
    write_spins.cxx:84-86             compute_zzb_derivs(...)  (a,b -> z,zbar)
    write_spins.cxx:88-120            print zzbDeriv[m,n] -> P(x)
```

Meaning of `result[L][m]` (Finding B, confirmed): `result[L][m].value(Delta) = (1/r0^Delta) *
d^m/dr^m [ r^Delta h_{Delta,L}(r) ] |_{r=r0}`. The **raw r-series coefficient** `h^L_m(Delta)` is
the *pre*-`derivs_around_rho` data; `derivs_around_rho` (in `fill_result`) and `r_delta_matrices`
(in `restore_r_delta`) are the only steps that turn `{r-power coeffs}` into
`{r-derivatives-at-r0 with r^Delta folded in}`.

`Delta_Fraction` (`Delta_Fraction.hxx:10-15`): `polynomial(Delta) + sum residues[i].second[0]/(Delta
- p_i) + sum double_residues[j] (c2/(Delta-q)^2 + c1/(Delta-q))`; all numerators are constants.

### 2.2 EXACT insertion point for the fork

**Branch off after `Residues(...)` and BEFORE `derivs_around_rho` / `fill_result`**, i.e. inside (a
new sibling of) `compute_blocks`, replacing everything from `compute_blocks.cxx:58` onward. The
fork **does not** call `derivs_around_rho`, `r_delta_matrices`, `fill_result*`, `restore_r_delta`,
`shift_blocks`, `compute_ab_derivs`, or `compute_zzb_derivs`. Concretely, the fork reuses:

* `compute_h_infinity` -> generalized to `compute_h_infinity_full` (per-spin, eta-aware) -- Section 3.3;
* `Residues` constructor + `append_residues` + `h_dot` (generic d) / `append_residues_even_dim` +
  `process_single_spin` + `h_value` (even d) -- **modified only to index `h_infinity` by spin**;
* nothing downstream of `Residues`.

Pictorially, the new path is:

```
eval_blocks_rho(...)                                   [NEW, sibling of write_zzb/compute_blocks]
  r   = sqrt(rho*rhobar);  eta = (rho+rhobar)/(2 r)
  h_inf_perspin = compute_h_infinity_full(nu, D12, D34, L_max+order, eta, order)   [NEW]
  residues      = Residues(h_inf_perspin, L_max+order, order, nu, D12, D34, ...)   [reuse, spin-indexed h_inf]
  for each requested L, the user Delta:
     G = 0
     for m in 0..order:
        h_Lm = (even_d ? h_value : h_dot)(h_inf_perspin[L], residues, nu, m, L, Delta, 0)   [reuse]
        G   += h_Lm * pow(r, m)
     G *= pow(r, Delta)
     emit G
```

---

## 3. Implementation plan (concrete C++)

### 3.1 New CLI flags (`src/scalar_blocks/main.cxx`)

Add an evaluation mode. Recommended surface:

```
--eval-rho                 bool switch: enable point-evaluation mode (default off => legacy zzb output)
--rho        <string>      rho   (base-10 exact, like other params; may be "a+bi"? keep REAL first cut)
--rhobar     <string>      rhobar
# OR, mutually exclusive convenience inputs:
--r          <string>      radial r        (with --eta)
--eta        <string>      angular eta     (with --r)
--z          <string>      z               (with --zbar; converted via rho(z))
--zbar       <string>      zbar
--delta      <string>      exchanged dimension Delta (REQUIRED in eval mode)  -> output is a NUMBER
```

Rules:
* Exactly one of {`--rho`+`--rhobar`}, {`--r`+`--eta`}, {`--z`+`--zbar`} must be given in eval mode.
  Convert all to `(r, eta)` immediately using Section 1.2.
* In eval mode `--delta` is **required** (see Section 3.5 for the rationale and the alternative).
* In eval mode, **force `kept_pole_order = order`** and ignore/forbid pole-shifting (Section 4). If
  the user passes `--poles` != `--order`, error out (or warn and override) -- the fork's contract
  is "keep all poles".
* `--max-derivs (n_max)` is **not used** in eval mode for approach A (no derivative table). Keep it
  optional; if provided, it is only consumed by the approach-B cross-check tool.
* `--spin-ranges` still selects which `L` to evaluate (output one number per `L`).
* Reuse `--precision`, `--num-threads`, `--dim`, `--delta-12`, `--delta-34`, `-o` unchanged.

Output: write one file per spin (mirroring `write_spins` naming) containing a single assignment,
e.g.

```
blockValue-d3-delta12-0-delta34-0-L2-Delta-1.5-rho-0.1-rhobar-0.05-order60.m
  -> { G[Delta,L] -> <Bigfloat in full precision> }
```

### 3.2 New source files / functions

```
src/scalar_blocks/eval_rho/eval_rho.cxx          [NEW]  top-level driver (sibling of write_zzb.cxx)
src/scalar_blocks/eval_rho/eval_blocks_rho.cxx   [NEW]  the EVAL loop of Section 2.2 (sibling of compute_blocks)
src/scalar_blocks/eval_rho/rho_to_r_eta.{hxx,cxx}[NEW]  (rho,rhobar)/(z,zbar)/(r,eta) conversions
src/compute_blocks/compute_h_infinity_full.cxx   [NEW]  per-spin, eta-aware inhomogeneous term (Section 3.3)
```

Reused unchanged (or with the minimal spin-indexing edit of 3.3):
`Residues` (`Residues.cxx`), `append_residues` (`append_residues.cxx`), `h_dot` (`h_dot.cxx`),
`append_residues_even_dim`, `process_single_spin`, `h_value`/`h_derivative`/`h_regularized`,
`Nu`, `Bigfloat`, `dot`, `Pochhammer`, `factorial`, `binomial_coefficient`.

### 3.3 The one recursion change: make `h_infinity` per-spin

Generic-d path:

* **`compute_h_infinity_full(nu, D12, D34, L_max_recursion, eta, order)`** returns
  `std::vector<std::vector<Bigfloat>>` indexed `[L][m]`, `L = 0..L_max_recursion`, `m = 0..order`,
  where `h_inf^L[m]` is the coefficient of `r^m` in
  `(1 - r^2)^{-nu} (1 + r^2 - 2 r eta)^{(D12-D34-1)/2} (1 + r^2 + 2 r eta)^{(D34-D12-1)/2} * G_L(eta)`.
  Implementation mirrors `compute_h_infinity.cxx` (Taylor in `r` via `Sacado::Tay::Taylor`),
  multiplied by the scalar `G_L(eta) = GegenbauerC[L, nu, eta] * L! / Pochhammer[2 nu, L]`.
  Compute `GegenbauerC[L, nu, eta]` either from the Gegenbauer 3-term recurrence
  `C_0 = 1`, `C_1 = 2 nu eta`, `(m+1) C_{m+1} = 2(m+nu) eta C_m - (m + 2 nu - 1) C_{m-1}`, or the
  hypergeometric/Pochhammer sum. (At `eta = 1`, `G_L(1) = 1` to working precision -- assert this in
  a debug build.)

* **`h_dot`** (`h_dot.cxx:26`) and **`append_residues`** (`append_residues.cxx`) currently receive
  `const std::vector<Bigfloat> &h_infinity` and use `h_infinity.at(level)`. Change the type to
  `const std::vector<std::vector<Bigfloat>> &h_infinity` and the access in `h_dot` to
  `h_infinity.at(rL).at(recursion_level - rShift)` (it already has `rL` in scope). `append_residues`
  forwards `h_infinity` to `h_dot` unchanged. The `Residues` constructor
  (`Residues.cxx:23-31`) takes `std::vector<Bigfloat> &h_infinity`; change to the per-spin type.
  Even-d: identical change for `append_residues_even_dim` and `h_value`/`h_derivative`/`h_regularized`.

* **Backward compatibility for the legacy zzb path.** Two options:
  - (preferred) Refactor `compute_h_infinity` to return the per-spin type by broadcasting the single
    eta=1 vector to all `L` (cheap: `L_max_recursion+1` copies of `order+1` Bigfloats), and update
    `compute_blocks.cxx:51-52,67` to index `h_infinity[0]` where it currently uses the flat vector
    in `dot(derivs_around_rho, h_infinity)` (legacy uses spin-0's copy since at eta=1 all spins are
    equal). This keeps a single recursion code path.
  - (lower-risk) Keep the old flat `h_dot`/`append_residues` and add `h_dot_full`/
    `append_residues_full` overloads taking the per-spin type, selected by the new eval path only.
    More duplicated code but zero risk to the legacy output.

  Recommend the refactor (single code path) because it is small and the eval and legacy paths then
  share one verified recursion; gate behind the verification in Section 5 before deleting the old
  signature.

### 3.4 The evaluation loop (`eval_blocks_rho.cxx`)

```cpp
// inputs: nu (Nu), D12, D34, eta, r, Delta (Bigfloat), L_set, order, num_threads
const int64_t L_max = max(L_set);
const int64_t L_max_recursion = L_max + order;
auto h_inf = compute_h_infinity_full(nu.to_Bigfloat(), D12, D34, L_max_recursion, eta, order);
Residues residues(h_inf, L_max_recursion, order, nu, D12, D34, num_threads, "eval.", timers);

for (int64_t L : L_set) {
    Bigfloat G = 0;
    Bigfloat rpow = 1;                       // r^m
    for (int64_t m = 0; m <= order; ++m) {
        Bigfloat h_Lm = nu.is_even_dim()
            ? h_value(h_inf[L], residues, nu_int, m, L, Delta, /*rShift=*/0)
            : h_dot  (h_inf[L], residues, nu_bf, m, L, Delta, /*rShift=*/0);
        G += h_Lm * rpow;
        rpow *= r;
    }
    G *= pow(r, Delta);                       // Bigfloat pow; Delta real
    emit(L, G);
}
```

Notes:
* `pow(r, Delta)` with real `Delta`: use `exp(Delta * log(r))` in `Bigfloat`. `r > 0` for the
  physical real/conjugate-pair cases. (For complex `rho` not equal to `conj(rhobar)`, `r` is
  complex and a complex Bigfloat path is needed -- out of scope for the first cut; restrict to real
  `r` and real `eta`, which covers real `z,zbar` and complex-conjugate `z,zbar`.)
* `h_value` requires the integer `nu`; obtain via `Nu::visit` exactly as `compute_blocks.cxx:84-100`.
* Even-d at a `Delta` that sits *on* a double pole is singular (physical blocks are evaluated at
  generic `Delta`); guard with `is_protected`-style epsilon check and error if `Delta` hits a kept
  pole. For generic physical `Delta` this never triggers.

### 3.5 Delta handling: pass a numeric `--delta` (RECOMMENDED), output a NUMBER

**Recommendation: require `--delta` so the output is a pure number `G_{Delta,L}(rho, rhobar)`,
keeping all poles.** Justification:

* The user's stated goal is to *evaluate the block at a specified point*; the physical object is a
  number `g_{Delta,L}(rho, rhobar)`. A numeric `Delta` makes every `h^L_m(Delta, eta)` a Bigfloat
  via the existing `h_dot`/`h_value` reconstruction with **all poles present**, so the result is
  exact (up to `O(r^{N+1})`).
* Keeping the output symbolic in `Delta` (a `Delta_Fraction` per `(L, m)` and then a rational
  function of `Delta` at fixed `(r, eta)`) is possible (Finding B's "raw r-coefficient
  `Delta_Fraction`" recipe), but it is only useful if a downstream consumer wants the `Delta`
  dependence; it complicates verification and is not what "evaluate at a point" means.
* Numeric `Delta` also sidesteps the whole `shift_blocks`/`x = Delta-(L+2nu)`/`P,Q` packaging,
  whose entire purpose is to defer the `Delta` substitution. We do the substitution up front.

Provide the symbolic-in-`Delta` output only as an optional secondary mode (`--eval-rho-symbolic`)
that emits, per `(L, m)`, the raw-coefficient `Delta_Fraction` (polynomial `= h_inf^L[m]`, one
`residues` entry per simple pole with numerator `residues.<family>[L][m][o]` at the pole locations
of `fill_result.cxx:25,41,57`, plus `double_residues` from `alpha2` for even d) -- i.e. Finding B's
bypass -- together with the scalar `r` so the consumer forms `r^Delta sum_m a_m(Delta) r^m`. Not
required for the primary deliverable.

---

## 4. Disabling pole truncation cleanly

Three independent facts make this trivial in the fork:

1. **Pole truncation/shifting lives entirely in `shift_blocks`**, downstream of `compute_blocks`
   (`write_zzb.cxx:63-67`, `shift_blocks.cxx`). The recursion and the coefficient extractors
   `h_dot`/`h_value` already sum over **all** residues with no truncation
   (`h_dot.cxx:26-30`, `h_value.cxx:38-44`). The fork **never calls `shift_blocks`**, so there is
   nothing to disable -- pole truncation is structurally absent.

2. Even in the legacy path, pole-shifting is governed by
   `need_to_shift_poles = (!user_poles.empty() || kept_pole_order != order)`
   (`write_zzb.cxx:63-64`). Setting `kept_pole_order == order` with no `user_poles` already disables
   it (`Behavior.md:14-18`). The fork sets `kept_pole_order = order` defensively and asserts no
   `user_poles`.

3. The unitarity-pole protection (`is_protected`, `shift_blocks.cxx:17-23`) is also confined to
   `shift_blocks`; since we bypass it, protected and unprotected poles are treated identically (all
   kept), which is exactly "leave as many poles as it is".

Implementation: in `main.cxx`, when `--eval-rho` is set, hard-set
`kept_pole_order = order` and `user_poles = {}` before dispatch, and route to `eval_rho(...)`
instead of `write_zzb(...)`. No code in the eval path references `kept_pole_order`.

---

## 5. Verification plan (exact identities + concrete numeric cases)

All Bigfloat comparisons at `--precision 665` (matching `create_test_tables.sh`); "full precision"
means agreement to within a few ulp of the working precision (`~1e-190` relative for 665 bits),
limited only by the *shared* truncation order `N` (which is identical in both codes).

### 5.1 EXACT diagonal check vs the old code (must match to full precision)

Claim: with `rho = rhobar = r0 = 3 - 2 sqrt(2)` (so `r = r0`, `eta = 1`), the new value equals the
old code's block value at `z = zbar = 1/2`:

```
G_new(rho=rhobar=r0; Delta, L)  ==  G_old(1/2, 1/2; Delta, L)
                                  =  (3 - 2 sqrt(2))^Delta / Q_{N,L}(Delta) * P_{0,0}(Delta-(L+d-2)),
```

where the RHS is reconstructed from the **old** `zzbDeriv[0,0]` entry `P_{0,0}(x)` and the pole
product `Q`, exactly as `tests/even_d_derivatives.m:118-145` does:
`cbPoleProductWithR[Delta] = (3-2sqrt2)^Delta / cbPoleProduct[order,dim,L]`, `x -> Delta-(L+d-2)`.

Why it is exact (not just close): both sides are the **same** truncated r-series
`sum_{m=0}^N h^L_m(Delta) r0^m` times `r0^Delta`. The old code only repackages that series into
r-derivatives-at-`r0` folded with `r^Delta`; the `0,0` z-derivative is the function value, which
only needs `sum_m h^L_m(Delta) r0^m`. The new code computes precisely this sum. So the two agree to
working precision, with no truncation discrepancy.

**Procedure:** run old code with **`--poles N --order N`** (no shifting) and `--output-poles` to get
both `P_{0,0}` and the `shiftedPoles` (= roots of `Q`). Reconstruct the RHS in Mathematica/Python.
Compare to `G_new`.

Concrete cases (generic and even d):
| case | dim | L | D12 | D34 | Delta | rho=rhobar | order | poles | prec |
|---|---|---|---|---|---|---|---|---|---|
| 5.1a | 3       | 0 | 0      | 0      | 1.5      | 3-2sqrt2 | 60 | 60 | 665 |
| 5.1b | 3       | 2 | 0.8791 | 1.5791 | 3.124151 | 3-2sqrt2 | 60 | 60 | 665 |
| 5.1c | 4 (even)| 1 | 0.8791 | 1.5791 | 4.124151 | 3-2sqrt2 | 60 | 60 | 665 |
| 5.1d | 2 (even)| 0 | 0.8791 | 1.5791 | 3.124151 | 3-2sqrt2 | 60 | 60 | 665 |

(D12/D34/Delta values 5.1b-d mirror `tests/even_d_derivatives.m:104-109`,
`DeltaTest = 3.124151`, `DeltaTest + L`.)

### 5.2 Independent closed-form checks (off the crossing point, on the diagonal first)

**d = 2** (`tests/even_d_derivatives.m:71-83`):

```
G^{2d}_{Delta,L}(z, zbar) = (4^{-Delta}/2) [ k_{Delta+L}(z) k_{Delta-L}(zbar)
                                           + k_{Delta+L}(zbar) k_{Delta-L}(z) ],
k_beta(x) = x^{beta/2} * 2F1( (beta - D12)/2, (beta + D34)/2; beta; x ).
```

Test: pick `z, zbar`, map to `rho = z/(1+sqrt(1-z))^2`, `rhobar = zbar/(1+sqrt(1-zbar))^2`, compute
`G_new(rho, rhobar)` and compare to the closed form evaluated at `(z, zbar)`. Off-diagonal allowed
(this exercises `eta != 1`).
Concrete: `dim 2, L 2, D12 0.5, D34 0.3, Delta 2.7, z 0.3, zbar 0.2` (=> rho ~ 0.0851, rhobar ~ 0.0557,
r ~ 0.0688, eta ~ 1.0078), `order 60`, `prec 665`. Expect relative agreement
`~ r^{order+1} ~ 0.0688^{61} ~ 1e-72` (well inside precision; raise `order` to push to machine eps).

**d = 4** (Dolan-Osborn dimension-raising from d=2; `tests/even_d_derivatives.m:29-98`):

```
Dz[f, x]      = x^2 (1-x) f'' - (a+b+1) x^2 f' - a b x f,   a = -D12/2, b = D34/2,
operatorEzzb  = (z zbar)/(z - zbar) ( Dz[f, z] - Dz[f, zbar] ),
G^{4}_{Delta,L} = ( (dold-1) / (2 (Deltaold-1) Lold (Lold+dold-2)) ) * operatorEzzb[ G^{2}_{Deltaold,Lold} ],
   with dold = 2, Lold = L+1, Deltaold = Delta-1.
```

Equivalently use the standard closed 4d form (in the code's `4^{-Delta}` normalization):

```
G^{4}_{Delta,L}(z,zbar) = 4^{-Delta} * (z zbar)/(z - zbar)
                          * [ k_{Delta+L}(z) k_{Delta-L-2}(zbar) - k_{Delta+L}(zbar) k_{Delta-L-2}(z) ] / 2,
```
with the same `k_beta` as above (verify the overall constant against the operator form on one
diagonal point before trusting it).
Concrete: `dim 4, L 1, D12 0.5, D34 0.3, Delta 3.7, z 0.3, zbar 0.2`, `order 60`, `prec 665`.

### 5.3 Off-diagonal cross-checks (approach A vs B vs independent Casimir)

1. **vs resummation of the old z,zbar derivative table (approach B from the *old* output).**
   Run the old code at `z=zbar=1/2` with `--max-derivs n_max` to get the full `zzbDeriv[m,n]` jet,
   reconstruct each entry at the numeric `Delta` (Section 5.1 inversion), and Taylor-resum:
   `G ~ sum_{m,n} (1/(m! n!)) zzbDeriv[m,n] (z-1/2)^m (zbar-1/2)^n`. Compare to `G_new(rho,rhobar)`.
   **Expectation:** agreement that **improves as `n_max` grows** (B is a local Taylor series; its
   error is the tail of the jet, not `r^{N+1}`), and `G_new` is the exact limit. This both validates
   `G_new` off-diagonal and demonstrates that A is exact where B only converges. Use a near-diagonal
   point (e.g. `z=0.55, zbar=0.45`) so B converges quickly.

2. **vs an independent Casimir/Mathematica computation.** Verify `G_new(rho,rhobar)` satisfies the
   quadratic Casimir PDE `D G = C_{Delta,L} G`, `C = Delta(Delta-d) + L(L+d-2)`
   (`doc/conventions.tex:69-81`, `tests/ZZB_Casimir.m:281-283`), by finite-difference or by an
   independent series solver, at a generic off-diagonal point. Also compare to a direct
   `GegenbauerC`/radial-series evaluation of the block in Mathematica
   (`tests/CBFromRecursion-4-24-14.m` structure, but substituting a *numerical* `eta` instead of the
   `Series[1+deta,...]` jet -- this is literally approach A done in MMA and is the cleanest
   independent oracle).
   Concrete off-diagonal: `dim 3, L 2, D12 0, D34 0, Delta 2.5, rho 0.12, rhobar 0.04`
   (=> r ~ 0.0693, eta ~ 1.1547), `order 80`, `prec 665`. Cross-check at increasing `order` to show
   geometric convergence of `G_new`.

### 5.4 Pass criteria

* 5.1 (diagonal vs old code): relative difference `< 1e-180` (full precision) -- this is the
  headline "reproduces the old code to arbitrary precision" check.
* 5.2 (closed form): relative difference `< r^{order+1}` and, after raising `order`, down to
  precision floor.
* 5.3.1 (vs B): monotone improvement with `n_max`; residual -> 0.
* 5.3.2 (Casimir/MMA): relative difference `< 1e-180` at matched `order`.

---

## 6. Risks / open questions

1. **Per-spin `h_infinity` threading touches the hot recursion path.** The change to
   `h_dot`/`append_residues` (and even-d analogues) is mechanical (index by `rL`), but it is the
   most-called code. Mitigate with the broadcast-compatible refactor (3.3) and gate behind 5.1
   before removing the old flat signature. Memory cost `(L_max+order+1) x (order+1)` Bigfloats is
   negligible.

2. **Gegenbauer evaluation `GegenbauerC[L, nu, eta]`.** Must be implemented in Bigfloat (the code
   has no Gegenbauer routine -- it only ever needed `eta = 1`). Use the stable 3-term recurrence;
   verify `G_L(1) = 1` to working precision as a unit test. For `eta` slightly `> 1` (real
   off-diagonal) and `eta in [-1,1]` (conjugate pair) the recurrence is fine.

3. **Even-d double poles at physical `Delta`.** `h_value` includes `1/(Delta - q)^2`. If a user
   chooses `Delta` exactly on a kept double pole the value diverges; physical evaluations use
   generic `Delta`. Guard and error. The on-pole *finite part* (needed for residue extraction, not
   for evaluation) is available via `h_regularized` if ever required.

4. **Normalization audit (do once, then trust).** The claim `h^L_0 = G_L(eta) = Geg_L(eta)/Geg_L(1)`
   and the eta-independence of alpha/beta/gamma are read from `tests/CBFromRecursion-4-24-14.m:111,
   116, 137-144` and matched to `compute_h_infinity.cxx:11-12` at `eta=1`. Confirm end-to-end via
   5.2 (closed forms are normalization-sensitive). If 5.2 shows a constant offset, the only place it
   can hide is the `G_L(eta)` factor's `Geg_L(1)` normalization or a stray `4^{-Delta}`.

5. **Complex points.** First cut handles real `r` and real `eta` (covers real `z,zbar` and
   complex-conjugate `z,zbar` -- the physically used cases). General complex `rho != conj(rhobar)`
   needs a complex Bigfloat path through `pow(r,Delta)`, `h_inf`, and Gegenbauer; defer.

6. **Convergence near the cut.** Error is `O(r^{N+1})`; for points with `r` close to 1 (near the
   lightcone / OPE radius) one needs large `N`. This is intrinsic to the radial representation, not a
   bug; document the `r`-vs-`N` tradeoff for users.

7. **`--max-derivs` semantics in eval mode.** Approach A ignores `n_max`. Keep the flag accepted (so
   existing scripts don't break) but document that it is a no-op in `--eval-rho` (used only by the
   optional approach-B cross-check tool).

---

## Appendix: minimal correctness ledger (citations)

* Normalization `G(z,z) ~ r^Delta ~ 4^{-Delta} z^Delta`: `doc/conventions.tex:38-45`.
* Master output `D_{m,n} ~ (r0^Delta/Q) P(x)`, `x = Delta-(J+d-2)`, `r0 = 3-2sqrt2`:
  `doc/conventions.tex:47-59`.
* Diagonal-only inhomogeneous term (eta=1): `src/compute_blocks/compute_h_infinity.cxx:11-12`.
* Full eta-dependent inhomogeneous term + `G_L(eta)` factor:
  `tests/CBFromRecursion-4-24-14.m:111,116`.
* alpha/beta/gamma are eta-independent: `append_residues.cxx:8-37`,
  `tests/CBFromRecursion-4-24-14.m:137-144`.
* `derivs_around_rho(n,m) = d_r^n r^m|_{r0}`: `compute_blocks.cxx:58-65`.
* `r_delta_matrices` folds in `r^Delta` derivatives: `r_delta_matrices.cxx:18-34`.
* Coefficient extractor (generic d, all poles, fixed Delta) = `h_dot`: `h_dot.cxx:4-31`.
* Coefficient extractor (even d, + double poles) = `h_value`:
  `append_residues_even_dim/process_single_spin/h_value.cxx:4-45`.
* Pole truncation/shifting confined to `shift_blocks`; disabled by `kept_pole_order==order`:
  `write_zzb.cxx:63-64`, `shift_blocks.cxx`, `Behavior.md:14-18`.
* Closed forms d=2 / d=4 and the master-formula inversion:
  `tests/even_d_derivatives.m:71-98,118-145`.
* Casimir eigenvalue `C = Delta(Delta-d)+L(L+d-2)`: `write_spins.cxx:76-77`,
  `tests/ZZB_Casimir.m:281-283`.
* Coordinate maps `r=sqrt(rho rhobar)`, `eta=(rho+rhobar)/(2 sqrt(rho rhobar))`:
  `tests/rc_to_zzb.m:24-52`, `doc/conventions.tex:42-45`.

### References (as present on disk)
`doc/refs.bib` (verbatim keys): **Kos:2013tga** (arXiv:1307.6856, recursion + pole-shifting),
**Kos:2014bka** (arXiv:1406.4858, recursion / h_inf & residues), **KravchukUnpublished** (even-d),
**ElShowk:2012ht** (arXiv:1203.6064, off-diagonal Casimir recursion). The radial-coordinate /
Zamolodchikov primaries (Hogervorst-Rychkov arXiv:1303.1111; Pappadopulo et al arXiv:1208.6449;
Zamolodchikov 1984/1987) are **not** in `refs.bib`; cite only if importing them deliberately.
</content>
</invoke>
