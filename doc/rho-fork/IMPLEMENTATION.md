# SKILL: Fork `scalar_blocks` to evaluate blocks at a point (rho, rhobar)

How the upstream code is structured and the minimal, verified change set to make
it evaluate `G_{Delta,L}(rho,rhobar)` instead of z,zbar derivatives, keeping all
poles.  (Companion to `design/DESIGN.md`.)

## The one load-bearing fact
The radial recursion already computes what we need.  `compute_blocks` returns,
per spin, the block on the **diagonal** as **r-power-series coefficients**
`h^L_m(Delta)` that are rational in `Delta` with **all** poles kept; the
downstream `derivs_around_rho`/`r_delta_matrices`/`shift_blocks`/`compute_ab_derivs`/
`compute_zzb_derivs` only *repackage* that series into z,zbar derivatives and
*truncate* poles.  Two facts make the fork small:
1. The residue coefficients `alpha/beta/gamma` (`append_residues.cxx:8-37`) are
   **eta-independent**.  All `eta` dependence is in the seed `h_infinity` and in a
   per-spin Gegenbauer factor.
2. The recursion references sub-blocks of **shifted spin** `rL` (= L+n, L, L-n),
   and `h_dot`/`h_value`/`h_regularized` already carry `rL`.  They access the seed
   as `h_infinity.at(level)`.

So: make `h_infinity` **per-spin** (`vector<vector<Bigfloat>>`, indexed `[L][m]`)
and change those three seed accesses to `h_infinity.at(rL).at(level)`.  Feed an
eta-aware seed and you get the off-diagonal block; feed the eta=1 seed broadcast
to all spins and you get the legacy result **bit-for-bit**.

## Seed formula (generic AND even d; from tests/CBFromRecursion-4-24-14.m:111,116)
```
h_inf^L[m] = [r^m] of
  (1-r^2)^{-nu} (1+r^2-2 r eta)^{(D12-D34-1)/2} (1+r^2+2 r eta)^{(D34-D12-1)/2}
  * G_L(eta),
G_L(eta) = GegenbauerC[L,nu,eta] * L!/Pochhammer[2 nu,L]   (G_L(1)=1; = Chebyshev T_L for nu=0).
```
At `eta=1`: `1+r^2-+2r=(1-+r)^2`, `G_L(1)=1`, and this reduces *exactly* to
`compute_h_infinity.cxx:11-12`.  Build it with `Sacado::Tay::Taylor<Bigfloat>`
(each base has constant term 1, so `pow(base, fractional)` is analytic).

## Evaluation
```
r = sqrt(rho*rhobar);  eta = (rho+rhobar)/(2 r);
h_inf = compute_h_infinity_full(nu, D12, D34, L_max+order, eta, order);   // [L][m]
Residues residues(h_inf, L_max+order, order, nu, D12, D34, ...);          // unchanged recursion
G = pow(r,Delta) * sum_{m=0}^{order} (even_d ? h_value : h_dot)(h_inf, residues, nu, m, L, Delta, 0) * r^m;
```
Pass the **full** `h_inf` table (not `h_inf[L]`) — `h_dot` indexes `.at(rL)`
internally; the top-level call has `rL=L`.

## Files
* NEW: `src/Gegenbauer.hxx`, `src/compute_blocks/compute_h_infinity_full.{hxx,cxx}`,
  `src/scalar_blocks/eval_rho/{rho_to_r_eta.hxx,eval_blocks_rho.{hxx,cxx},eval_rho.cxx}`.
* EDIT (per-spin seed, type `vector<Bigfloat>` -> `vector<vector<Bigfloat>>`, and
  the 3 `.at(level)` -> `.at(rL).at(level)`):
  `Residues.hxx`, `Residues.cxx`, `append_residues/{h_dot,append_residues}.cxx`,
  `append_residues_even_dim/{append_residues_even_dim,process_single_spin/{process_single_spin,h_value,h_regularized}}.cxx`.
  (`h_derivative.cxx` does NOT take the seed — leave it.)
* EDIT `compute_blocks.cxx`: broadcast the flat eta=1 seed to all spins before
  calling `Residues` (legacy stays bit-identical).
* EDIT `main.cxx`: add `--eval-rho`, coordinate flags, `--delta`; branch to `eval_rho`.
* EDIT `wscript`: add the 3 new .cxx (1 to libblocks, 2 to the program).

## Gotchas
* **No pole truncation to undo**: the fork never calls `shift_blocks`; `h_dot`/
  `h_value` already sum all residues.  Pole count = `--order`.
* **Output format**: boost prints small `mpf_float` in `1.2e-06` form, which
  Mathematica misreads — emit `1.2*^-06` (replace 'e' with '*^') so the `.m` file
  imports cleanly.
* **On-pole Delta**: even-d double poles diverge if `Delta` sits on a kept pole
  (e.g. unitarity bound `Delta=L+d-2`) — "Division by zero".  Use generic Delta.
* **nu=0 (d=2)**: `G_L = Chebyshev T_L` (the L!/Pochhammer[0,L] normalization is a
  0/0 limit); special-case it in the Gegenbauer routine.

## Verification that proved it (see design/verify/VERIFICATION.md)
d=2 & d=4 independent closed forms → 0 to floor; new-vs-old at the symmetric
point for d=2,3,4,6 → 0 to 190-digit floor.
