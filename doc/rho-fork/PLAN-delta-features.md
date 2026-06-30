# PLAN: `--delta-list` and `--eval-rho-symbolic`

Two additions to the `--eval-rho` fork of `scalar_blocks`, both exploiting the
fact that the expensive residue recursion (`Residues(...)`) is **independent of
the exchanged Δ**: build it once per (point, correlator, order), then the Δ-sum
is cheap.

Repo: `/home/user/eval-boot/scalar-blocks-mod/scalar_blocks` (branch `main`).
Build: deps prefix `/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/deps`;
`export LD_LIBRARY_PATH=$PREFIX/lib`; configure is already done — just
`python3 ./waf build -j8`. Binary: `build/scalar_blocks`.

Read first: `src/scalar_blocks/eval_rho/eval_blocks_rho.cxx` (the current single-Δ
evaluator), `eval_rho.cxx` (the writer), `main.cxx` (CLI), and the recursion
extractors `src/compute_blocks/Residues/Residues/append_residues/h_dot.cxx`
(generic d) and `.../append_residues_even_dim/process_single_spin/h_value.cxx`
(even d), plus `design/DESIGN.md`.

## The math both features share (authoritative)

At a fixed point, with `r = sqrt(rho*rhobar)`, `eta = (rho+rhobar)/(2r)`, the block
is a rational function of Δ with **Δ-independent pole locations**:

```
G_{Δ,L}(rho,rhobar) = r^Δ * [ A_L + Σ_i ( c1_{L,i}/(Δ - p_{L,i}) + c2_{L,i}/(Δ - p_{L,i})^2 ) ]
```

where (top-level spin L, i.e. rShift=0, rL=L), reading off `h_dot`/`h_value`:

- `A_L      = Σ_{m=0}^{order} h_inf[L][m] * r^m`   (the seed r-sum; `c→0` as Δ→∞)
- **α family** (single + double poles), pole `p = 1 - L - (n+1)`, for
  `n = 0 .. residues.alpha[L][0].size()-1`:
  `c1 = Σ_m residues.alpha[L][m][n]  * r^m`,
  `c2 = Σ_m residues.alpha2[L][m][n] * r^m`  (even d only, for `n < residues.alpha2[L][0].size()`; else `c2=0`)
- **β family** (single), pole `p = 1 + ν - (k+1)`, for `k = 0 .. residues.beta[L][0].size()-1`:
  `c1 = Σ_m residues.beta[L][m][k] * r^m`,  `c2 = 0`
- **γ family** (single), pole `p = L + 2ν + 1 - (n+1)`, for `n = 0 .. residues.gamma[L][0].size()-1`:
  `c1 = Σ_m residues.gamma[L][m][n] * r^m`, `c2 = 0`.
  **Even-d exclusion (mirror `h_value`):** if `(n+1) > L && (n+1) < L + 2ν`, that
  γ pole is excluded — skip it (its factor is zeroed in `h_value`).

`ν = (d-2)/2`. `residues.<fam>[L][m].size()` is constant over `m` (so read it from
`m=0`). All `Σ_m ... r^m` run `m = 0..order`; missing/zero entries contribute 0.

**Robust implementation:** mirror `h_dot`/`h_value` exactly. Write
`h_dot_symbolic` / `h_value_symbolic` that, for a given `(L, m)`, return the list
of `{pole, residue, double_residue}` contributions (recording `(pole, residue)`
instead of multiplying by `1/(Δ-pole)`), using the SAME pole formulas and the SAME
even-d γ exclusion. Then collapse over `m` with `r^m` and group by family index.
This guarantees the symbolic form reproduces the numeric `--eval-rho` exactly.
Duplicate pole locations across families are fine — the consumer just sums all
terms, exactly as `h_value` does.

---

## Feature 1 — `--delta-list`

Evaluate at MANY Δ in one run (one recursion build).

**CLI:** `--delta-list "<d1>,<d2>,...>"` — comma-separated base-10 values (exact,
like other params). Triggers eval mode on its own (no `--delta` needed). Requires
exactly one coordinate pair (`--rho/--rhobar | --r/--eta | --z/--zbar`). Mutually
exclusive with `--delta` (error if both) and with `--eval-rho-symbolic`.

**Implementation:** generalize `eval_blocks_rho` to take
`const std::vector<Bigfloat> &Deltas` and return one value per (Δ, L) — e.g.
`std::vector<std::tuple<Bigfloat /*Delta*/, int64_t /*L*/, Bigfloat /*G*/>>`. The
existing single-`--delta` path passes a 1-element vector (so single == list by
construction). Build `compute_h_infinity_full` + `Residues` ONCE; loop Δ × spins
doing only the cheap `Σ_m (h_value|h_dot)(...) r^m`.

**Output** `output/blockValues-d<dim>-delta12-<..>-delta34-<..>-deltalist-<coordMode>-<c1>-<c2>-order<N>.m`:
```
(* scalar_blocks rho/rhobar block evaluation (delta list). All poles kept. *)
{ metadata -> {dim->"3", delta12->"0", delta34->"0", coordMode->"zzbar",
               coord1->"0.5", coord2->"0.5", order->80, r->..., eta->...},
  blockValue["1.5", 0] -> <num>,
  blockValue["1.5", 2] -> <num>,
  blockValue["2.0", 0] -> <num>,
  ... }
```
Key `blockValue[<deltaString>, <Lindex>]`. Use the Mathematica `*^` exponent
format (the `mma()` helper already in `eval_rho.cxx`).

---

## Feature 2 — `--eval-rho-symbolic`

Emit the analytic-in-Δ form per spin (no Δ substituted).

**CLI:** `--eval-rho-symbolic` (bool switch). Triggers eval mode on its own. No
`--delta`/`--delta-list`. Requires one coordinate pair.

**Output** `output/blockValues-d<dim>-...-symbolic-<coordMode>-<c1>-<c2>-order<N>.m`:
```
(* scalar_blocks rho/rhobar block, analytic in Delta. All poles kept.
   G[Delta,L] = r^Delta * ( blockConst[L]
                + Sum over {p,c1,c2} in blockPoles[L] of c1/(Delta-p) + c2/(Delta-p)^2 ) *)
{ metadata -> {dim->"3", ..., r->..., eta->...},
  blockConst[0] -> <A_0>,
  blockPoles[0] -> { {<pole>, <c1>, <c2>}, ... },
  blockConst[2] -> <A_2>,
  blockPoles[2] -> { {<pole>, <c1>, <c2>}, ... },
  ... }
```
`c2 = 0` for single poles (always 0 for generic d). Use `*^` format for all
numbers. New files e.g. `eval_rho/eval_blocks_rho_symbolic.{hxx,cxx}` and a writer
(extend `eval_rho.cxx` or a sibling). Suggest a small struct
`struct Pole_Term { Bigfloat location, c1, c2; }`.

---

## main.cxx / wscript integration

- Add bool `eval_rho_symbolic` (switch) and string `delta_list`.
- `eval_rho_mode = eval_rho_mode || eval_rho_symbolic || !delta_list.empty()`.
- Validation: at most one of {`--delta`, `--delta-list`, `--eval-rho-symbolic`};
  symbolic forbids `--delta`/`--delta-list`. Keep "exactly one coordinate pair".
- Dispatch: symbolic → symbolic path; else if `delta_list` nonempty → list path
  (parse comma-separated to `std::vector<Bigfloat>`); else → existing single-Δ path.
- Add any new `.cxx` to `wscript` (the scalar_blocks program sources).
- Keep all poles: do not call `shift_blocks`; nothing to change there.

## Self-tests the implementer MUST run before reporting

1. Build cleanly (`./waf build`).
2. `--delta-list "1.5,2.0,3.7"` vs three separate `--delta` runs (same dim/L/point):
   values identical to full precision.
3. `--eval-rho-symbolic`: reconstruct `G(Δ)=r^Δ(A+Σ c1/(Δ-p)+c2/(Δ-p)^2)` for a
   few Δ and compare to `--eval-rho --delta Δ` — must match to the precision floor.
   Test generic d=3 AND even d=4 (double poles) AND d=2, on the diagonal and one
   off-diagonal point. Use `--precision 400`, `--order 80`.
Report: files changed/created, build status, and the numeric self-test residuals.
Do NOT commit or push — the master integrates and pushes.
