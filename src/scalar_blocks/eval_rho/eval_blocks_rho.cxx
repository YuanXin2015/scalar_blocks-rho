#include "eval_blocks_rho.hxx"
#include "../../compute_blocks/Residues.hxx"
#include "../../compute_blocks/compute_h_infinity_full.hxx"

// The two coefficient extractors from the recursion, now taking a per-spin
// (eta-aware) seed h_infinity[L][m].  rShift = 0, rL = L, recursion_level = m
// gives h^L_m(Delta) = h_infinity[L][m] + sum_poles residue/(Delta - pole),
// summing over ALL residues (no truncation).
Bigfloat h_dot(const std::vector<std::vector<Bigfloat>> &h_infinity,
               const Residues &residues, const Bigfloat &nu,
               const int64_t &recursion_level, const int64_t &rL,
               const Bigfloat &rDelta, const int64_t &rShift);

Bigfloat h_value(const std::vector<std::vector<Bigfloat>> &h_infinity,
                 const Residues &residues, const int64_t &nu,
                 const int64_t &recursion_level, const int64_t &rL,
                 const Bigfloat &rDelta, const int64_t &rShift);

std::vector<std::tuple<Bigfloat, int64_t, Bigfloat>>
eval_blocks_rho(const Nu &nu, const Bigfloat &Delta_12,
                const Bigfloat &Delta_34, const Bigfloat &r,
                const Bigfloat &eta, const std::vector<Bigfloat> &Deltas,
                const std::set<int64_t> &spins, const int64_t &order,
                const size_t &num_threads, const std::string &timer_prefix,
                Timers &timers)
{
  const int64_t L_max(spins.empty() ? 0 : *spins.rbegin());
  const int64_t L_max_recursion(L_max + order);
  const Bigfloat nu_bf(nu.to_Bigfloat());

  // Even-dimension (nu integer) uses the double-pole-aware extractor h_value.
  const bool even_dim(nu.visit<bool>([](const int64_t &) { return true; },
                                     [](const Bigfloat &) { return false; }));
  const int64_t nu_int(nu.visit<int64_t>(
    [](const int64_t &n) { return n; },
    [](const Bigfloat &) { return int64_t(0); }));

  // Build the seed + residue recursion ONCE; both are independent of Delta.
  Timer &seed_timer(timers.add_and_start(timer_prefix + "h_infinity_full"));
  std::vector<std::vector<Bigfloat>> h_infinity(compute_h_infinity_full(
    nu_bf, Delta_12, Delta_34, L_max_recursion, eta, order));
  seed_timer.stop();

  Timer &residues_timer(timers.add_and_start(timer_prefix + "residues"));
  Residues residues(h_infinity, L_max_recursion, order, nu, Delta_12, Delta_34,
                    num_threads, timer_prefix + "residues.", timers);
  residues_timer.stop();

  // g = r^Delta * sum_{m=0}^{order} h^L_m(Delta, eta) r^m, looped over Delta
  // (outer) and spin (inner) so the output is Delta-major / spin-minor.
  Timer &sum_timer(timers.add_and_start(timer_prefix + "radial_sum"));
  std::vector<std::tuple<Bigfloat, int64_t, Bigfloat>> result;
  for(const Bigfloat &Delta : Deltas)
    {
      const Bigfloat r_pow_Delta(pow(r, Delta));
      for(const int64_t &L : spins)
        {
          Bigfloat G(0), r_pow(1);
          for(int64_t m = 0; m <= order; ++m)
            {
              const Bigfloat h_Lm(
                even_dim ? h_value(h_infinity, residues, nu_int, m, L, Delta, 0)
                         : h_dot(h_infinity, residues, nu_bf, m, L, Delta, 0));
              G += h_Lm * r_pow;
              r_pow *= r;
            }
          G *= r_pow_Delta;
          result.emplace_back(Delta, L, G);
        }
    }
  sum_timer.stop();
  return result;
}
