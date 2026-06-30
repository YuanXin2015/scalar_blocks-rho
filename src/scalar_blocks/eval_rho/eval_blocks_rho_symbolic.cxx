#include "eval_blocks_rho_symbolic.hxx"
#include "../../compute_blocks/Residues.hxx"
#include "../../compute_blocks/compute_h_infinity_full.hxx"

namespace
{
  // Symbolic mirror of h_dot (generic d): for a fixed (L, m = recursion_level,
  // rShift = 0) return the per-pole contributions {pole, residue, 0}, using the
  // SAME pole locations as h_dot.  Generic-d has no double poles, so c2 = 0.
  std::vector<Pole_Term>
  h_dot_symbolic(const Residues &residues, const Bigfloat &nu,
                 const int64_t &recursion_level, const int64_t &rL)
  {
    std::vector<Pole_Term> terms;
    const std::vector<Bigfloat> &alpha(residues.alpha.at(rL).at(recursion_level));
    for(int64_t n = 0; n < static_cast<int64_t>(alpha.size()); ++n)
      terms.push_back({Bigfloat(1 - rL - (n + 1)), alpha[n], Bigfloat(0)});

    const std::vector<Bigfloat> &beta(residues.beta.at(rL).at(recursion_level));
    for(int64_t k = 0; k < static_cast<int64_t>(beta.size()); ++k)
      terms.push_back({1 + nu - (k + 1), beta[k], Bigfloat(0)});

    const std::vector<Bigfloat> &gamma(
      residues.gamma.at(rL).at(recursion_level));
    for(int64_t n = 0; n < static_cast<int64_t>(gamma.size()); ++n)
      terms.push_back({rL + 2 * nu + 1 - (n + 1), gamma[n], Bigfloat(0)});

    return terms;
  }

  // Symbolic mirror of h_value (even d): same pole locations as h_value,
  // including the alpha double poles (c2 from residues.alpha2, sharing the
  // alpha pole location) and the SAME gamma exclusion.
  std::vector<Pole_Term>
  h_value_symbolic(const Residues &residues, const int64_t &nu,
                   const int64_t &recursion_level, const int64_t &rL)
  {
    std::vector<Pole_Term> terms;
    const std::vector<Bigfloat> &alpha(residues.alpha.at(rL).at(recursion_level));
    const std::vector<Bigfloat> &alpha2(
      residues.alpha2.at(rL).at(recursion_level));
    for(int64_t n = 0; n < static_cast<int64_t>(alpha.size()); ++n)
      {
        const Bigfloat c2(n < static_cast<int64_t>(alpha2.size()) ? alpha2[n]
                                                                  : Bigfloat(0));
        terms.push_back({Bigfloat(1 - rL - (n + 1)), alpha[n], c2});
      }

    const std::vector<Bigfloat> &beta(residues.beta.at(rL).at(recursion_level));
    for(int64_t k = 0; k < static_cast<int64_t>(beta.size()); ++k)
      terms.push_back({Bigfloat(1 + nu - (k + 1)), beta[k], Bigfloat(0)});

    const std::vector<Bigfloat> &gamma(
      residues.gamma.at(rL).at(recursion_level));
    for(int64_t n = 0; n < static_cast<int64_t>(gamma.size()); ++n)
      {
        // Even-d exclusion: this gamma pole is zeroed in h_value, so drop it.
        if(n + 1 > rL && n + 1 < rL + 2 * nu)
          continue;
        terms.push_back(
          {Bigfloat(rL + 2 * nu + 1 - (n + 1)), gamma[n], Bigfloat(0)});
      }

    return terms;
  }
}

std::vector<Block_Symbolic>
eval_blocks_rho_symbolic(const Nu &nu, const Bigfloat &Delta_12,
                         const Bigfloat &Delta_34, const Bigfloat &r,
                         const Bigfloat &eta, const std::set<int64_t> &spins,
                         const int64_t &order, const size_t &num_threads,
                         const std::string &timer_prefix, Timers &timers)
{
  const int64_t L_max(spins.empty() ? 0 : *spins.rbegin());
  const int64_t L_max_recursion(L_max + order);
  const Bigfloat nu_bf(nu.to_Bigfloat());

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

  // A_L = sum_m h_infinity[L][m] r^m and, for every pole, accumulate the
  // residues weighted by r^m.  The pole list per (L, m) is in a fixed canonical
  // order (alpha, beta, gamma) whose length is constant over m, so positional
  // accumulation groups the contributions by pole exactly.
  Timer &collapse_timer(timers.add_and_start(timer_prefix + "radial_collapse"));
  std::vector<Block_Symbolic> result;
  for(const int64_t &L : spins)
    {
      Block_Symbolic block;
      block.L = L;
      block.A = 0;
      std::vector<Pole_Term> poles;

      Bigfloat r_pow(1);
      for(int64_t m = 0; m <= order; ++m)
        {
          block.A += h_infinity.at(L).at(m) * r_pow;

          const std::vector<Pole_Term> terms(
            even_dim ? h_value_symbolic(residues, nu_int, m, L)
                     : h_dot_symbolic(residues, nu_bf, m, L));

          if(poles.size() < terms.size())
            for(size_t i = poles.size(); i < terms.size(); ++i)
              poles.push_back({terms[i].location, Bigfloat(0), Bigfloat(0)});

          for(size_t i = 0; i < terms.size(); ++i)
            {
              poles[i].location = terms[i].location; // m-independent
              poles[i].c1 += terms[i].c1 * r_pow;
              poles[i].c2 += terms[i].c2 * r_pow;
            }
          r_pow *= r;
        }

      block.poles = std::move(poles);
      result.push_back(std::move(block));
    }
  collapse_timer.stop();
  return result;
}
