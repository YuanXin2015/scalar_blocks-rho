#include "../../Residues.hxx"
#include "../../Partial_Fraction.hxx"

#include <list>
#include <thread>

void append_residues(const std::vector<Bigfloat> &h_infinity,
                     const int64_t &order, const Bigfloat &nu,
                     const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                     const int64_t &L_max_recursion,
                     const int64_t &recursion_level, Residues &residues,
                     const size_t &num_threads);

Residues::Residues(std::vector<Bigfloat> &h_infinity,
                   const int64_t &L_max_recursion, const int64_t &order,
                   const Bigfloat &nu, const Bigfloat &Delta_12,
                   const Bigfloat &Delta_34, const size_t &num_threads,
                   const std::string &timer_prefix, Timers &timers)
    // FIXME: This really only needs to be L_max_recursion, L_max_recursion+1
    : alpha(L_max_recursion + 1), beta(L_max_recursion + 1),
      gamma(L_max_recursion + 1)
{
  for(size_t L = 0; L < alpha.size(); ++L)
    {
      alpha[L].resize(order + 1);
      beta[L].resize(order + 1);
      gamma[L].resize(order + 1);

      // Set residues to zero at recursion_level==0
      const size_t max_pole_order(
        std::min(order, int64_t(L_max_recursion - L)));
      alpha[L][0].resize(max_pole_order, 0);
      beta[L][0].resize(max_pole_order / 2, 0);
      gamma[L][0].resize(std::min(max_pole_order, L), 0);
    }

  for(int64_t recursion_level = 1; recursion_level <= order; ++recursion_level)
    {
      Timer &recursion_timer(timers.add_and_start(timer_prefix + "recursion_"
                                   + std::to_string(recursion_level)));
      append_residues(h_infinity, order, nu, Delta_12, Delta_34,
                      L_max_recursion, recursion_level, *this, num_threads);
      recursion_timer.stop();
    }
}
