#include "Partial_Fraction.hxx"
#include "Matrix.hxx"
#include "../Delta_Fraction.hxx"
#include "../../mn_deriv_set.hxx"

std::vector<Partial_Fraction>
cb_recurse(const Bigfloat &r_crossing, const int64_t &order,
           const Bigfloat &nu, const Bigfloat &Delta_12,
           const Bigfloat &Delta_34, const int64_t &n_max,
           const int64_t &L_max,
           const std::vector<std::pair<int64_t, int64_t>> &derivs);

std::vector<Delta_Fraction>
restore_r_delta(const Partial_Fraction &partial_fraction,
                const std::vector<std::pair<int64_t, int64_t>> &derivs,
                const Bigfloat &r_crossing, const int64_t &n_max);

std::vector<std::vector<Delta_Fraction>>
compute_blocks(const int64_t &L_max, const Bigfloat &nu,
               const Bigfloat &Delta_12, const Bigfloat &Delta_34,
               const int64_t &n_max, const int64_t &order)
{
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2)));

  std::vector<std::pair<int64_t, int64_t>> derivs(mn_deriv_set(n_max));
  std::vector<std::vector<Delta_Fraction>> result;
  for(auto &block : cb_recurse(r_crossing, order, nu, Delta_12, Delta_34,
                               n_max, L_max, derivs))
    {
      result.push_back(restore_r_delta(block, derivs, r_crossing, n_max));
    }
  return result;
}
