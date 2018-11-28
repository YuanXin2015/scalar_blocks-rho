#include "Pochhammer.hxx"
#include "../Partial_Fraction.hxx"
#include "../dot.hxx"
#include "../../../Timer.hxx"

#include <numeric>

Bigfloat alpha(const Bigfloat &Delta_12, const Bigfloat &Delta_34,
               const Bigfloat &nu, const int64_t &n, const int64_t &L)
{
  return -((pow(Bigfloat(4), n) * n)
           / pow(boost::math::factorial<Bigfloat>(n), 2))
         * Pochhammer(0.5 * (1 - n + Delta_12), n)
         * Pochhammer(0.5 * (1 - n + Delta_34), n) * Pochhammer(2 * nu + L, n)
         / Pochhammer(nu + L, n);
}

Bigfloat beta(const Bigfloat &Delta_12, const Bigfloat &Delta_34,
              const Bigfloat &nu, const int64_t &k, const int64_t &L)
{
  return -(pow(Bigfloat(4), 2 * k) * k * pow(-1, k)
           * Pochhammer(-k + nu, 2 * k)
           * Pochhammer(0.5 * (1 - k + L - Delta_12 + nu), k)
           * Pochhammer(0.5 * (1 - k + L + Delta_12 + nu), k)
           * Pochhammer(0.5 * (1 - k + L - Delta_34 + nu), k)
           * Pochhammer(0.5 * (1 - k + L + Delta_34 + nu), k))
         / (pow(boost::math::factorial<Bigfloat>(k), 2.0)
            * Pochhammer(-k + L + nu, 2 * k)
            * Pochhammer(1 - k + L + nu, 2 * k));
}

Bigfloat gamma(const Bigfloat &Delta_12, const Bigfloat &Delta_34,
               const Bigfloat &nu, const int64_t &n, const int64_t &L)
{
  return -((pow(4, n) * n) / pow(boost::math::factorial<Bigfloat>(n), 2))
         * Pochhammer(0.5 * (1 - n + Delta_12), n)
         * Pochhammer(0.5 * (1 - n + Delta_34), n) * Pochhammer(1 + L - n, n)
         / Pochhammer(1 + nu + L - n, n);
}

std::vector<Bigfloat> h(const std::vector<Partial_Fraction> &blocks,
                        const Bigfloat &Delta0, const int64_t &l)
{
  std::vector<Bigfloat> result(blocks.at(l).polynomial);
  for(auto &residues : blocks.at(l).residues)
    {
      Bigfloat residue_constant(1 / (Delta0 - residues.first));
      for(size_t row = 0; row < result.size(); ++row)
        {
          result[row] += residue_constant * residues.second.at(row);
        }
    }
  return result;
}

void update_residues(const std::vector<Matrix<Bigfloat>> &matrices,
                     const std::vector<Partial_Fraction> &blocks,
                     const int64_t &order, const Bigfloat &nu,
                     const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                     const int64_t &L_max_recursion,
                     const int64_t &thread_rank, const int64_t &num_threads,
                     const std::vector<int64_t> &timings,
                     std::vector<Partial_Fraction> &new_blocks,
                     std::vector<int64_t> &new_timings, Timer &timer)
{
  const uint64_t total_time(
    std::accumulate(timings.begin(), timings.end(), int64_t(0)));
  uint64_t start_time(thread_rank * total_time),
    end_time((thread_rank + 1) * total_time);

  uint64_t current_time(0);
  size_t L_begin(timings.size()), L_end(timings.size());
  for(size_t L = 0; L < timings.size(); ++L)
    {
      current_time += timings[L] * num_threads;
      if(L_begin == timings.size() && current_time > start_time)
        {
          L_begin = L;
        }
      if(L_end == timings.size() && current_time > end_time)
        {
          L_end = L;
        }
    }

  for(int64_t L = L_begin; L < int64_t(L_end); ++L)
    {
      Timer block_timer;

      auto &residues(new_blocks[L].residues);
      residues.clear();
      const int64_t max_pole_order(std::min(order, L_max_recursion - L));
      for(int64_t n = 1; n <= max_pole_order; ++n)
        {
          std::vector<Bigfloat> dot_product(
            dot(matrices.at(n), h(blocks, 1 - L, L + n)));
          const Bigfloat alpha_constant(alpha(Delta_12, Delta_34, nu, n, L));
          for(auto &dot_product_element : dot_product)
            {
              dot_product_element *= alpha_constant;
            }
          residues.emplace_back(-(n + L - 1), dot_product);
        }
      for(int64_t k = 1; k <= max_pole_order / 2; ++k)
        {
          std::vector<Bigfloat> dot_product(
            dot(matrices.at(2 * k), h(blocks, 1 + nu + k, L)));
          const Bigfloat beta_constant(beta(Delta_12, Delta_34, nu, k, L));
          for(auto &dot_product_element : dot_product)
            {
              dot_product_element *= beta_constant;
            }
          residues.emplace_back(-(-nu + k - 1), dot_product);
        }
      for(int64_t n = 1; n <= std::min(max_pole_order, L); ++n)
        {
          std::vector<Bigfloat> dot_product(
            dot(matrices.at(n), h(blocks, L + 2 * nu + 1, L - n)));
          const Bigfloat gamma_constant(gamma(Delta_12, Delta_34, nu, n, L));

          for(auto &dot_product_element : dot_product)
            {
              dot_product_element *= gamma_constant;
            }
          residues.emplace_back(-(-L - 2 * nu + n - 1), dot_product);
        }
      block_timer.stop();
      new_timings.at(L) = block_timer.elapsed_milliseconds();
    }
  timer.stop();
}
