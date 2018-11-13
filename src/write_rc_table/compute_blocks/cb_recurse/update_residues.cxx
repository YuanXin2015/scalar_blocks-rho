#include "Pochhammer.hxx"
#include "../Partial_Fraction.hxx"
#include "../dot.hxx"
#include "../../../Timer.hxx"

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

int64_t maxPoleOrder(const int64_t &L, const int64_t &order,
                     const int64_t &L_max_recursion)
{
  return std::min(order, L_max_recursion - L);
}

void update_residues(const std::vector<Matrix<Bigfloat>> &matrices,
                     const std::vector<Partial_Fraction> &blocks,
                     const int64_t &order, const Bigfloat &nu,
                     const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                     const int64_t &L_max_recursion,
                     const int64_t &thread_rank, const int64_t &num_threads,
                     std::vector<Partial_Fraction> &new_blocks, Timer &timer)
{
  /// There are L_max_recursion + 1 total blocks.  The block size is
  /// the number of blocks divided by num_threads, rounding up.
  /// Equivalently, add (num_threads - 1) before dividing and
  /// round down.
  const int64_t thread_block_size(
    std::max(int64_t(1), (L_max_recursion + num_threads) / num_threads));

  for(int64_t L = thread_rank * thread_block_size;
      L <= L_max_recursion && L < (thread_rank + 1) * thread_block_size; ++L)
    {
      auto &residues(new_blocks[L].residues);
      residues.clear();
      for(int64_t n = 1; n <= maxPoleOrder(L, order, L_max_recursion); ++n)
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
      for(int64_t k = 1; k <= maxPoleOrder(L, order, L_max_recursion) / 2; ++k)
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
      for(int64_t n = 1;
          n <= std::min(maxPoleOrder(L, order, L_max_recursion), L); ++n)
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
    }
  timer.stop();
}
