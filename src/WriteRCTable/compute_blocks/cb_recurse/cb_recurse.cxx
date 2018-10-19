#include "Pochhammer.hxx"
#include "../dot.hxx"
#include "../Partial_Fraction.hxx"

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

std::vector<Bigfloat> h(const std::vector<Partial_Fraction<Bigfloat>> &blocks,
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

std::vector<Partial_Fraction<Bigfloat>>
h_infinity(const int64_t &L_max_recursion, const Bigfloat &nu,
           const Bigfloat &Delta_12, const Bigfloat &Delta_34,
           const int64_t &n_max,
           const std::vector<std::pair<int64_t, int64_t>> &derivs);

std::vector<Matrix<Bigfloat>>
r_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
           const int64_t &order, const Bigfloat &r_crossing);

std::vector<Partial_Fraction<Bigfloat>>
cb_recurse(const Bigfloat &r_crossing, const int64_t &order,
           const Bigfloat &nu, const Bigfloat &Delta_12,
           const Bigfloat &Delta_34, const int64_t &n_max,
           const int64_t &L_max,
           const std::vector<std::pair<int64_t, int64_t>> &derivs)
{
  const int64_t L_max_recursion(L_max + order);

  std::vector<Matrix<Bigfloat>> matrices(
    r_matrices(derivs, order, r_crossing));

  std::vector<Partial_Fraction<Bigfloat>> blocks(
    h_infinity(L_max_recursion, nu, Delta_12, Delta_34, n_max, derivs));

  std::cout << "Out of " << order << ":";
  for(int64_t recursion_level = 0; recursion_level < order; ++recursion_level)
    {
      std::vector<Partial_Fraction<Bigfloat>> new_blocks;
      std::cout << " " << recursion_level;
      // FIXME: Parallelize over this loop?
      for(int64_t L = 0; L <= L_max_recursion; ++L)
        {
          new_blocks.emplace_back();
          // FIXME: Do not need to copy this each time
          new_blocks.back().polynomial = blocks.at(L).polynomial;
          auto &residues(new_blocks.back().residues);
          for(int64_t n = 1; n <= maxPoleOrder(L, order, L_max_recursion); ++n)
            {
              std::vector<Bigfloat> dot_product(
                dot(matrices.at(n), h(blocks, 1 - L, L + n)));
              const Bigfloat alpha_constant(
                alpha(Delta_12, Delta_34, nu, n, L));
              for(auto &dot_product_element : dot_product)
                {
                  dot_product_element *= alpha_constant;
                }
              residues.emplace_back(-(n + L - 1), dot_product);
            }
          for(size_t k = 1; k <= maxPoleOrder(L, order, L_max_recursion) / 2;
              ++k)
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
          for(size_t n = 1;
              n <= std::min(maxPoleOrder(L, order, L_max_recursion), L); ++n)
            {
              std::vector<Bigfloat> dot_product(
                dot(matrices.at(n), h(blocks, L + 2 * nu + 1, L - n)));
              const Bigfloat gamma_constant(
                gamma(Delta_12, Delta_34, nu, n, L));

              for(auto &dot_product_element : dot_product)
                {
                  dot_product_element *= gamma_constant;
                }
              residues.emplace_back(-(-L - 2 * nu + n - 1), dot_product);
            }
        }
      std::swap(blocks, new_blocks);
    }
  std::cout << "\n";

  blocks.resize(L_max + 1);
  return blocks;
}
