#include "Partial_Fraction.hxx"
#include "Matrix.hxx"
#include "dot.hxx"
#include "Pochhammer.hxx"
#include "../../../mn_deriv_set.hxx"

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
  // if(!block.residues.empty())
  //   {
  //   + (1/(Delta0 - block.residues.front());
  return result;
}

int64_t maxPoleOrder(const int64_t &L, const int64_t &order,
                     const int64_t &L_max_recursion)
{
  return std::min(order, L_max_recursion - L);
}

std::vector<Partial_Fraction>
h_infinity(const int64_t &LMax, const Bigfloat &nu, const Bigfloat &Delta_12,
           const Bigfloat &Delta_34, const int64_t &nmax);

std::vector<Matrix<Bigfloat>>
r_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
           const int64_t &order, const Bigfloat &r_crossing);

std::vector<Partial_Fraction>
cb_recurse(const Bigfloat &r_crossing, const int64_t &order,
           const Bigfloat &nu, const Bigfloat &Delta_12,
           const Bigfloat &Delta_34, const int64_t &nmax, const int64_t &L_max)
{
  const int64_t L_max_recursion(L_max + order);

  std::vector<Matrix<Bigfloat>> matrices(
    r_matrices(mn_deriv_set(nmax), order, r_crossing));

  std::vector<Partial_Fraction> blocks(
    h_infinity(L_max_recursion, nu, Delta_12, Delta_34, nmax));

  // std::cout << "Out of " << order << ":";
  // for(int64_t recursion_level = 0; recursion_level < order; ++recursion_level)
  int64_t recursion_level(0);
  {
    std::vector<Partial_Fraction> new_blocks;
    // std::cout << " " << recursion_level;
    for(int64_t L = 0; L <= L_max_recursion; ++L)
    {
      new_blocks.emplace_back();
      new_blocks.back().polynomial=blocks.at(L).polynomial;
      auto &residues(new_blocks.back().residues);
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
      for(size_t k = 1; k <= maxPoleOrder(L, order, L_max_recursion) / 2; ++k)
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
          const Bigfloat gamma_constant(gamma(Delta_12, Delta_34, nu, n, L));

          for(auto &dot_product_element : dot_product)
            {
              dot_product_element *= gamma_constant;
            }
          // std::cout << "gamma: " << L << " "
          //           << n << " "
          //           << gamma_constant << " "
          //           << -((pow(4, n) * n) / pow(boost::math::factorial<Bigfloat>(n), 2)) << " "
          //           << Pochhammer(0.5 * (1 - n + Delta_12), n) << " "
          //           << Pochhammer(0.5 * (1 - n + Delta_34), n) << " "
          //           << Pochhammer(1 + L - n, n) << " "
          //           << Pochhammer(1 + nu + L - n, n) << " "
          //           << dot_product.at(0) << " "
          //           << "\n";

          
          residues.emplace_back(-(-L - 2 * nu + n - 1), dot_product);
        }
    }
    std::swap(blocks,new_blocks);
  }
  std::cout << "\n";

  blocks.resize(L_max + 1);
  return blocks;
}

// compile with
// mpicxx src/mn_deriv_set.cxx
// src/WriteRCTable/computeBlocks/cb_recurse/h_infinity.cxx
// src/WriteRCTable/computeBlocks/cb_recurse/cb_recurse.cxx
// src/WriteRCTable/computeBlocks/cb_recurse/r_matrices/r_matrices.cxx
// src/WriteRCTable/computeBlocks/cb_recurse/r_matrices/r_matrix.cxx -o
// cb_recurse -I/usr/include/trilinos -ltrilinos_teuchoscomm
// -ltrilinos_teuchoscore -ltrilinos_kokkoscore -lmpfr

int main()
{
  boost::multiprecision::mpfr_float::default_precision(precision);
  std::cout.precision(precision);

  const int64_t dim(3), order(5);
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2))), nu((dim - 2) / 2.0),
    Delta_12(0.8791), Delta_34(0.8791);

  auto cb(cb_recurse(r_crossing, order, nu, Delta_12, Delta_34, 6, 21));
  
  std::cout << cb.size() << " "
            << cb.back().polynomial.back() << " "
            << cb.back().residues.size() << " "
            << cb.back().residues.at(10).first << " "
            << cb.back().residues.at(10).second.at(12) << " "
            << "\n";
}
