#include "Partial_Fraction.hxx"
#include "Matrix.hxx"
#include "Pochhammer.hxx"
#include "../../../mn_deriv_set.hxx"

Bigfloat Alpha(const double &Delta_12, const double &Delta_34,
               const double &nu, const int64_t &n, const int64_t &L)
{
  return -(pow(Bigfloat(4), n) * n)
         / (pow(boost::math::factorial<Bigfloat>(n), 2))
         * Pochhammer(0.5 * (1 - n + Delta_12), n)
         * Pochhammer(0.5 * (1 - n + Delta_34), n) * Pochhammer(2 * nu + L, n)
         / Pochhammer(nu + L, n);
}

Bigfloat Beta(const double &Delta_12, const double &Delta_34, const double &nu,
              const int64_t &k, const int64_t &L)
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

Bigfloat Gamma(const double &Delta_12, const double &Delta_34,
               const double &nu, const int64_t &n, const int64_t &L)
{
  return -((pow(4, n) * n) / pow(boost::math::factorial<Bigfloat>(n), 2))
         * Pochhammer(0.5 * (1 - n + Delta_12), n)
         * Pochhammer(0.5 * (1 - n + Delta_34), n) * Pochhammer(1 + L - n, n)
         / Pochhammer(1 + nu + L - n, n);
}

// std::vector<Bigfloat> h(const Partial_Fraction &block,
//                         const int64_t &Delta0, const int64_t &l)
// {
//   std::vector<Bigfloat> result(block.polynomial);
//   if(!block.residues.empty())
//     {
//     + (1/(Delta0 - block.residues.front());
// }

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

  std::vector<Matrix<Bigfloat>> rm(
    r_matrices(mn_deriv_set(nmax), order, r_crossing));

  std::vector<Partial_Fraction> result(
    h_infinity(L_max_recursion, nu, Delta_12, Delta_34, nmax));

  // std::cout << "Out of " << order << ":";
  // for(int64_t recursion_level = 0; recursion_level < order;
  // ++recursion_level)
  //   {
  //     std::cout << " " << recursion_level;
  //     for(size_t L = 0; L <= L_max_recursion; ++l)
  //       {
  //         std::vector<std::pair<Bigfloat, std::vector<Bigfloat>>> elements;
  //         for(size_t n = 1; n <= maxPoleOrder(L, order, L_max_recursion);
  //         ++n)
  //           {
  //             elements.emplace_back(
  //               -(n + L - 1), Alpha(n, L) * Dot(rM.at(n), h(blocks, L +
  //               n)));
  //           }
  //         // for(size_t k = 1; k <= maxPoleOrder(L) / 2; ++k)
  //         //   {
  //         //     elements.emplace_back(
  //         //       -(-nu + k - 1),
  //         //       Beta(k, L)
  //         //         * Dot(rM.at(2 * k), h(blocks, Delta, 1 + nu + k, L)));
  //         //   }
  //         // for(size_t n = 1; n <= std::min(maxPoleOrder(L), L); ++n)
  //         //   {
  //         //     elements.emplace_back(
  //         //       -(-L - 2 * nu + n - 1),
  //         //       Gamma(n, L)
  //         //         * Dot(rM.at(n), h(blocks, Delta, L + 2 * nu + 1, L -
  //         n)));
  //         //   }

  //         // PartialFraction p(result.at(L + 1).first, elements);
  //       }
  //   }

  result.resize(L_max + 1);
  return result;
}

// compile with
// mpicxx src/mn_deriv_set.cxx src/WriteRCTable/computeBlocks/cb_recurse/h_infinity.cxx src/WriteRCTable/computeBlocks/cb_recurse/cb_recurse.cxx src/WriteRCTable/computeBlocks/cb_recurse/r_matrices/r_matrices.cxx src/WriteRCTable/computeBlocks/cb_recurse/r_matrices/r_matrix.cxx -o cb_recurse -I/usr/include/trilinos -ltrilinos_teuchoscomm -ltrilinos_teuchoscore -ltrilinos_kokkoscore -lmpfr

int main()
{
  boost::multiprecision::mpfr_float::default_precision(precision);
  std::cout.precision(precision);

  const int64_t dim(3), order(5);
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2))), nu((dim - 2) / 2.0),
    Delta_12(0.879), Delta_34(0.879);

  std::cout << (cb_recurse(r_crossing, order, nu, Delta_12, Delta_34, 6, 21)
                  .back()
                  .polynomial.back())
            << "\n";

  // for(auto &L :
  //     hInfinity(26, Bigfloat(0.5), Bigfloat(0.879), Bigfloat(0.879), 6))
  //   {
  //     for(auto &element : L)
  //       {
  //         std::cout << element << "\n";
  //       }
  //   }
}
