#include "Matrix.hxx"
#include "../../../Sacado_Bigfloat.hxx"
#include "../../../mnDerivSet.hxx"

namespace
{
  std::vector<std::pair<int64_t, Bigfloat>>
  GegenbauerC(const size_t &n, const Bigfloat &alpha)
  {
    std::vector<std::pair<int64_t, Bigfloat>> result;
    for(size_t k = 0; k <= n / 2; ++k)
      {
        result.emplace_back(
          n - 2 * k, (k % 2 == 0 ? 1 : -1) * pow(Bigfloat(2), n - 2 * k)
                       * boost::math::rising_factorial(alpha, n - k)
                       / (boost::math::factorial<Bigfloat>(k)
                          * boost::math::factorial<Bigfloat>(n - 2 * k)));
      }
    return result;
  }
}

template <typename T>
T eta_signed_deriv(const T &r, const Bigfloat &Delta_12,
                   const Bigfloat &Delta_34, const int64_t &sign,
                   const int64_t &num_derivs)
{
  T result(pow(1 + r * r + sign * 2 * r,
               0.5 * (-1 + Delta_12 - Delta_34) - num_derivs));
  for(int64_t deriv = 0; deriv < num_derivs; ++deriv)
    {
      result *= sign * 2 * r * (0.5 * (-1 + Delta_12 - Delta_34) - deriv);
    }
  return result;
}

std::vector<std::vector<Bigfloat>>
hInfinity(const int64_t &LMax, const Bigfloat &nu, const Bigfloat &Delta_12,
          const Bigfloat &Delta_34, const int64_t &nmax)
{
  Matrix<Bigfloat> h0(2 * nmax + 1, nmax + 1);
  for(int64_t num_eta_derivs = 0; num_eta_derivs < nmax + 1; ++num_eta_derivs)
    {
      Sacado::Tay::Taylor<Bigfloat> r(2 * nmax);
      r.fastAccessCoeff(0) = 3 - 2 * sqrt(Bigfloat(2.0));
      r.fastAccessCoeff(1) = 1.0;
      Sacado::Tay::Taylor<Bigfloat> u = Bigfloat(0.0);
      for(int64_t num_plus_derivs = 0; num_plus_derivs <= num_eta_derivs;
          ++num_plus_derivs)
        {
          u += boost::math::binomial_coefficient<Bigfloat>(num_eta_derivs,
                                                           num_plus_derivs)
               * eta_signed_deriv(r, Delta_12, Delta_34, 1, num_plus_derivs)
               * eta_signed_deriv(r, Delta_12, Delta_34, -1,
                                  num_eta_derivs - num_plus_derivs);
        }
      u *= pow(1 - r * r, -nu)
           / boost::math::factorial<Bigfloat>(num_eta_derivs);
      ;
      for(int64_t num_r_derivs = 0; num_r_derivs < 2 * nmax + 1;
          ++num_r_derivs)
        {
          h0(num_r_derivs, num_eta_derivs) = u.coeff(num_r_derivs);
        }
    }

  std::vector<std::vector<Bigfloat>> result;
  std::vector<std::pair<int64_t, int64_t>> deriv_set(mnDerivSet(nmax));
  for(size_t L = 0; L <= LMax; ++L)
    {
      std::vector<std::pair<int64_t, Bigfloat>> gegenbauer(GegenbauerC(L, nu));

      for(auto &g : gegenbauer)
        {
          std::cout << "g: " << g.first << " " << g.second << "\n";
        }

      Matrix<Bigfloat> hL(2 * nmax + 1, nmax + 1);
      for(int64_t num_r_derivs = 0; num_r_derivs < 2 * nmax + 1;
          ++num_r_derivs)
        {
          Sacado::Tay::Taylor<Bigfloat> eta(nmax);
          eta.fastAccessCoeff(0) = 1.0;
          eta.fastAccessCoeff(1) = 1.0;
          Sacado::Tay::Taylor<Bigfloat> u(nmax);

          Sacado::Tay::Taylor<Bigfloat> eta_power(1.0);

          for(size_t num_eta_derivs = 0; num_eta_derivs < h0.column_size;
              ++num_eta_derivs)
            {
              u.fastAccessCoeff(num_eta_derivs)
                = h0(num_r_derivs, num_eta_derivs);
            }
          Sacado::Tay::Taylor<Bigfloat> v;
          for(auto &g : gegenbauer)
            {
              v += pow(eta, g.first) * g.second;
            }
          u *= v * boost::math::factorial<Bigfloat>(L)
               / boost::math::rising_factorial(2 * nu, L);

          for(size_t num_eta_derivs = 0; num_eta_derivs < h0.column_size;
              ++num_eta_derivs)
            {
              hL(num_r_derivs, num_eta_derivs) = u.coeff(num_eta_derivs);
            }
        }
      for(size_t row = 0; row < hL.row_size; ++row)
        for(size_t column = 0; column < hL.column_size; ++column)
          {
            std::cout << "hL: " << row << " " << column << " "
                      << hL(row, column) << "\n";
          }

      result.emplace_back();
      auto &result_L(result.back());
      for(auto &deriv : deriv_set)
        {
          int64_t num_r_derivs(deriv.first), num_eta_derivs(deriv.second);
          result_L.push_back(boost::math::factorial<Bigfloat>(num_r_derivs)
                             * boost::math::factorial<Bigfloat>(num_eta_derivs)
                             * hL(num_r_derivs, num_eta_derivs));
        }
    }
  return result;
}

// compile with
// mpicxx src/mnDerivSet.cxx src/WriteRCTable/computeBlocks/cbRecurse/hInfinity.cxx -o hInfinity -I/usr/include/trilinos -ltrilinos_teuchoscomm -ltrilinos_teuchoscore -ltrilinos_kokkoscore -lmpfr -g

// int main()
// {
//   boost::multiprecision::mpfr_float::default_precision(precision);
//   std::cout.precision(precision);

//   for(auto &L :
//       hInfinity(2, Bigfloat(0.5), Bigfloat(0.879), Bigfloat(0.879), 6))
//     {
//       for(auto &element : L)
//         {
//           std::cout << element << "\n";
//         }
//     }
// }
