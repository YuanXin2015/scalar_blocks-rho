#include "Pochhammer.hxx"
#include "../Matrix.hxx"
#include "../Partial_Fraction.hxx"
#include "../../../Sacado_Bigfloat.hxx"


std::vector<Bigfloat> 
h_infinity(const Bigfloat &nu,
           const Bigfloat &Delta_12, const Bigfloat &Delta_34,
           const int64_t &order)
{
  Sacado::Tay::Taylor<Bigfloat> r(order);
  r.fastAccessCoeff(0) = 0;
  r.fastAccessCoeff(1) = 1.0;
  Sacado::Tay::Taylor<Bigfloat> u = pow(1-r,-1+Delta_12-Delta_34-nu)
    * pow(1+r,-1-Delta_12+Delta_34-nu);
  std::vector<Bigfloat> result;
  result.reserve(u.degree()+1);
  for(int64_t deriv=0; deriv<=u.degree(); ++deriv)
    {
      result.emplace_back(u.coeff(deriv));
    }
  return result;
}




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
                       * Pochhammer(alpha, n - k)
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
               0.5 * (-1 - sign*(Delta_12 - Delta_34)) - num_derivs));
  for(int64_t deriv = 0; deriv < num_derivs; ++deriv)
    {
      result *= sign * 2 * r * (0.5 * (-1 - sign*(Delta_12 - Delta_34)) - deriv);
    }
  return result;
}

std::vector<Partial_Fraction>
h_infinity(const int64_t &L_max_recursion, const Bigfloat &nu,
           const Bigfloat &Delta_12, const Bigfloat &Delta_34,
           const int64_t &n_max,
           const std::vector<std::pair<int64_t, int64_t>> &derivs)
{
  Matrix<Bigfloat> h0(2 * n_max, n_max);

  for(int64_t num_eta_derivs = 0; num_eta_derivs < n_max; ++num_eta_derivs)
    {
      Sacado::Tay::Taylor<Bigfloat> r(2 * n_max);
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
      for(int64_t num_r_derivs = 0; num_r_derivs < 2 * n_max;
          ++num_r_derivs)
        {
          h0(num_r_derivs, num_eta_derivs) = u.coeff(num_r_derivs);
        }
    }

  std::vector<Partial_Fraction> result;

  Sacado::Tay::Taylor<Bigfloat> eta(n_max);
  eta.fastAccessCoeff(0) = 1.0;
  eta.fastAccessCoeff(1) = 1.0;

  for(int64_t L = 0; L <= L_max_recursion; ++L)
    {
      std::vector<std::pair<int64_t, Bigfloat>> gegenbauer(GegenbauerC(L, nu));

      Sacado::Tay::Taylor<Bigfloat> v;
      for(auto &g : gegenbauer)
        {
          v += pow(eta, g.first) * g.second;
        }
      v *= boost::math::factorial<Bigfloat>(L) / Pochhammer(2 * nu, L);

      Matrix<Bigfloat> hL(2 * n_max, n_max);
      for(int64_t num_r_derivs = 0; num_r_derivs < 2 * n_max;
          ++num_r_derivs)
        {
          Sacado::Tay::Taylor<Bigfloat> u(n_max);

          for(size_t num_eta_derivs = 0; num_eta_derivs < h0.column_size;
              ++num_eta_derivs)
            {
              u.fastAccessCoeff(num_eta_derivs)
                = h0(num_r_derivs, num_eta_derivs);
            }
          u *= v;

          for(size_t num_eta_derivs = 0; num_eta_derivs < h0.column_size;
              ++num_eta_derivs)
            {
              hL(num_r_derivs, num_eta_derivs) = u.coeff(num_eta_derivs);
            }
        }

      result.emplace_back();
      auto &polynomial(result.back().polynomial);
      for(auto &deriv : derivs)
        {
          int64_t num_r_derivs(deriv.first), num_eta_derivs(deriv.second);
          polynomial.push_back(
            boost::math::factorial<Bigfloat>(num_r_derivs)
            * boost::math::factorial<Bigfloat>(num_eta_derivs)
            * hL(num_r_derivs, num_eta_derivs));
        }
    }
  return result;
}
