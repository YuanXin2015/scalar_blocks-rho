#include "Pochhammer.hxx"
#include "../Partial_Fraction.hxx"
#include "../Residues.hxx"
#include "../../../Timer.hxx"

#include <numeric>

// namespace
// {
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

// std::vector<Bigfloat> h(const std::vector<Partial_Fraction> &blocks,
//                         const Bigfloat &rDelta, const int64_t &l)
// {
//   std::vector<Bigfloat> result(h_infinity.size());
//   result.at(n)=h_infinity.at(recursion_level - n);

//   Bigfloat rDelta(1 / (rDelta - residues.first));
//       for(size_t row = 0; row < result.size(); ++row)
//         {
//           result[row] += residue_constant * residues.second.at(row);
//         }
//     }
//   return result;
// }

Bigfloat dot(const std::vector<Bigfloat> &a, const std::vector<Bigfloat> &b)
{
  Bigfloat result(0);
  if(a.size() != b.size())
    {
      throw std::runtime_error(
        "INTERNAL ERROR: In dot(), different sizes for a and b: "
        + std::to_string(a.size()) + " != " + std::to_string(b.size()));
    }
  for(size_t index = 0; index < a.size(); ++index)
    {
      result += a[index] * b[index];
    }
  return result;
}
// }

Bigfloat h_dot(const std::vector<Bigfloat> &h_infinity,
               const Residues &residues, const Bigfloat &nu, const int64_t &L,
               const int64_t &max_pole_order, const int64_t &recursion_level,
               const int64_t &rL, const Bigfloat &rDelta, const int64_t &rShift)
{
  std::vector<Bigfloat> alpha_delta(
    residues.alpha.at(rL).at(recursion_level - rShift).size()),
    beta_delta(residues.beta.at(rL).at(recursion_level - rShift)),
    gamma_delta(residues.gamma.at(rL).at(recursion_level - rShift));

  for(int64_t n = 0; n < alpha_delta.size(); ++n)
    {
      alpha_delta[n] = 1 / (rDelta - (1 - rL - (n + 1)));
    }
  for(int64_t k = 0; k < beta_delta.size(); ++k)
    {
      beta_delta[k] = 1 / (rDelta - (1 + nu - (k+1)));
    }
  for(int64_t n = 0; n < gamma_delta.size(); ++n)
    {
      gamma_delta[n] = 1 / (rDelta - (rL + 2 * nu + 1 - (n + 1)));
    }
  return h_infinity.at(recursion_level - rShift)
         + dot(residues.alpha.at(rL).at(recursion_level - rShift), alpha_delta)
         + dot(residues.beta.at(rL).at(recursion_level - rShift), beta_delta)
         + dot(residues.gamma.at(rL).at(recursion_level - rShift),
               gamma_delta);
}

void update_residues(const std::vector<Bigfloat> &h_infinity,
                     const int64_t &order, const Bigfloat &nu,
                     const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                     const int64_t &L_max_recursion,
                     const int64_t &recursion_level, Residues &residues)
{
  for(int64_t L = 0; L <= L_max_recursion - recursion_level + 1; ++L)
    {
      const int64_t max_pole_order(std::min(order, L_max_recursion - L));
      for(int64_t n = 1; n <= max_pole_order; ++n)
        {
          if(n <= recursion_level)
            {
              const int64_t rShift(n), rL(L + n);
              Bigfloat rDelta((1 - L - n) + rShift),
                ralpha(alpha(Delta_12, Delta_34, nu, n, L));

              residues.alpha.at(L)
                .at(recursion_level)
                .emplace_back(ralpha
                              * h_dot(h_infinity, residues, nu, L,
                                      max_pole_order, recursion_level, rL,
                                      rDelta, rShift));
            }
          else
            {
              residues.alpha.at(L).at(recursion_level).emplace_back(0);
            }
        }

      for(int64_t k = 1; k <= max_pole_order / 2; ++k)
        {
          const int64_t n(2 * k);
          if(n <= recursion_level)
            {
              const int64_t rShift(n), rL(L);
              Bigfloat rDelta((1 + nu - k) + rShift),
                rbeta(beta(Delta_12, Delta_34, nu, k, L));

              residues.beta.at(L)
                .at(recursion_level)
                .emplace_back(rbeta
                              * h_dot(h_infinity, residues, nu, L,
                                      max_pole_order, recursion_level, rL,
                                      rDelta, rShift));
            }
          else
            {
              residues.beta.at(L).at(recursion_level).emplace_back(0);
            }
        }

      for(int64_t n = 1; n <= std::min(max_pole_order, L); ++n)
        {
          if(n <= recursion_level)
            {
              const int64_t rShift(n), rL(L - n);
              Bigfloat rDelta((L + 2 * nu + 1 - n) + rShift),
                rgamma(gamma(Delta_12, Delta_34, nu, n, L));

              residues.gamma.at(L)
                .at(recursion_level)
                .emplace_back(rgamma
                              * h_dot(h_infinity, residues, nu, L,
                                      max_pole_order, recursion_level, rL,
                                      rDelta, rShift));
            }
          else
            {
              residues.gamma.at(L).at(recursion_level).emplace_back(0);
            }
        }
    }

  // for(int64_t L = 0; L <= L_max_recursion - recursion_level; ++L)
  //   {
  //     for(auto &alpha : residues.alpha.at(L).at(recursion_level))
  //       std::cout << "alpha " << L << ": " << alpha << "\n";

  //     for(auto &beta : residues.beta.at(L).at(recursion_level))
  //       std::cout << "beta " << L << ": " << beta << "\n";

  //     for(auto &gamma : residues.gamma.at(L).at(recursion_level))
  //       std::cout << "gamma " << L << ": " << gamma << "\n";
  //   }
}
