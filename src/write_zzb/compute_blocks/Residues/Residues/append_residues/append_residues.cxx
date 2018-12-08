#include "Pochhammer.hxx"
#include "../../../Residues.hxx"

#include <numeric>
#include <thread>

namespace
{
  Bigfloat alpha(const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                 const Bigfloat &nu, const int64_t &n, const int64_t &L)
  {
    return -((pow(Bigfloat(4), n) * n)
             / pow(boost::math::factorial<Bigfloat>(n), 2))
           * Pochhammer(0.5 * (1 - n + Delta_12), n)
           * Pochhammer(0.5 * (1 - n + Delta_34), n)
           * Pochhammer(2 * nu + L, n) / Pochhammer(nu + L, n);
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
}

Bigfloat
h_dot(const std::vector<Bigfloat> &h_infinity, const Residues &residues,
      const Bigfloat &nu, const int64_t &recursion_level, const int64_t &rL,
      const Bigfloat &rDelta, const int64_t &rShift);

void append_residues(const std::vector<Bigfloat> &h_infinity,
                     const int64_t &order, const Bigfloat &nu,
                     const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                     const int64_t &L_max_recursion,
                     const int64_t &recursion_level, Residues &residues,
                     const size_t &num_threads)
{
  for(int64_t L = 0; L <= L_max_recursion - recursion_level + 1; ++L)
    {
      const int64_t max_pole_order(std::min(order, L_max_recursion - L));

      residues.alpha.at(L).at(recursion_level).resize(max_pole_order, 0);
      residues.beta.at(L).at(recursion_level).resize(max_pole_order / 2, 0);
      residues.gamma.at(L)
        .at(recursion_level)
        .resize(std::min(max_pole_order, L), 0);

      std::list<std::thread> threads;
      for(size_t thread_rank = 0; thread_rank < num_threads; ++thread_rank)
        {
          threads.emplace_back(
            [&](const size_t &thread_rank) {
              for(int64_t n = thread_rank + 1;
                  n <= max_pole_order && n <= recursion_level;
                  n += num_threads)
                {
                  const int64_t rShift(n), rL(L + n);
                  Bigfloat rDelta((1 - L - n) + rShift),
                    ralpha(alpha(Delta_12, Delta_34, nu, n, L));

                  residues.alpha.at(L).at(recursion_level).at(n - 1)
                    = ralpha
                      * h_dot(h_infinity, residues, nu, recursion_level, rL,
                              rDelta, rShift);
                }

              for(int64_t k = thread_rank + 1; k <= max_pole_order / 2;
                  k += num_threads)
                {
                  const int64_t n(2 * k);
                  if(n <= recursion_level)
                    {
                      const int64_t rShift(n), rL(L);
                      Bigfloat rDelta((1 + nu - k) + rShift),
                        rbeta(beta(Delta_12, Delta_34, nu, k, L));

                      residues.beta.at(L).at(recursion_level).at(k - 1)
                        = rbeta
                          * h_dot(h_infinity, residues, nu, recursion_level,
                                  rL, rDelta, rShift);
                    }
                }

              for(int64_t n = thread_rank + 1;
                  n <= std::min(max_pole_order, L) && n <= recursion_level;
                  n += num_threads)
                {
                  const int64_t rShift(n), rL(L - n);
                  Bigfloat rDelta((L + 2 * nu + 1 - n) + rShift),
                    rgamma(gamma(Delta_12, Delta_34, nu, n, L));

                  residues.gamma.at(L).at(recursion_level).at(n - 1)
                    = rgamma
                      * h_dot(h_infinity, residues, nu, recursion_level, rL,
                              rDelta, rShift);
                }
            },
            thread_rank);
        }
      for(auto &thread : threads)
        {
          thread.join();
        }
    }
}
