#include "Residues.hxx"
#include "Partial_Fraction.hxx"
#include "Matrix.hxx"
#include "dot.hxx"
#include "../Delta_Fraction.hxx"
#include "../../Timers.hxx"

#include <list>
#include <thread>

std::vector<Bigfloat>
compute_h_infinity(const Bigfloat &nu, const Bigfloat &Delta_12,
                   const Bigfloat &Delta_34, const int64_t &order);

std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
r_delta_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
                 const Bigfloat &r_crossing, const int64_t &n_max);

std::vector<Delta_Fraction> restore_r_delta(
  const Partial_Fraction &partial_fraction,
  const std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
    &r_delta,
  const std::vector<std::pair<int64_t, int64_t>> &derivs);

std::vector<std::vector<Delta_Fraction>>
compute_blocks(const std::vector<std::pair<int64_t, int64_t>> &derivs,
               const int64_t &L_max, const Bigfloat &nu,
               const Bigfloat &Delta_12, const Bigfloat &Delta_34,
               const int64_t &n_max, const int64_t &order,
               const size_t &num_threads, const std::string &timer_prefix,
               Timers &timers)
{
  const int64_t L_max_recursion(L_max + order);
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2)));

  Timer &compute_residues_timer(
    timers.add_and_start(timer_prefix + "compute_residues"));
  std::vector<Bigfloat> h_infinity(
    compute_h_infinity(nu, Delta_12, Delta_34, order));
  Residues residues(h_infinity, L_max_recursion, order, nu, Delta_12,
                    Delta_34);
  compute_residues_timer.stop();

  Matrix<Bigfloat> derivs_around_rho(2 * n_max, order + 1);
  for(size_t n = 0; n < derivs_around_rho.row_size; ++n)
    for(size_t m = n; m < derivs_around_rho.column_size; ++m)
      {
        const int64_t diff(m - n);
        derivs_around_rho(n, m) = (boost::math::factorial<Bigfloat>(m)
                                   / boost::math::factorial<Bigfloat>(diff))
                                  * pow(r_crossing, diff);
      }

  Partial_Fraction fraction(dot(derivs_around_rho, h_infinity));

  Timer &r_delta_timer(timers.add_and_start(timer_prefix + "r_delta"));
  std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>> r_delta(
    r_delta_matrices(derivs, r_crossing, n_max));
  r_delta_timer.stop();

  std::vector<std::vector<Delta_Fraction>> result(L_max + 1);

  for(int64_t L = 0; L <= L_max; ++L)
    {
      fraction.residues.clear();

      for(int64_t o = 0;
          o < static_cast<int64_t>(residues.alpha[L].front().size()); ++o)
        {
          fraction.residues.emplace_back(Bigfloat(1 - L - (o + 1)),
                                         std::vector<Bigfloat>());
          auto &residue(fraction.residues.back().second);
          for(size_t n = 0; n < derivs_around_rho.row_size; ++n)
            {
              residue.emplace_back(0);
              auto &pole(residue.back());
              for(size_t m = 0; m < derivs_around_rho.column_size; ++m)
                {
                  pole += residues.alpha[L][m][o] * derivs_around_rho(n, m);
                }
            }
        }
      for(int64_t o = 0;
          o < static_cast<int64_t>(residues.beta[L].front().size()); ++o)
        {
          fraction.residues.emplace_back(Bigfloat(1 + nu - (o + 1)),
                                         std::vector<Bigfloat>());
          auto &residue(fraction.residues.back().second);
          for(size_t n = 0; n < derivs_around_rho.row_size; ++n)
            {
              residue.emplace_back(0);
              auto &pole(residue.back());
              for(size_t m = 0; m < derivs_around_rho.column_size; ++m)
                {
                  pole += residues.beta[L][m][o] * derivs_around_rho(n, m);
                }
            }
        }
      for(int64_t o = 0;
          o < static_cast<int64_t>(residues.gamma[L].front().size()); ++o)
        {
          fraction.residues.emplace_back(Bigfloat(L + 2 * nu + 1 - (o + 1)),
                                         std::vector<Bigfloat>());
          auto &residue(fraction.residues.back().second);
          for(size_t n = 0; n < derivs_around_rho.row_size; ++n)
            {
              residue.emplace_back(0);
              auto &pole(residue.back());
              for(size_t m = 0; m < derivs_around_rho.column_size; ++m)
                {
                  pole += residues.gamma[L][m][o] * derivs_around_rho(n, m);
                }
            }
        }

      std::cout << "r_delta: " << r_delta.size() << " "
                << r_delta.front().size() << "\n";
      std::cout << "derivs: " << derivs.size() << "\n";
      for(size_t oo = 0; oo < fraction.residues.size(); ++oo)
        {
          std::cout << L << " " << oo << " "
                    << fraction.residues[oo].second.size() << " "
                    << derivs.size() << " "
                    << "\n";
        }

      result[L] = restore_r_delta(fraction, r_delta, derivs);

      // for(auto &delta_fraction: result[L])
      //   {
      //     std::cout << "poly: " << L << " "
      //               << delta_fraction.polynomial << "\n";
      //     for(auto &residue: delta_fraction.residues)
      //       {
      //         std::cout << "residue: " << L << " "
      //                   << residue.first << " "
      //                   << residue.second << "\n";
      //       }
      //   }
    }

  // std::list<std::thread> threads;
  // for(size_t thread_rank = 0; thread_rank < num_threads; ++thread_rank)
  //   {
  //     Timer &thread_timer(timers.add_and_start(timer_prefix + "thread_"
  //                                              +
  //                                              std::to_string(thread_rank)));
  //     threads.emplace_back(
  //       [&](const size_t &thread_rank, Timer &timer) {
  //         for(size_t index = thread_rank; index < blocks.size();
  //             index += num_threads)
  //           {
  //             result[index] = restore_r_delta(blocks[index], r_delta,
  //             derivs);
  //           }
  //         timer.stop();
  //       },
  //       thread_rank, std::ref(thread_timer));
  //   }
  // for(auto &thread : threads)
  //   {
  //     thread.join();
  //   }
  return result;
}
