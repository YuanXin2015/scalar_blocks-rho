#include "Residues.hxx"
#include "Partial_Fraction.hxx"
#include "Matrix.hxx"
#include "../Delta_Fraction.hxx"
#include "../../Timers.hxx"

#include <list>
#include <thread>

Residues cb_recurse(const Bigfloat &r_crossing, const int64_t &order,
                    const Bigfloat &nu, const Bigfloat &Delta_12,
                    const Bigfloat &Delta_34, const int64_t &n_max,
                    const int64_t &L_max,
                    const std::vector<std::pair<int64_t, int64_t>> &derivs,
                    const size_t &num_threads, const std::string &timer_prefix,
                    Timers &timers);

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

  Timer &cb_recurse_timer(timers.add_and_start(timer_prefix + "cb_recurse"));
  cb_recurse(r_crossing, order, nu, Delta_12, Delta_34, n_max, L_max, derivs,
             num_threads, timer_prefix + "cb_recurse.", timers);
  // std::vector<Partial_Fraction> blocks(cb_recurse(r_crossing, order, nu,
  //                                                 Delta_12, Delta_34, n_max,
  //                                                 L_max, derivs,
  //                                                 num_threads, timer_prefix
  //                                                 + "cb_recurse.", timers));
  cb_recurse_timer.stop();

  return std::vector<std::vector<Delta_Fraction>>();

  // Timer &r_delta_timer(timers.add_and_start(timer_prefix + "r_delta"));
  // std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>> r_delta(
  //   r_delta_matrices(derivs, r_crossing, n_max));
  // r_delta_timer.stop();

  // std::vector<std::vector<Delta_Fraction>> result(blocks.size());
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
  // return result;
}
