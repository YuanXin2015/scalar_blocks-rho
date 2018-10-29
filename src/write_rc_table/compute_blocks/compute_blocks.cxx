#include "Partial_Fraction.hxx"
#include "Matrix.hxx"
#include "../Delta_Fraction.hxx"

#include <thread>

std::vector<Partial_Fraction>
cb_recurse(const Bigfloat &r_crossing, const int64_t &order,
           const Bigfloat &nu, const Bigfloat &Delta_12,
           const Bigfloat &Delta_34, const int64_t &n_max,
           const int64_t &L_max,
           const std::vector<std::pair<int64_t, int64_t>> &derivs,
           const size_t &num_threads);

std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
r_delta_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
                 const Bigfloat &r_crossing, const int64_t &n_max);

std::vector<Delta_Fraction> restore_r_delta(
  const Partial_Fraction &partial_fraction,
  const std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
    &r_delta,
  const std::vector<std::pair<int64_t, int64_t>> &derivs);

namespace
{
  void restore_r_delta_threads(
    const std::vector<Partial_Fraction> &blocks,
    const std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
      &r_delta,
    const std::vector<std::pair<int64_t, int64_t>> &derivs,
    const size_t &thread_rank, const size_t &num_threads,
    std::vector<std::vector<Delta_Fraction>> &result)
  {
    for(size_t index = thread_rank; index < blocks.size();
        index += num_threads)
      {
        result[index] = restore_r_delta(blocks[index], r_delta, derivs);
      }
  }
}

std::vector<std::vector<Delta_Fraction>>
compute_blocks(const std::vector<std::pair<int64_t, int64_t>> &derivs,
               const int64_t &L_max, const Bigfloat &nu,
               const Bigfloat &Delta_12, const Bigfloat &Delta_34,
               const int64_t &n_max, const int64_t &order,
               const size_t &num_threads)
{
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2)));

  std::vector<Partial_Fraction> blocks(cb_recurse(r_crossing, order, nu,
                                                  Delta_12, Delta_34, n_max,
                                                  L_max, derivs, num_threads));

  std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>> r_delta(
    r_delta_matrices(derivs, r_crossing, n_max));

  std::vector<std::vector<Delta_Fraction>> result(blocks.size());
  std::vector<std::thread> threads;
  for(size_t thread_rank = 0; thread_rank < num_threads; ++thread_rank)
    {
      threads.emplace_back(restore_r_delta_threads, blocks, r_delta, derivs,
                           thread_rank, num_threads, std::ref(result));
    }
  for(auto &thread : threads)
    {
      thread.join();
    }
  return result;
}
