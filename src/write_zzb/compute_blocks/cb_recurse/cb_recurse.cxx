#include "../Partial_Fraction.hxx"
#include "../Matrix.hxx"
#include "../../../Timers.hxx"

#include <list>
#include <thread>

std::vector<Bigfloat> 
h_infinity(const Bigfloat &nu,
           const Bigfloat &Delta_12, const Bigfloat &Delta_34,
           const int64_t &order);

std::vector<Partial_Fraction>
h_infinity(const int64_t &L_max_recursion, const Bigfloat &nu,
           const Bigfloat &Delta_12, const Bigfloat &Delta_34,
           const int64_t &n_max,
           const std::vector<std::pair<int64_t, int64_t>> &derivs);

std::vector<Matrix<Bigfloat>>
r_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
           const int64_t &order, const Bigfloat &r_crossing);

void update_residues(const std::vector<Matrix<Bigfloat>> &matrices,
                     const std::vector<Partial_Fraction> &blocks,
                     const int64_t &order, const Bigfloat &nu,
                     const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                     const int64_t &L_max_recursion,
                     const int64_t &thread_rank, const int64_t &num_threads,
                     const std::vector<int64_t> &timings,
                     std::vector<Partial_Fraction> &new_blocks,
                     std::vector<int64_t> &new_timings, Timer &timer);

std::vector<Partial_Fraction> cb_recurse(
  const Bigfloat &r_crossing, const int64_t &order, const Bigfloat &nu,
  const Bigfloat &Delta_12, const Bigfloat &Delta_34, const int64_t &n_max,
  const int64_t &L_max, const std::vector<std::pair<int64_t, int64_t>> &derivs,
  const size_t &num_threads, const std::string &timer_prefix, Timers &timers)
{
  const int64_t L_max_recursion(L_max + order);

  std::vector<Matrix<Bigfloat>> matrices(
    r_matrices(derivs, order, r_crossing));

  {
    for(auto &coefficient: h_infinity(nu, Delta_12, Delta_34, order))
      std::cout << "coefficient: " << coefficient << "\n";
  }
  
  std::vector<Partial_Fraction> blocks(
    h_infinity(L_max_recursion, nu, Delta_12, Delta_34, n_max, derivs));

  for(auto &block:blocks)
    {
      std::cout << "block: "
                << blocks.size() << " "
                << L_max_recursion << " "
                << block.polynomial[0] << " "
                << block.polynomial[1] << " "
                << block.residues.size() << " "
                << "\n";
    }
  
  std::vector<Partial_Fraction> new_blocks(L_max_recursion + 1);
  for(int64_t L = 0; L <= L_max_recursion; ++L)
    {
      new_blocks[L].polynomial = blocks.at(L).polynomial;
    }
  std::vector<int64_t> timings(new_blocks.size(),1), new_timings(new_blocks.size());
  for(int64_t recursion_level = 0; recursion_level < order; ++recursion_level)
    {
      std::cout << "Recursion level: " << recursion_level + 1 << "/" << order
                << "\n"
                << std::flush;
      std::list<std::thread> threads;
      std::string recursion_timer_prefix(
        timer_prefix + std::to_string(recursion_level) + ".");
      for(size_t thread_rank = 0; thread_rank < num_threads; ++thread_rank)
        {
          Timer &thread_timer(timers.add_and_start(
            recursion_timer_prefix + "thread_" + std::to_string(thread_rank)));
          threads.emplace_back(update_residues, std::cref(matrices),
                               std::cref(blocks), order, std::cref(nu),
                               std::cref(Delta_12), std::cref(Delta_34),
                               L_max_recursion, thread_rank, num_threads,
                               std::cref(timings), std::ref(new_blocks),
                               std::ref(new_timings), std::ref(thread_timer));
        }
      for(auto &thread : threads)
        {
          thread.join();
        }
      std::swap(blocks, new_blocks);
      std::swap(timings, new_timings);
    }
  blocks.resize(L_max + 1);
  return blocks;
}
