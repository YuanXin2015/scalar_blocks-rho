#include "../Partial_Fraction.hxx"
#include "../Matrix.hxx"

#include <thread>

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
                     std::vector<Partial_Fraction> &new_blocks);

std::vector<Partial_Fraction>
cb_recurse(const Bigfloat &r_crossing, const int64_t &order,
           const Bigfloat &nu, const Bigfloat &Delta_12,
           const Bigfloat &Delta_34, const int64_t &n_max,
           const int64_t &L_max,
           const std::vector<std::pair<int64_t, int64_t>> &derivs)
{
  const int64_t L_max_recursion(L_max + order);

  std::vector<Matrix<Bigfloat>> matrices(
    r_matrices(derivs, order, r_crossing));

  std::vector<Partial_Fraction> blocks(
    h_infinity(L_max_recursion, nu, Delta_12, Delta_34, n_max, derivs));

  std::vector<Partial_Fraction> new_blocks(L_max_recursion + 1);
  for(int64_t L = 0; L <= L_max_recursion; ++L)
    {
      new_blocks[L].polynomial = blocks.at(L).polynomial;
    }
  for(int64_t recursion_level = 0; recursion_level < order; ++recursion_level)
    {
      std::cout << "Recursion level: " << recursion_level << "/" << order - 1
                << "\n"
                << std::flush;
      const size_t num_threads(4);
      std::vector<std::thread> threads;
      for(size_t thread_rank = 0; thread_rank < num_threads; ++thread_rank)
        {
          threads.emplace_back(update_residues, matrices, blocks, order, nu,
                               Delta_12, Delta_34, L_max_recursion,
                               thread_rank, num_threads, std::ref(new_blocks));
        }
      for(auto &thread : threads)
        {
          thread.join();
        }
      std::swap(blocks, new_blocks);
    }
  std::cout << "\n";
  blocks.resize(L_max + 1);
  return blocks;
}
