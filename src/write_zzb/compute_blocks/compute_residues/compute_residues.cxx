#include "../Residues.hxx"
#include "../Partial_Fraction.hxx"
#include "../Matrix.hxx"
#include "../../../Timers.hxx"

#include <list>
#include <thread>

std::vector<Bigfloat>
compute_h_infinity(const Bigfloat &nu, const Bigfloat &Delta_12,
                   const Bigfloat &Delta_34, const int64_t &order);

std::vector<Matrix<Bigfloat>>
r_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
           const int64_t &order, const Bigfloat &r_crossing);

void update_residues(const std::vector<Bigfloat> &h_infinity,
                     const int64_t &order, const Bigfloat &nu,
                     const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                     const int64_t &L_max_recursion,
                     const int64_t &recursion_level, Residues &residues);

Residues compute_residues(const Bigfloat &r_crossing, const int64_t &order,
                    const Bigfloat &nu, const Bigfloat &Delta_12,
                    const Bigfloat &Delta_34, const int64_t &n_max,
                    const int64_t &L_max,
                    const std::vector<std::pair<int64_t, int64_t>> &derivs,
                    const size_t &num_threads, const std::string &timer_prefix,
                    Timers &timers)
{
  const int64_t L_max_recursion(L_max + order);

  std::vector<Bigfloat> h_infinity(
    compute_h_infinity(nu, Delta_12, Delta_34, order));
  Residues residues(L_max_recursion, order);

  for(int64_t recursion_level = 1; recursion_level <= order; ++recursion_level)
    {
      std::cout << "Recursion level: " << recursion_level << "/" << order
                << "\n"
                << std::flush;
      update_residues(h_infinity, order, nu, Delta_12, Delta_34,
                      L_max_recursion, recursion_level, residues);
    }
  return residues;
}
