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

Residues cb_recurse(const Bigfloat &r_crossing, const int64_t &order,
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

  std::cout.precision(200);
  for(size_t L=0; L<residues.alpha.size(); ++L)
    for(size_t r=0; r<residues.alpha[L].size(); ++r)
      {
        size_t oo(0);
        for(size_t o=0; o<residues.alpha[L][r].size(); ++o, ++oo)
          std::cout << "residue: " << L << " " << r << " " << oo << " "
                    << residues.alpha[L][r][o]
                    << "\n";

        for(size_t o=0; o<residues.beta[L][r].size(); ++o, ++oo)
          std::cout << "residue: " << L << " " << r << " " << oo << " "
                    << residues.beta[L][r][o]
                    << "\n";

        for(size_t o=0; o<residues.gamma[L][r].size(); ++o, ++oo)
          std::cout << "residue: " << L << " " << r << " " << oo << " "
                    << residues.gamma[L][r][o]
                    << "\n";
      }
  return residues;
}
