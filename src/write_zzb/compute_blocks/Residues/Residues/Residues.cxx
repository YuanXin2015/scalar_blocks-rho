#include "../../Residues.hxx"
#include "../../Partial_Fraction.hxx"

#include <list>
#include <thread>

std::vector<Bigfloat>
compute_h_infinity(const Bigfloat &nu, const Bigfloat &Delta_12,
                   const Bigfloat &Delta_34, const int64_t &order);

void append_residues(const std::vector<Bigfloat> &h_infinity,
                     const int64_t &order, const Bigfloat &nu,
                     const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                     const int64_t &L_max_recursion,
                     const int64_t &recursion_level, Residues &residues);

Residues::Residues(const int64_t &L_max_recursion, const int64_t &order,
                   const Bigfloat &nu, const Bigfloat &Delta_12,
                   const Bigfloat &Delta_34)
    : alpha(L_max_recursion + 1), beta(L_max_recursion + 1),
      gamma(L_max_recursion + 1)
{
  for(size_t L = 0; L < alpha.size(); ++L)
    {
      alpha[L].resize(order + 1);
      beta[L].resize(order + 1);
      gamma[L].resize(order + 1);

      // Set residues to zero at recursion_level==0
      const size_t max_pole_order(
        std::min(order, int64_t(L_max_recursion - L)));
      alpha[L][0].resize(max_pole_order, 0);
      beta[L][0].resize(max_pole_order / 2, 0);
      gamma[L][0].resize(std::min(max_pole_order, L), 0);
    }

  std::vector<Bigfloat> h_infinity(
    compute_h_infinity(nu, Delta_12, Delta_34, order));

  for(int64_t recursion_level = 1; recursion_level <= order; ++recursion_level)
    {
      std::cout << "Recursion level: " << recursion_level << "/" << order
                << "\n"
                << std::flush;
      append_residues(h_infinity, order, nu, Delta_12, Delta_34,
                      L_max_recursion, recursion_level, *this);
    }

  std::cout.precision(200);
  for(size_t L=0; L<alpha.size(); ++L)
    for(size_t r=0; r<alpha[L].size(); ++r)
      {
        size_t oo(0);
        for(auto &a: alpha[L][r])
          {
            std::cout << "residue: " << L << " " << r << " " << oo << " "
                      << a << "\n";
            ++oo;
          }
        for(auto &a: beta[L][r])
          {
            std::cout << "residue: " << L << " " << r << " " << oo << " "
                      << a << "\n";
            ++oo;
          }
        for(auto &a: gamma[L][r])
          {
            std::cout << "residue: " << L << " " << r << " " << oo << " "
                      << a << "\n";
            ++oo;
          }
      }
  std::cout << std::flush;
  exit(0);
}
