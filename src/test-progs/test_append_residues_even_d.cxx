#include <iostream>
#include <vector>
#include "../Bigfloat.hxx"
#include "../write_zzb/compute_blocks/Residues.hxx"
#include "../Timers.hxx"

std::vector<Bigfloat>
compute_h_infinity(const Bigfloat &nu, const Bigfloat &Delta_12,
                   const Bigfloat &Delta_34, const int64_t &order);

template <typename T>
std::ostream &operator<<(std::ostream &os, std::vector<T> val)
{
  os << "{";
  for(size_t a = 0; a + 1 < val.size(); ++a)
    {
      os << val.at(a) << ",";
    }
  if(val.size() > 0)
    {
      os << val.at(val.size() - 1);
    }
  os << "}";
  return os;
}

Bigfloat
h_val_even_d(const std::vector<Bigfloat> &h_infinity, const Residues &residues,
             const int64_t &nu, const int64_t &recursion_level,
             const int64_t &rL, const Bigfloat &rDelta, const int64_t &rShift);

int main(int argc, char *argv[])
{
  Bigfloat::default_precision(100);
  std::cout.precision(15);
  std::cout << std::fixed;

  Timers timers(true);

  Bigfloat Delta_12("0.1234"), Delta_34("0.5432");

  // std::cout << h_infinity << std::endl;

  int64_t Lmax(10);
  int64_t order(20);
  int64_t nu(2);

  std::vector<Bigfloat> h_infinity(
    compute_h_infinity(nu, Delta_12, Delta_34, 60));

  std::cout << "Running Residues" << std::endl;

  Residues residues(h_infinity, Lmax + order, order, nu, Delta_12, Delta_34, 1,
                    "", timers);

  std::cout << "Finished Residues" << std::endl;

  Bigfloat Delta_test("0.78273458");
  std::vector<std::vector<Bigfloat>> coefficients(Lmax + 1);

  for(int64_t L = 0; L <= Lmax; L++)
  {
    coefficients.at(L).resize(order+1);
    for(int64_t r = 0; r <= order; r++)
      {
        coefficients.at(L).at(r)
          = h_val_even_d(h_infinity, residues, nu, r, L, Delta_test, 0);
      }
  }

  std::cout << coefficients << std::endl;

  // std::cout << residues.alpha << std::endl;
  // std::cout << residues.alpha2 << std::endl;
  // std::cout << residues.beta << std::endl;
  // std::cout << residues.gamma << std::endl;

  // std::cin.get();

  // Lmax = 20;
  // order = 60;
  // nu = 1;

  // Residues residues2(h_infinity, Lmax + order, order, nu, Delta_12,
  // Delta_34, 4,
  //                   "", timers);

  // std::cin.get();

  // Lmax = 20;
  // order = 60;
  // nu = 3;

  // Residues residues3(h_infinity, Lmax + order, order, nu, Delta_12,
  // Delta_34, 4,
  //                   "", timers);

  return 0;
}

/*

// Use the below code to generate r-series for h of even-d conformal blocks
// Last time I ran it, I tested blocks for d=2,4,6

int main(int argc, char *argv[])
{
  Bigfloat::default_precision(100);
  std::cout.precision(15);
  std::cout << std::fixed;

  Timers timers(true);

  Bigfloat Delta_12("0.1234"), Delta_34("0.5432");

  int64_t Lmax(10);
  int64_t order(20);
  int64_t nu(2);

  std::vector<Bigfloat> h_infinity(
    compute_h_infinity(nu, Delta_12, Delta_34, 60));

  std::cout << "Running Residues" << std::endl;

  Residues residues(h_infinity, Lmax + order, order, nu, Delta_12, Delta_34, 1,
                    "", timers);

  std::cout << "Finished Residues" << std::endl;

  Bigfloat Delta_test("0.78273458");
  std::vector<std::vector<Bigfloat>> coefficients(Lmax + 1);

  for(int64_t L = 0; L <= Lmax; L++)
  {
    coefficients.at(L).resize(order+1);
    for(int64_t r = 0; r <= order; r++)
      {
        coefficients.at(L).at(r)
          = h_val_even_d(h_infinity, residues, nu, r, L, Delta_test, 0);
      }
  }

  std::cout << coefficients << std::endl;

  return 0;
} */