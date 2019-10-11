#include <iostream>
#include <vector>
#include "../Bigfloat.hxx"
#include "../write_zzb/compute_blocks/Residues.hxx"
#include "../Timers.hxx"
#include "../Dimension/Dimension.hxx"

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

std::ostream &operator<<(std::ostream &os, Dimension dim)
{
  os << "Dimension(nu=" << dim.nu << ", nu_int=" << dim.nu_int
     << ", even=" << dim.even << ")";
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

  Dimension dim1("3");
  std::cout << dim1 << std::endl;

  Dimension dim2("4");
  std::cout << dim2 << std::endl;

  Dimension dim3("4.123");
  std::cout << dim3 << std::endl;

  Dimension dim5("8.000");
  std::cout << dim5 << std::endl;

  Dimension dim4(".11");
  std::cout << dim4 << std::endl;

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