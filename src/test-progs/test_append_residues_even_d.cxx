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
  os << "[";
  for(size_t a = 0; a + 1 < val.size(); ++a)
    {
      os << val.at(a) << ",";
    }
  if(val.size() > 0)
    {
      os << val.at(val.size() - 1);
    }
  os << "]";
  return os;
}

int main(int argc, char *argv[])
{
  Bigfloat::default_precision(100);
  std::cout.precision(5);
  std::cout << std::fixed;

  Timers timers(true);

  Bigfloat Delta_12("0.1234"), Delta_34("0.5432");

  std::vector<Bigfloat> h_infinity(
    compute_h_infinity(1, Delta_12, Delta_34, 10));

  std::cout << h_infinity << std::endl;

  int64_t Lmax(5);
  int64_t order(5);
  int64_t nu(1);

  std::cout << "Running Residues" << std::endl;

  Residues residues(h_infinity, Lmax + order, order, nu, Delta_12, Delta_34, 1,
                    "", timers);

  std::cout << "Finished Residues" << std::endl;

  std::cout << residues.alpha << std::endl;
  std::cout << residues.alpha2 << std::endl;
  std::cout << residues.beta << std::endl;
  std::cout << residues.gamma << std::endl;

  return 0;
}
