#include <iostream>
#include <vector>
#include "../Bigfloat.hxx"
#include "../write_zzb/compute_blocks/Residues.hxx"
#include "../Timers.hxx"
#include "../Dimension/Dimension.hxx"
#include "../write_zzb/compute_blocks/Matrix.hxx"
#include "../write_zzb/Delta_Fraction.hxx"
#include "../write_zzb/compute_blocks/dot.hxx"

std::vector<Bigfloat>
compute_h_infinity(const Bigfloat &nu, const Bigfloat &Delta_12,
                   const Bigfloat &Delta_34, const int64_t &order);

template <typename T1, typename T2>
std::ostream &operator<<(std::ostream &os, const std::pair<T1, T2> &p);

template <typename T>
std::ostream &operator<<(std::ostream &os, const std::vector<T> &val)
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

template <typename T1, typename T2>
std::ostream &operator<<(std::ostream &os, const std::pair<T1, T2> &p)
{
  os << "{" << p.first << ", " << p.second << "}";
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

std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
r_delta_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
                 const Bigfloat &r_crossing, const int64_t &n_max);

void fill_result_even_d(
  const std::vector<Bigfloat> &partial_polynomial, const int64_t &L_max,
  const int64_t &nu, const Residues &residues,
  const std::vector<std::pair<int64_t, int64_t>> &derivs,
  const Matrix<Bigfloat> &derivs_around_rho,
  const std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
    &r_delta,
  const size_t &num_threads, const size_t &thread_rank,
  std::vector<std::vector<Delta_Fraction>> &result, Timer &thread_timer);

int main(int argc, char *argv[])
{
  Bigfloat::default_precision(100);
  std::cout.precision(30);
  std::cout << std::fixed;

  Timers timers(true);

  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2)));
  Bigfloat Delta_12("0.1234"), Delta_34("0.5432");

  int64_t Lmax(10);
  int64_t order(20);
  int64_t n_max = 5;
  int64_t nu(2);

  std::vector<std::pair<int64_t, int64_t>> derivs;
  for(int64_t m = 0; m < 2 * n_max; ++m)
    {
      derivs.emplace_back(m, 0);
    }

  std::vector<Bigfloat> h_infinity(
    compute_h_infinity(nu, Delta_12, Delta_34, order));

  std::cout << "Running Residues" << std::endl;

  Residues residues(h_infinity, Lmax + order, order, nu, Delta_12, Delta_34, 1,
                    "", timers);

  std::cout << "Finished Residues" << std::endl;

  Matrix<Bigfloat> derivs_around_rho(2 * n_max, order + 1);
  for(size_t n = 0; n < derivs_around_rho.row_size; ++n)
    for(size_t m = n; m < derivs_around_rho.column_size; ++m)
      {
        const int64_t diff(m - n);
        derivs_around_rho(n, m)
          = (factorial(m) / factorial(diff)) * pow(r_crossing, diff);
      }
  std::vector<Bigfloat> partial_polynomial(dot(derivs_around_rho, h_infinity));

  std::vector<std::vector<Delta_Fraction>> result(Lmax + 1);

  std::cout << "starting r_delta" << std::endl;
  std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>> r_delta(
    r_delta_matrices(derivs, r_crossing, n_max));

  Timer &timer(timers.add_and_start("fill_result_even_d"));
  std::cout << "starting fill_result" << std::endl;
  fill_result_even_d(partial_polynomial, Lmax, nu, residues, derivs,
                     derivs_around_rho, r_delta, 1, 0, result, timer);

  int64_t L(5);
  int64_t n(5);
  std::cout << "constantTerm" << nu * 2 + 2 << " = " << result[L][n].polynomial
            << ";" << std::endl;
  std::cout << "singlePoles" << nu * 2 + 2 << " = " << result[L][n].residues
            << ";" << std::endl;
  std::cout << "doublePoles" << nu * 2 + 2 << " = "
            << result[L][n].double_residues << ";" << std::endl;

  // Bigfloat Delta_test("0.78273458");
  // std::vector<std::vector<Bigfloat>> coefficients(Lmax + 1);

  // for(int64_t L = 0; L <= Lmax; L++)
  //   {
  //     coefficients.at(L).resize(order + 1);
  //     for(int64_t r = 0; r <= order; r++)
  //       {
  //         coefficients.at(L).at(r)
  //           = h_val_even_d(h_infinity, residues, nu, r, L, Delta_test, 0);
  //       }
  //   }

  // std::cout << coefficients << std::endl;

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