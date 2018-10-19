#include "Partial_Fraction.hxx"
#include "Matrix.hxx"
#include "../../mn_deriv_set.hxx"

#include <boost/math/tools/polynomial.hpp>

#include <vector>
#include <utility>

std::vector<Partial_Fraction<Bigfloat>>
cb_recurse(const Bigfloat &r_crossing, const int64_t &order,
           const Bigfloat &nu, const Bigfloat &Delta_12,
           const Bigfloat &Delta_34, const int64_t &n_max, const int64_t &L_max,
           const std::vector<std::pair<int64_t, int64_t>> &derivs);

void restore_r_delta(const Partial_Fraction<Bigfloat> &partial_fraction,
                     const std::vector<std::pair<int64_t, int64_t>> &derivs,
                     const Bigfloat &r_crossing, const int64_t &n_max);


void compute_blocks(const int64_t &L_max, const Bigfloat &nu,
                    const Bigfloat &Delta_12, const Bigfloat &Delta_34,
                    const int64_t &n_max, const int64_t &order)
{
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2)));

  std::vector<std::pair<int64_t, int64_t>> derivs(mn_deriv_set(n_max));
  for(auto &block :
        cb_recurse(r_crossing, order, nu, Delta_12, Delta_34, n_max, L_max, derivs))
    {
      restore_r_delta(block, derivs, r_crossing, n_max);
      // result.push_back(restoreR_Delta(block, derivs, rCrossing));
    }
  // return result;
}

// compile with
// mpicxx src/WriteRCTable/compute_blocks/restore_r_delta/restore_r_delta.cxx src/WriteRCTable/compute_blocks/restore_r_delta/r_delta_matrices.cxx src/WriteRCTable/compute_blocks/compute_blocks.cxx src/mn_deriv_set.cxx src/WriteRCTable/compute_blocks/cb_recurse/h_infinity.cxx src/WriteRCTable/compute_blocks/cb_recurse/cb_recurse.cxx src/WriteRCTable/compute_blocks/cb_recurse/r_matrices/r_matrices.cxx src/WriteRCTable/compute_blocks/cb_recurse/r_matrices/r_matrix.cxx -o compute_blocks -I/usr/include/trilinos -ltrilinos_teuchoscomm -ltrilinos_teuchoscore -ltrilinos_kokkoscore -lgmp

int main()
{
  // std::cout.precision(precision);

  const int64_t dim(3), order(5), n_max(6), L_max(21);
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2))), nu((dim - 2) / 2.0),
    Delta_12(0.8791), Delta_34(0.8791);

  compute_blocks(L_max, nu, Delta_12, Delta_34, n_max, order);

  // for(auto &m: r_delta_matrix(mn_deriv_set(n_max), r_crossing, n_max))
  //   std::cout << m << "\n";
  
  // auto cb(cb_recurse(r_crossing, order, nu, Delta_12, Delta_34, n_max, L_max,
  //                    mn_deriv_set(n_max)));

  // std::cout << cb.size() << " " << cb.back().polynomial.back() << " "
  //           << cb.back().residues.size() << " "
  //           << cb.back().residues.at(10).first << " "
  //           << cb.back().residues.at(10).second.at(12) << " "
  //           << "\n";

}
