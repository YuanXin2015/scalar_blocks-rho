#include "Delta_Fraction.hxx"

#include <boost/filesystem.hpp>

std::vector<std::vector<Delta_Fraction>>
compute_blocks(const int64_t &L_max, const Bigfloat &nu,
               const Bigfloat &Delta_12, const Bigfloat &Delta_34,
               const int64_t &n_max, const int64_t &order);

void write_rc_table(const boost::filesystem::path &directory, const int64_t &dim,
                    const std::string &Delta_12, const std::string &Delta_34,
                    const int64_t &L_max, const int64_t &n_max,
                    const std::vector<int64_t> &kept_pole_orders,
                    const int64_t &order)
{
  const Bigfloat nu((dim - 2) / 2.0);
  auto blocks(
              compute_blocks(L_max, nu, Bigfloat(Delta_12), Bigfloat(Delta_34), n_max, order));
  for(auto &kept_pole_order: kept_pole_orders)
    {
      // std::vector<std::vector<Delta_Fraction>>
      //   shifted_block_polynomials(shift_blocks(blocks,nu,kept_pole_order));

      std::stringstream ss;
      ss << "rcDerivTable-d"
         << dim
         << "-delta12-"
         << Delta_12
         << "-delta34-"
         << Delta_34
         << "-Lmax"
         << L_max
         << "-nmax"
         << n_max
         << "-keptPoleOrder"
         << kept_pole_order
         << "-order"
         << order
         << ".m";
      boost::filesystem::path filename(directory / ss.str());
    }
}


// compile with
// mpicxx src/write_rc_table/write_rc_table.cxx src/write_rc_table/compute_blocks/restore_r_delta/restore_r_delta.cxx src/write_rc_table/compute_blocks/restore_r_delta/r_delta_matrices.cxx src/write_rc_table/compute_blocks/compute_blocks.cxx src/mn_deriv_set.cxx src/write_rc_table/compute_blocks/cb_recurse/h_infinity.cxx src/write_rc_table/compute_blocks/cb_recurse/cb_recurse.cxx src/write_rc_table/compute_blocks/cb_recurse/r_matrices/r_matrices.cxx src/write_rc_table/compute_blocks/cb_recurse/r_matrices/r_matrix.cxx -o write_rc_blocks -I/usr/include/trilinos -ltrilinos_teuchoscomm -ltrilinos_teuchoscore -ltrilinos_kokkoscore -lgmp

int main()
{
  // std::cout.precision(precision);

  const int64_t dim(3), order(5), n_max(6), L_max(21);
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2))), nu((dim - 2) / 2.0);
    

  const std::string Delta_12("0.8791"), Delta_34("0.8791");
  boost::filesystem::path directory;
  std::vector<int64_t> kept_pole_orders({6});

  write_rc_table(directory, dim,
                 Delta_12, Delta_34,
                 L_max, n_max,
                 kept_pole_orders,
                 order);
 
  // for(auto &block :
  //     compute_blocks(L_max, nu, Delta_12, Delta_34, n_max, order))
  //   {
  //     std::cout << block[21].polynomial << " " << block[21].residues[3].first
  //               << " " << block[21].residues[3].second << " "
  //               << "\n";
  //   }
}
