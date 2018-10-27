#include "Delta_Fraction.hxx"
#include "../mn_deriv_set.hxx"

#include <boost/filesystem.hpp>

std::vector<std::vector<Delta_Fraction>>
compute_blocks(const std::vector<std::pair<int64_t, int64_t>> &derivs,
               const int64_t &L_max, const Bigfloat &nu,
               const Bigfloat &Delta_12, const Bigfloat &Delta_34,
               const int64_t &n_max, const int64_t &order);

std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
shift_blocks(const std::vector<std::vector<Delta_Fraction>> &blocks,
             const Bigfloat &nu, const int64_t &kept_pole_order);

void write_rc_table(const boost::filesystem::path &directory,
                    const int64_t &dim, const std::string &Delta_12,
                    const std::string &Delta_34, const int64_t &L_max,
                    const int64_t &n_max,
                    const std::vector<int64_t> &kept_pole_orders,
                    const int64_t &order)
{
  const Bigfloat nu((dim - 2) / 2.0);
  std::vector<std::pair<int64_t, int64_t>> derivs(mn_deriv_set(n_max));
  std::vector<std::vector<Delta_Fraction>> blocks(compute_blocks(
    derivs, L_max, nu, Bigfloat(Delta_12), Bigfloat(Delta_34), n_max, order));
  for(auto &kept_pole_order : kept_pole_orders)
    {
      std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
        shifted_blocks(shift_blocks(blocks, nu, kept_pole_order));

      std::stringstream ss;
      ss << "rcDerivTable-d" << dim << "-delta12-" << Delta_12 << "-delta34-"
         << Delta_34 << "-Lmax" << L_max << "-nmax" << n_max
         << "-keptPoleOrder" << kept_pole_order << "-order" << order << ".m";
      boost::filesystem::ofstream outfile(directory / ss.str());
      outfile.precision(precision);
      outfile << "{";

      size_t index(0);
      for(auto &block : shifted_blocks)
        {
          outfile << "{";

          size_t deriv_index(0);
          for(auto &deriv : derivs)
            {
              outfile << "rcDeriv[" << deriv.first << "," << deriv.second
                      << "] -> ";
              for(size_t power = 0; power < block[deriv_index].size(); ++power)
                {
                  outfile << block[deriv_index][power];
                  if(power != 0)
                    {
                      outfile << "*x^" << power;
                    }
                  if(power + 1 != block[deriv_index].size())
                    {
                      outfile << " + ";
                    }
                }
              ++deriv_index;
              if(deriv_index != derivs.size())
                {
                  outfile << ",\n  ";
                }
            }
          outfile << "}";
          ++index;
          if(index != shifted_blocks.size())
            {
              outfile << ",\n  ";
            }
        }
      outfile << "}";
    }
}

int main()
{
  // std::cout.precision(precision);

  const int64_t dim(3), order(5), n_max(6), L_max(21);
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2))), nu((dim - 2) / 2.0);

  const std::string Delta_12("0.8791"), Delta_34("0.8791");
  boost::filesystem::path directory("tests/output_new");
  std::vector<int64_t> kept_pole_orders({6});

  write_rc_table(directory, dim, Delta_12, Delta_34, L_max, n_max,
                 kept_pole_orders, order);

  // for(auto &block :
  //     compute_blocks(L_max, nu, Delta_12, Delta_34, n_max, order))
  //   {
  //     std::cout << block[21].polynomial << " " << block[21].residues[3].first
  //               << " " << block[21].residues[3].second << " "
  //               << "\n";
  //   }
}
