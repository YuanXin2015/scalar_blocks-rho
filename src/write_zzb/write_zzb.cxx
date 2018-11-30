#include "Delta_Fraction.hxx"
#include "../mn_deriv_set.hxx"
#include "../Timers.hxx"

#include <boost/filesystem.hpp>

std::vector<std::vector<Delta_Fraction>>
compute_blocks(const std::vector<std::pair<int64_t, int64_t>> &derivs,
               const int64_t &L_max, const Bigfloat &nu,
               const Bigfloat &Delta_12, const Bigfloat &Delta_34,
               const int64_t &n_max, const int64_t &order,
               const size_t &num_threads, const std::string &timer_prefix,
               Timers &timers);

std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
shift_blocks(const std::vector<std::vector<Delta_Fraction>> &blocks,
             const Bigfloat &nu, const int64_t &kept_pole_order,
             const size_t &num_threads, const std::string &timer_prefix,
             Timers &timers);

std::vector<Bigfloat> a_deriv_coefficients(const int64_t &n);

std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
compute_ab_derivs(
  const int64_t &dim, const Bigfloat &Delta_12, const Bigfloat &Delta_34,
  const int64_t &n_max, const boost::math::tools::polynomial<Bigfloat> &lambda,
  const std::vector<boost::math::tools::polynomial<Bigfloat>> &a_derivs);

std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
compute_zzb_derivs(
  const std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
    &ab_derivs,
  const int64_t &n_max);

void write_zzb(const boost::filesystem::path &directory, const int64_t &dim,
               const std::string &Delta_12_string,
               const std::string &Delta_34_string, const int64_t &max_spin,
               const int64_t &n_max,
               const std::vector<int64_t> &kept_pole_orders,
               const int64_t &order, const size_t &num_threads, Timers &timers)
{
  const Bigfloat nu((dim - 2) / 2.0);
  std::vector<std::pair<int64_t, int64_t>> derivs(mn_deriv_set(n_max));
  Timer &compute_blocks_timer(timers.add_and_start("compute_blocks"));
  const Bigfloat Delta_12(Delta_12_string), Delta_34(Delta_34_string);
  std::vector<std::vector<Delta_Fraction>> blocks(
    compute_blocks(derivs, max_spin, nu, Delta_12, Delta_34, n_max, order,
                   num_threads, "compute_blocks.", timers));
  compute_blocks_timer.stop();

  boost::filesystem::path nmax_dir(directory
                                   / ("nmax" + std::to_string(n_max)));
  create_directories(nmax_dir);

  for(auto &kept_pole_order : kept_pole_orders)
    {
      const std::string kept_pole_timer_name(
        "kept_pole_" + std::to_string(kept_pole_order));
      Timer &kept_pole_timer(timers.add_and_start(kept_pole_timer_name));

      const std::string shift_timer_name(kept_pole_timer_name + ".shift");
      Timer &shift_timer(timers.add_and_start(shift_timer_name));
      std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
        shifted_blocks(shift_blocks(blocks, nu, kept_pole_order, num_threads,
                                    shift_timer_name + ".", timers));
      shift_timer.stop();

      for(size_t L=0; L<shifted_blocks.size(); ++L)
        for(size_t deriv=0; deriv<shifted_blocks[L].size(); ++deriv)
          for(size_t order=0; order<shifted_blocks[L][deriv].size(); ++order)
            {
              std::cout << "shifted: "
                        << L << " "
                        << deriv << " "
                        << order << " "
                        << shifted_blocks[L][deriv][order] << "\n";
            }
      
      for(int64_t L = 1; L <= max_spin; ++L)
        {
          std::stringstream ss;
          ss << "/zzbDerivTable-d" << dim << "-delta12-" << Delta_12_string
             << "-delta34-" << Delta_34_string << "-L" << L << "-nmax" << n_max
             << "-keptPoleOrder" << kept_pole_order << "-order" << order
             << ".m";
          boost::filesystem::ofstream outfile(nmax_dir / ss.str());
          std::cout << "Writing: " << (nmax_dir / ss.str()).string() << "\n";
          outfile.precision(precision);
          outfile << "{";

          std::vector<boost::math::tools::polynomial<Bigfloat>> a_derivs(
            2 * n_max, {0});
          for(size_t n = 0; n < a_derivs.size(); ++n)
            {
              std::vector<Bigfloat> coefficients(a_deriv_coefficients(n));

              for(size_t c = 0; c < coefficients.size(); ++c)
                std::cout << "coeff: " << n << " " << c << " "
                          << coefficients[c] << "\n";

              boost::math::tools::polynomial<Bigfloat> &a_deriv(
                a_derivs.at(n));
              for(size_t r_deriv = 0; r_deriv < coefficients.size(); ++r_deriv)
                {
                  std::cout << "shifted: " << shifted_blocks.at(L).at(r_deriv).degree()
                            << " "
                            << "\n";
                  a_deriv += shifted_blocks.at(L).at(r_deriv)
                             * coefficients.at(r_deriv);
                }
            }

          const boost::math::tools::polynomial<Bigfloat> x({0, 1});
          const boost::math::tools::polynomial<Bigfloat> lambda(
            L * (-2 + dim + L) + (-2 + L + x) * (-2 + dim + L + x));

          std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
            ab_derivs(compute_ab_derivs(dim, Delta_12, Delta_34, n_max, lambda,
                                        a_derivs));

          std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
            zzb_derivs(compute_zzb_derivs(ab_derivs, n_max));

          for(size_t z = 0; z < zzb_derivs.size(); ++z)
            {
              for(size_t zb = 0; zb < zzb_derivs.at(z).size(); ++zb)
                {
                  outfile << "zzbDeriv[" << z << "," << zb << "] -> ";

                  for(size_t power = 0; power < zzb_derivs.at(z).at(zb).size();
                      ++power)
                    {
                      outfile << zzb_derivs.at(z).at(zb)[power];
                      if(power != 0)
                        {
                          outfile << "*x^" << power;
                        }
                      if(power + 1 != zzb_derivs.at(z).at(zb).size())
                        {
                          outfile << "\n   + ";
                        }
                    }
                  if(zb + 1 != zzb_derivs.at(z).size())
                    {
                      outfile << ",\n ";
                    }
                }
              if(z + 1 != zzb_derivs.size())
                {
                  outfile << ",\n ";
                }
              else
                {
                  outfile << "}\n";
                }
            }
        }
      kept_pole_timer.stop();
    }
}
