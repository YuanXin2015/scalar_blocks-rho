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

std::vector<Bigfloat> alpha_series(const int64_t &p, const int64_t &order);


void write_zzb(const boost::filesystem::path &directory,
               const int64_t &dim, const std::string &Delta_12,
               const std::string &Delta_34, const int64_t &max_spin,
               const int64_t &n_max,
               const std::vector<int64_t> &kept_pole_orders,
               const int64_t &order, const size_t &num_threads,
               Timers &timers)
{
  const Bigfloat nu((dim - 2) / 2.0);
  std::vector<std::pair<int64_t, int64_t>> derivs(mn_deriv_set(n_max));
  Timer &compute_blocks_timer(timers.add_and_start("compute_blocks"));
  std::vector<std::vector<Delta_Fraction>> blocks(
    compute_blocks(derivs, max_spin, nu, Bigfloat(Delta_12), Bigfloat(Delta_34),
                   n_max, order, num_threads, "compute_blocks.", timers));
  compute_blocks_timer.stop();

  std::vector<Bigfloat> alpha(alpha_series(3,3));
  std::cout.precision(precision);
  for(auto &a: alpha)
    std::cout << a << "\n";

  /// casimir_rules();

  boost::filesystem::path nmax_dir(directory / ("nmax" + std::to_string(n_max)));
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

      for(int64_t L=1; L<=max_spin; ++L)
        {
          std::stringstream ss;
          ss << "/zzbDerivTable-d" << dim << "-delta12-" << Delta_12 << "-delta34-"
             << Delta_34 << "-L" << L << "-nmax" << n_max
             << "-keptPoleOrder" << kept_pole_order << "-order" << order << ".m";
          boost::filesystem::ofstream outfile(nmax_dir / ss.str());
          outfile.precision(precision);
          outfile << "{";

          // const int64_t lambda(L*(-2+dim+L)+(-2+L+x)*(-2+dim+L+x));
          
          // size_t deriv_index(0);
          // for(auto &deriv : derivs)
          //   {
          //     outfile << "zzbDeriv[" << deriv.first << "," << deriv.second
          //             << "] -> ";
          //     for(size_t power = 0; power < block[deriv_index].size(); ++power)
          //       {
          //         outfile << block[deriv_index][power];
          //         if(power != 0)
          //           {
          //             outfile << "*x^" << power;
          //           }
          //         if(power + 1 != block[deriv_index].size())
          //           {
          //             outfile << " + ";
          //           }
          //       }
          //     ++deriv_index;
          //     if(deriv_index != derivs.size())
          //       {
          //         outfile << ",\n  ";
          //       }
          //   }
          // outfile << "}";
        }
      kept_pole_timer.stop();
    }
}
