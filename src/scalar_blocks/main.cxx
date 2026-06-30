#include "../Timers.hxx"
#include "../Nu.hxx"
#include "../parse_spin_ranges.hxx"
#include "eval_rho/rho_to_r_eta.hxx"

#include <boost/program_options.hpp>
#include <filesystem>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace po = boost::program_options;

std::vector<std::vector<std::vector<Bigfloat>>>
parse_user_poles(const std::string &user_poles_string);

void eval_rho(const std::filesystem::path &output_dir, const Nu &nu,
              const std::string &dim, const std::string &Delta_12_string,
              const std::string &Delta_34_string, const Bigfloat &Delta_12,
              const Bigfloat &Delta_34, const std::set<int64_t> &spins,
              const std::string &Delta_string, const Bigfloat &Delta,
              const std::string &coord_mode, const std::string &coord1_string,
              const std::string &coord2_string, const Bigfloat &r,
              const Bigfloat &eta, const int64_t &order,
              const size_t &num_threads, const bool &debug, Timers &timers);

void eval_rho_list(
  const std::filesystem::path &output_dir, const Nu &nu, const std::string &dim,
  const std::string &Delta_12_string, const std::string &Delta_34_string,
  const Bigfloat &Delta_12, const Bigfloat &Delta_34,
  const std::set<int64_t> &spins,
  const std::vector<std::string> &delta_strings,
  const std::vector<Bigfloat> &deltas, const std::string &coord_mode,
  const std::string &coord1_string, const std::string &coord2_string,
  const Bigfloat &r, const Bigfloat &eta, const int64_t &order,
  const size_t &num_threads, const bool &debug, Timers &timers);

void eval_rho_symbolic(
  const std::filesystem::path &output_dir, const Nu &nu, const std::string &dim,
  const std::string &Delta_12_string, const std::string &Delta_34_string,
  const Bigfloat &Delta_12, const Bigfloat &Delta_34,
  const std::set<int64_t> &spins, const std::string &coord_mode,
  const std::string &coord1_string, const std::string &coord2_string,
  const Bigfloat &r, const Bigfloat &eta, const int64_t &order,
  const size_t &num_threads, const bool &debug, Timers &timers);

void write_zzb(
  const std::filesystem::path &output_dir, const Nu &nu,
  const std::string &dim, const std::string &Delta_12_string,
  const std::string &Delta_34_string,
  const std::pair<std::set<int64_t>, int64_t> &spins, const int64_t &n_max,
  const int64_t &kept_pole_order, const int64_t &order,
  const std::vector<std::vector<std::vector<Bigfloat>>> &user_poles,
  const bool &output_ab, const bool &output_poles, const size_t &num_threads,
  const bool &debug, Timers &timers);

int main(int argc, char *argv[])
{
  try
    {
      po::options_description options("Scalar Blocks options");

      int64_t order, n_max;
      std::string spin_ranges_string;
      size_t num_threads;
      std::string Delta_12, Delta_34, dim, poles_string;
      size_t precision_base_2;
      std::filesystem::path output_directory;
      bool debug(false);
      bool output_ab(false);
      bool output_poles(false);

      // --eval-rho mode: evaluate the block at a fixed point instead of
      // producing z,zbar derivatives.  All poles are kept (no truncation).
      bool eval_rho_mode(false);
      bool eval_rho_symbolic_mode(false);
      std::string rho_string, rhobar_string, r_string, eta_string, z_string,
        zbar_string, delta_string, delta_list_string;

      options.add_options()("help,h", "Show this helpful message.");
      options.add_options()("version,v", "Show version info.");
      options.add_options()("dim", po::value<std::string>(&dim)->required(),
                            "Dimension");
      options.add_options()("order", po::value<int64_t>(&order)->required(),
                            "Depth of recursion");
      options.add_options()("max-derivs",
                            po::value<int64_t>(&n_max)->required(),
                            "Max number of derivs (n_max)");
      options.add_options()("output-ab", po::bool_switch(&output_ab),
                            "Output a,b derivatvies "
                            "instead of z,zb derivatives.");
      options.add_options()(
        "spin-ranges", po::value<std::string>(&spin_ranges_string)->required(),
        "Comma separated list of ranges of spins to compute "
        "(e.g. 12-16,22,37-49)");
      options.add_options()(
        "delta-12", po::value<std::string>(&Delta_12)->required(), "Δ₁₂");
      options.add_options()(
        "delta-34", po::value<std::string>(&Delta_34)->required(), "Δ₃₄");
      options.add_options()(
        "poles", po::value<std::string>(&poles_string)->required(),
        "Either a single number indicating the pole order to keep, or a set "
        "of user specified poles.  User specified poles are an array of "
        "arrays of arrays with dimensions "
        "[spin (L), degree (single, double, triple, etc.), pole index].  For "
        "example, the input [[[0,-1],[-2.5,-3.5]]] will use single poles for "
        "L=0 at 0 and 1, and double poles at -2.5 and -3.5.  "
        "[[],[[],[],[4.5,5.5]]] "
        "will use no poles for L=0 and triple poles for L=1 at 4.5 and 5.5.");

      options.add_options()("output-poles", po::bool_switch(&output_poles),
                            "Include shifted poles in output");
      options.add_options()("num-threads",
                            po::value<size_t>(&num_threads)->required(),
                            "Number of threads");
      options.add_options()("precision",
                            po::value<size_t>(&precision_base_2)->required(),
                            "The precision, in the number of bits, for "
                            "numbers in the computation.");
      options.add_options()(
        ",o", po::value<std::filesystem::path>(&output_directory)->required(),
        "Output directory");
      options.add_options()("debug",
                            po::value<bool>(&debug)->default_value(false),
                            "Write out debugging output.");

      options.add_options()(
        "eval-rho", po::bool_switch(&eval_rho_mode),
        "Evaluate the block at a fixed point (rho,rhobar) instead of "
        "producing z,zbar derivatives.  Requires --delta and exactly one "
        "coordinate pair {--rho,--rhobar} | {--r,--eta} | {--z,--zbar}.  All "
        "poles are kept (no truncation); --max-derivs and --poles are ignored "
        "(the number of kept poles and the radial truncation are both set by "
        "--order).");
      options.add_options()(
        "delta", po::value<std::string>(&delta_string)->default_value(""),
        "Exchanged operator dimension Delta (required in --eval-rho mode).");
      options.add_options()(
        "delta-list",
        po::value<std::string>(&delta_list_string)->default_value(""),
        "Comma-separated list of exchanged dimensions Delta to evaluate in a "
        "single run (one recursion build).  Triggers evaluation mode on its "
        "own; mutually exclusive with --delta and --eval-rho-symbolic.");
      options.add_options()(
        "eval-rho-symbolic", po::bool_switch(&eval_rho_symbolic_mode),
        "Emit the analytic-in-Delta form of the block per spin "
        "(blockConst[L], blockPoles[L] = {{pole,c1,c2},...}) instead of "
        "substituting a numeric Delta.  Triggers evaluation mode on its own; "
        "forbids --delta and --delta-list.");
      options.add_options()(
        "rho", po::value<std::string>(&rho_string)->default_value(""), "rho");
      options.add_options()(
        "rhobar", po::value<std::string>(&rhobar_string)->default_value(""),
        "rhobar");
      options.add_options()(
        "r", po::value<std::string>(&r_string)->default_value(""),
        "radial coordinate r = sqrt(rho*rhobar)");
      options.add_options()(
        "eta", po::value<std::string>(&eta_string)->default_value(""),
        "angular coordinate eta = (rho+rhobar)/(2 r) = cos(theta)");
      options.add_options()(
        "z", po::value<std::string>(&z_string)->default_value(""), "z");
      options.add_options()(
        "zbar", po::value<std::string>(&zbar_string)->default_value(""),
        "zbar");

      po::variables_map variables_map;

      po::store(po::parse_command_line(argc, argv, options), variables_map);
      if(variables_map.count("help"))
        {
          std::cout << options << '\n';
          return 0;
        }
      if(variables_map.count("version"))
        {
          std::cout << "Scalar Blocks " << SCALAR_BLOCKS_VERSION_STRING << '\n';
          return 0;
        }
      po::notify(variables_map);

      // Round up the size to work around bugs in boost::multiprecision
      const size_t precision_base_2_rounded_up(
        (((precision_base_2 - 1) / (sizeof(mp_limb_t) * 8)) + 1)
        * sizeof(mp_limb_t) * 8);
      const size_t precision_base_10(
        boost::multiprecision::detail::digits2_2_10(
          precision_base_2_rounded_up));

      boost::multiprecision::mpf_float::default_precision(precision_base_10);

      const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2)));

      std::pair<std::set<int64_t>, int64_t> spins(
        parse_spin_ranges(spin_ranges_string));

      Nu nu(dim);

      Timers timers(debug);
      Timer &total_timer(timers.add_and_start("Total"));
      int64_t kept_pole_order([&]() -> int64_t {
        try
          {
            return std::stoi(poles_string);
          }
        catch(...)
          {}
        return std::numeric_limits<int64_t>::max();
      }());
      std::vector<std::vector<std::vector<Bigfloat>>> user_poles(
        parse_user_poles(kept_pole_order != std::numeric_limits<int64_t>::max()
                           ? std::string()
                           : poles_string));

      // Evaluation mode is triggered by --eval-rho, --delta-list, or
      // --eval-rho-symbolic.  Exactly one of {--delta, --delta-list,
      // --eval-rho-symbolic} selects WHAT to evaluate.
      const bool have_delta(!delta_string.empty());
      const bool have_delta_list(!delta_list_string.empty());
      const bool have_symbolic(eval_rho_symbolic_mode);
      const bool eval_mode(eval_rho_mode || have_delta_list || have_symbolic);

      if(eval_mode)
        {
          const int num_eval_modes(static_cast<int>(have_delta)
                                   + static_cast<int>(have_delta_list)
                                   + static_cast<int>(have_symbolic));
          if(num_eval_modes == 0)
            throw std::runtime_error(
              "Evaluation mode requires exactly one of --delta, --delta-list, "
              "or --eval-rho-symbolic.");
          if(num_eval_modes > 1)
            throw std::runtime_error(
              "At most one of --delta, --delta-list, --eval-rho-symbolic may "
              "be specified.");

          // Exactly one coordinate pair, converted to (r, eta).
          const bool have_rho(!rho_string.empty() || !rhobar_string.empty());
          const bool have_reta(!r_string.empty() || !eta_string.empty());
          const bool have_z(!z_string.empty() || !zbar_string.empty());
          if(have_rho + have_reta + have_z != 1)
            throw std::runtime_error(
              "Evaluation mode requires exactly one coordinate pair: "
              "{--rho,--rhobar} | {--r,--eta} | {--z,--zbar}.");

          Bigfloat r, eta;
          std::string coord_mode, coord1, coord2;
          if(have_rho)
            {
              if(rho_string.empty() || rhobar_string.empty())
                throw std::runtime_error("Need both --rho and --rhobar.");
              const std::pair<Bigfloat, Bigfloat> re(
                r_eta_from_rho(Bigfloat(rho_string), Bigfloat(rhobar_string)));
              r = re.first;
              eta = re.second;
              coord_mode = "rho";
              coord1 = rho_string;
              coord2 = rhobar_string;
            }
          else if(have_reta)
            {
              if(r_string.empty() || eta_string.empty())
                throw std::runtime_error("Need both --r and --eta.");
              r = Bigfloat(r_string);
              eta = Bigfloat(eta_string);
              coord_mode = "reta";
              coord1 = r_string;
              coord2 = eta_string;
            }
          else
            {
              if(z_string.empty() || zbar_string.empty())
                throw std::runtime_error("Need both --z and --zbar.");
              const std::pair<Bigfloat, Bigfloat> re(r_eta_from_rho(
                rho_of_z(Bigfloat(z_string)), rho_of_z(Bigfloat(zbar_string))));
              r = re.first;
              eta = re.second;
              coord_mode = "zzbar";
              coord1 = z_string;
              coord2 = zbar_string;
            }

          if(have_symbolic)
            {
              eval_rho_symbolic(output_directory, nu, dim, Delta_12, Delta_34,
                                Bigfloat(Delta_12), Bigfloat(Delta_34),
                                spins.first, coord_mode, coord1, coord2, r, eta,
                                order, num_threads, debug, timers);
            }
          else if(have_delta_list)
            {
              // Parse the comma-separated list of base-10 Deltas, keeping the
              // original token strings for the output keys.
              std::vector<std::string> delta_strings;
              std::vector<Bigfloat> deltas;
              std::stringstream list_stream(delta_list_string);
              std::string token;
              while(std::getline(list_stream, token, ','))
                {
                  // Trim surrounding whitespace.
                  const size_t begin(token.find_first_not_of(" \t\n\r"));
                  if(begin == std::string::npos)
                    continue;
                  const size_t end(token.find_last_not_of(" \t\n\r"));
                  const std::string trimmed(token.substr(begin, end - begin + 1));
                  delta_strings.push_back(trimmed);
                  deltas.push_back(Bigfloat(trimmed));
                }
              if(deltas.empty())
                throw std::runtime_error(
                  "--delta-list did not contain any values.");

              eval_rho_list(output_directory, nu, dim, Delta_12, Delta_34,
                            Bigfloat(Delta_12), Bigfloat(Delta_34), spins.first,
                            delta_strings, deltas, coord_mode, coord1, coord2,
                            r, eta, order, num_threads, debug, timers);
            }
          else
            {
              eval_rho(output_directory, nu, dim, Delta_12, Delta_34,
                       Bigfloat(Delta_12), Bigfloat(Delta_34), spins.first,
                       delta_string, Bigfloat(delta_string), coord_mode, coord1,
                       coord2, r, eta, order, num_threads, debug, timers);
            }
        }
      else
        {
          write_zzb(output_directory, nu, dim, Delta_12, Delta_34, spins, n_max,
                    kept_pole_order, order, user_poles, output_ab, output_poles,
                    num_threads, debug, timers);
        }
      total_timer.stop();
      if(debug)
        {
          timers.write_profile(output_directory / "profile");
        }
    }
  catch(std::exception &e)
    {
      std::cout << "Error: " << e.what() << "\n";
      exit(1);
    }
  catch(...)
    {
      std::cout << "Unknown error\n";
      exit(1);
    }
}
