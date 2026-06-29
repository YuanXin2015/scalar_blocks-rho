#include "eval_blocks_rho.hxx"
#include "../../Nu.hxx"

#include <boost/multiprecision/gmp.hpp>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>

namespace
{
  // Format a Bigfloat as a Mathematica-readable literal: boost prints the
  // exponent with 'e' (e.g. 6.7e-06), but Mathematica's reader wants '*^'
  // (6.7*^-06).  Values without an exponent are returned unchanged.
  std::string mma(const Bigfloat &x)
  {
    std::ostringstream ss;
    ss.precision(boost::multiprecision::mpf_float::default_precision());
    ss << x;
    std::string s(ss.str());
    const std::string::size_type pos(s.find('e'));
    if(pos != std::string::npos)
      s.replace(pos, 1, "*^");
    return s;
  }
}

// Top-level driver for `--eval-rho` mode: evaluate G_{Delta,L}(rho, rhobar)
// at a fixed numerical point for each requested spin, keeping all poles, and
// write the values to a Mathematica-readable file (and stdout).
void eval_rho(const std::filesystem::path &output_dir, const Nu &nu,
              const std::string &dim, const std::string &Delta_12_string,
              const std::string &Delta_34_string, const Bigfloat &Delta_12,
              const Bigfloat &Delta_34, const std::set<int64_t> &spins,
              const std::string &Delta_string, const Bigfloat &Delta,
              const std::string &coord_mode, const std::string &coord1_string,
              const std::string &coord2_string, const Bigfloat &r,
              const Bigfloat &eta, const int64_t &order,
              const size_t &num_threads, const bool &debug, Timers &timers)
{
  Timer &eval_timer(timers.add_and_start("eval_rho"));
  std::vector<std::pair<int64_t, Bigfloat>> values(
    eval_blocks_rho(nu, Delta_12, Delta_34, r, eta, Delta, spins, order,
                    num_threads, "eval_rho.", timers));
  eval_timer.stop();

  create_directories(output_dir);

  std::stringstream name;
  name << "blockValues-d" << dim << "-delta12-" << Delta_12_string
       << "-delta34-" << Delta_34_string << "-Delta-" << Delta_string << "-"
       << coord_mode << "-" << coord1_string << "-" << coord2_string << "-order"
       << order << ".m";
  const std::filesystem::path outpath(output_dir / name.str());

  const std::streamsize prec(
    boost::multiprecision::mpf_float::default_precision());

  std::ofstream outfile(outpath);
  outfile.precision(prec);
  outfile << "(* scalar_blocks rho/rhobar block evaluation. "
          << "All poles kept (no truncation). *)\n";
  outfile << "{\n";
  outfile << " metadata -> {dim -> \"" << dim << "\", delta12 -> \""
          << Delta_12_string << "\", delta34 -> \"" << Delta_34_string
          << "\", Delta -> \"" << Delta_string << "\", coordMode -> \""
          << coord_mode << "\", coord1 -> \"" << coord1_string
          << "\", coord2 -> \"" << coord2_string << "\", order -> " << order
          << ",\n             r -> " << mma(r) << ", eta -> " << mma(eta)
          << "},\n";
  for(size_t i = 0; i < values.size(); ++i)
    {
      outfile << " blockValue[" << values[i].first << "] -> "
              << mma(values[i].second);
      outfile << (i + 1 == values.size() ? "\n" : ",\n");
    }
  outfile << "}\n";

  if(debug)
    std::cout << "Wrote: " << outpath.string() << "\n";

  std::cout.precision(prec);
  std::cout << "# rho/rhobar block values (d=" << dim << ", Delta="
            << Delta_string << ", " << coord_mode << "=" << coord1_string << ","
            << coord2_string << ", order=" << order << ")\n";
  for(const auto &lv : values)
    std::cout << "blockValue[" << lv.first << "] = " << lv.second << "\n";
}
