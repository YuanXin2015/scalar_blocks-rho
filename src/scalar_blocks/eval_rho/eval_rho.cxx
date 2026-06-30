#include "eval_blocks_rho.hxx"
#include "eval_blocks_rho_symbolic.hxx"
#include "../../Nu.hxx"

#include <boost/multiprecision/gmp.hpp>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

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
  // Single-Delta path: a 1-element Deltas vector (single == list).
  const std::vector<std::tuple<Bigfloat, int64_t, Bigfloat>> values(
    eval_blocks_rho(nu, Delta_12, Delta_34, r, eta,
                    std::vector<Bigfloat>{Delta}, spins, order, num_threads,
                    "eval_rho.", timers));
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
      outfile << " blockValue[" << std::get<1>(values[i]) << "] -> "
              << mma(std::get<2>(values[i]));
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
    std::cout << "blockValue[" << std::get<1>(lv) << "] = " << std::get<2>(lv)
              << "\n";
}

// `--delta-list` driver: evaluate at many Delta in one run (one recursion
// build).  Output keyed blockValue[<deltaString>, <L>].
void eval_rho_list(
  const std::filesystem::path &output_dir, const Nu &nu, const std::string &dim,
  const std::string &Delta_12_string, const std::string &Delta_34_string,
  const Bigfloat &Delta_12, const Bigfloat &Delta_34,
  const std::set<int64_t> &spins,
  const std::vector<std::string> &delta_strings,
  const std::vector<Bigfloat> &deltas, const std::string &coord_mode,
  const std::string &coord1_string, const std::string &coord2_string,
  const Bigfloat &r, const Bigfloat &eta, const int64_t &order,
  const size_t &num_threads, const bool &debug, Timers &timers)
{
  Timer &eval_timer(timers.add_and_start("eval_rho_list"));
  const std::vector<std::tuple<Bigfloat, int64_t, Bigfloat>> values(
    eval_blocks_rho(nu, Delta_12, Delta_34, r, eta, deltas, spins, order,
                    num_threads, "eval_rho_list.", timers));
  eval_timer.stop();

  create_directories(output_dir);

  std::stringstream name;
  name << "blockValues-d" << dim << "-delta12-" << Delta_12_string
       << "-delta34-" << Delta_34_string << "-deltalist-" << coord_mode << "-"
       << coord1_string << "-" << coord2_string << "-order" << order << ".m";
  const std::filesystem::path outpath(output_dir / name.str());

  const std::streamsize prec(
    boost::multiprecision::mpf_float::default_precision());

  // values is Delta-major / spin-minor, in the same order as (deltas, spins);
  // map each Delta value to its original CLI string for the key.
  std::ofstream outfile(outpath);
  outfile.precision(prec);
  outfile << "(* scalar_blocks rho/rhobar block evaluation (delta list). "
          << "All poles kept. *)\n";
  outfile << "{\n";
  outfile << " metadata -> {dim -> \"" << dim << "\", delta12 -> \""
          << Delta_12_string << "\", delta34 -> \"" << Delta_34_string
          << "\", coordMode -> \"" << coord_mode << "\", coord1 -> \""
          << coord1_string << "\", coord2 -> \"" << coord2_string
          << "\", order -> " << order << ",\n             r -> " << mma(r)
          << ", eta -> " << mma(eta) << "},\n";
  for(size_t i = 0; i < values.size(); ++i)
    {
      // Delta-major / spin-minor: delta string index is i / spins.size().
      const std::string &dstr(delta_strings.at(i / spins.size()));
      outfile << " blockValue[\"" << dstr << "\", " << std::get<1>(values[i])
              << "] -> " << mma(std::get<2>(values[i]));
      outfile << (i + 1 == values.size() ? "\n" : ",\n");
    }
  outfile << "}\n";

  if(debug)
    std::cout << "Wrote: " << outpath.string() << "\n";

  std::cout.precision(prec);
  std::cout << "# rho/rhobar block values (delta list, d=" << dim << ", "
            << coord_mode << "=" << coord1_string << "," << coord2_string
            << ", order=" << order << ")\n";
  for(size_t i = 0; i < values.size(); ++i)
    {
      const std::string &dstr(delta_strings.at(i / spins.size()));
      std::cout << "blockValue[" << dstr << ", " << std::get<1>(values[i])
                << "] = " << std::get<2>(values[i]) << "\n";
    }
}

// `--eval-rho-symbolic` driver: emit the analytic-in-Delta form per spin,
//   G[Delta,L] = r^Delta * ( blockConst[L]
//                + Sum over {p,c1,c2} in blockPoles[L]
//                    of c1/(Delta-p) + c2/(Delta-p)^2 ).
void eval_rho_symbolic(
  const std::filesystem::path &output_dir, const Nu &nu, const std::string &dim,
  const std::string &Delta_12_string, const std::string &Delta_34_string,
  const Bigfloat &Delta_12, const Bigfloat &Delta_34,
  const std::set<int64_t> &spins, const std::string &coord_mode,
  const std::string &coord1_string, const std::string &coord2_string,
  const Bigfloat &r, const Bigfloat &eta, const int64_t &order,
  const size_t &num_threads, const bool &debug, Timers &timers)
{
  Timer &eval_timer(timers.add_and_start("eval_rho_symbolic"));
  const std::vector<Block_Symbolic> blocks(eval_blocks_rho_symbolic(
    nu, Delta_12, Delta_34, r, eta, spins, order, num_threads,
    "eval_rho_symbolic.", timers));
  eval_timer.stop();

  create_directories(output_dir);

  std::stringstream name;
  name << "blockValues-d" << dim << "-delta12-" << Delta_12_string
       << "-delta34-" << Delta_34_string << "-symbolic-" << coord_mode << "-"
       << coord1_string << "-" << coord2_string << "-order" << order << ".m";
  const std::filesystem::path outpath(output_dir / name.str());

  const std::streamsize prec(
    boost::multiprecision::mpf_float::default_precision());

  std::ofstream outfile(outpath);
  outfile.precision(prec);
  outfile << "(* scalar_blocks rho/rhobar block, analytic in Delta. "
          << "All poles kept.\n"
          << "   G[Delta,L] = r^Delta * ( blockConst[L]\n"
          << "                + Sum over {p,c1,c2} in blockPoles[L] of "
          << "c1/(Delta-p) + c2/(Delta-p)^2 ) *)\n";
  outfile << "{\n";
  outfile << " metadata -> {dim -> \"" << dim << "\", delta12 -> \""
          << Delta_12_string << "\", delta34 -> \"" << Delta_34_string
          << "\", coordMode -> \"" << coord_mode << "\", coord1 -> \""
          << coord1_string << "\", coord2 -> \"" << coord2_string
          << "\", order -> " << order << ",\n             r -> " << mma(r)
          << ", eta -> " << mma(eta) << "},\n";
  for(size_t b = 0; b < blocks.size(); ++b)
    {
      const Block_Symbolic &block(blocks[b]);
      outfile << " blockConst[" << block.L << "] -> " << mma(block.A) << ",\n";
      outfile << " blockPoles[" << block.L << "] -> {";
      for(size_t i = 0; i < block.poles.size(); ++i)
        {
          const Pole_Term &p(block.poles[i]);
          outfile << "{" << mma(p.location) << ", " << mma(p.c1) << ", "
                  << mma(p.c2) << "}";
          if(i + 1 != block.poles.size())
            outfile << ", ";
        }
      outfile << "}";
      outfile << (b + 1 == blocks.size() ? "\n" : ",\n");
    }
  outfile << "}\n";

  if(debug)
    std::cout << "Wrote: " << outpath.string() << "\n";

  std::cout.precision(prec);
  std::cout << "# rho/rhobar analytic-in-Delta block (d=" << dim << ", "
            << coord_mode << "=" << coord1_string << "," << coord2_string
            << ", order=" << order << ")\n";
  for(const auto &block : blocks)
    std::cout << "blockConst[" << block.L << "] (" << block.poles.size()
              << " poles)\n";
}
