#include "../../mn_deriv_set.hxx"
#include "../../compute_blocks.hxx"

#include <boost/filesystem.hpp>

#include <list>
#include <set>
#include <thread>

void write_header(boost::filesystem::ofstream &outfile, const int64_t &spin,
                  const std::string &Delta_12_string,
                  const std::string &Delta_34_string, const int64_t &order,
                  const int64_t &lambda, const int &argc, char *argv[]);

void write_residues(
  boost::filesystem::ofstream &outfile,
  const std::vector<std::pair<Bigfloat, std::vector<Bigfloat>>> &residues);

void write_blocks(const boost::filesystem::path &output_dir, const Nu &nu,
                  const std::string &dim, const std::string &Delta_12_string,
                  const std::string &Delta_34_string,
                  const std::pair<std::set<int64_t>, int64_t> &spins,
                  const int64_t &n_max, const int64_t &order,
                  const size_t &num_threads, const int &argc, char *argv[],
                  const bool &debug, Timers &timers)
{
  std::vector<std::pair<int64_t, int64_t>> derivs(mn_deriv_set(n_max));
  Timer &compute_blocks_timer(timers.add_and_start("compute_blocks"));
  const Bigfloat Delta_12(Delta_12_string), Delta_34(Delta_34_string);
  std::vector<std::vector<Delta_Fraction>> blocks(
    compute_blocks(derivs, spins.second, nu, Delta_12, Delta_34, n_max, order,
                   num_threads, "compute_blocks.", timers));
  compute_blocks_timer.stop();

  create_directories(output_dir);
  {
    // We need this useless formatting so that some global locale
    // variable deep within glibc gets set.  Otherwise, each thread,
    // upon formatting an int for the first time, will each try to set
    // it independently, possibly causing a data race.  Valgrind's
    // Helgrind will see it during a call to
    // std::ctype<char>::_M_widen_init().
    std::stringstream ss;
    ss << 1;
  }

  std::list<std::thread> threads;
  for(size_t thread_rank = 0; thread_rank < num_threads; ++thread_rank)
    {
      threads.emplace_back(
        [&](const size_t &thread_rank) {
          auto &spin_set(spins.first);
          auto spin(spin_set.begin());
          std::advance(spin, std::min(spin_set.size(), thread_rank));
          while(spin != spin_set.end())
            {
              const int64_t L(*spin);
              std::stringstream ss;
              ss << "unshiftedBlocks-d" << dim << "-delta12-"
                 << Delta_12_string << "-delta34-" << Delta_34_string << "-L"
                 << L << "-nmax" << n_max << "-order" << order << ".json";

              if(debug)
                {
                  std::stringstream debug_out;
                  debug_out << "Writing " << output_dir / ss.str() << "\n";
                  std::cout << debug_out.str();
                }

              boost::filesystem::ofstream outfile(output_dir / ss.str());
              outfile << std::fixed;
              outfile.precision(
                boost::multiprecision::mpf_float::default_precision());

              write_header(outfile, L, Delta_12_string, Delta_34_string, order,
                           n_max, argc, argv);

              outfile << "  \"blocks\":\n  [\n";
              for(size_t fraction_index(0);
                  fraction_index != blocks.at(L).size(); ++fraction_index)
                {
                  auto &fraction(blocks[L][fraction_index]);
                  if(fraction_index != 0)
                    {
                      outfile << ",\n";
                    }
                  outfile << "    {\n";
                  outfile << "      \"polynomial\":\n"
                          << "      [\n";
                  for(size_t element_index(0);
                      element_index != fraction.polynomial.size();
                      ++element_index)
                    {
                      auto &element(fraction.polynomial[element_index]);
                      if(element_index != 0)
                        {
                          outfile << ",\n";
                        }
                      outfile << "\"" << element << "\"";
                    }
                  outfile << "\n      ],";

                  outfile << "\n      \"residues\":\n      [\n";
                  write_residues(outfile, fraction.residues);
                  if(!fraction.residues.empty()
                     && !fraction.double_residues.empty())
                    {
                      outfile << ",\n";
                      write_residues(outfile, fraction.double_residues);
                    }
                  outfile << "\n      ]";
                  outfile << "\n    }";
                }
              outfile << "\n  ]\n"
                      << "}\n";

              for(size_t n = 0; n < num_threads && spin != spin_set.end(); ++n)
                {
                  ++spin;
                }
            }
        },
        thread_rank);
    }
  for(auto &thread : threads)
    {
      thread.join();
    }
}
