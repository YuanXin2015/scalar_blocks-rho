#include "../../Bigfloat.hxx"

#include <boost/filesystem/fstream.hpp>

void write_header(boost::filesystem::ofstream &outfile,
                  const int64_t &spin,
                  const std::string &delta_12_string,
                  const std::string &delta_34_string, const int64_t &order,
                  const int64_t &lambda,
                  const int &argc, char *argv[])
{
  outfile << "{\n";
  outfile << "  \"spin\": " << spin << ",\n";

  outfile << "  \"delta_12\": \"" << delta_12_string << "\",\n";
  outfile << "  \"delta_34\": \"" << delta_34_string << "\",\n";

  outfile << "  \"order\": " << order << ",\n";
  outfile << "  \"lambda\": " << lambda << ",\n";

  outfile << "  \"precision_actual\": "
          << static_cast<int64_t>(
               (boost::multiprecision::mpf_float::default_precision() + 1)
               * log(10.0) / log(2.0))
          << ",\n";
  outfile << "  \"args\": \"";
  outfile << argv[0];
  for(int index = 1; index < argc; ++index)
    {
      outfile << " " << argv[index];
    }
  outfile << "\",\n";
}
