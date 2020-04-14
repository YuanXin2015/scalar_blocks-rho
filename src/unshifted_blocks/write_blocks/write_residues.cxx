#include "../../Bigfloat.hxx"

#include <boost/filesystem.hpp>

#include <vector>

void write_residues(
  boost::filesystem::ofstream &outfile,
  const std::vector<std::pair<Bigfloat, std::vector<Bigfloat>>> &residues)
{
  for(size_t residue_index(0); residue_index < residues.size();
      ++residue_index)
    {
      if(residue_index != 0)
        {
          outfile << ",\n";
        }
      outfile << "        {\n          \"pole\": \""
              << residues[residue_index].first << "\",\n"
              << "          \"coefficients\":\n          [";
      for(size_t second_index(0);
          second_index != residues[residue_index].second.size();
          ++second_index)
        {
          if(second_index != 0)
            {
              outfile << ",\n";
            }
          outfile << "\"" << residues[residue_index].second[second_index]
                  << "\"";
        }
      outfile << "\n          ]";
      outfile << "\n        }";
    }
}
