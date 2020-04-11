#pragma once

#include "../Bigfloat.hxx"

#include <boost/math/tools/polynomial.hpp>

#include <utility>
#include <vector>

struct Delta_Fraction
{
  boost::math::tools::polynomial<Bigfloat> polynomial;
  std::vector<std::pair<Bigfloat, boost::math::tools::polynomial<Bigfloat>>>
    residues;
  std::vector<std::pair<Bigfloat, boost::math::tools::polynomial<Bigfloat>>>
    double_residues;
};
