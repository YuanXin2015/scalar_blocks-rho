#pragma once

#include "../Bigfloat.hxx"

#include <boost/math/tools/polynomial.hpp>

#include <utility>
#include <vector>

struct Single_Spin
{
  std::vector<boost::math::tools::polynomial<Bigfloat>> numerator;
  std::vector<Bigfloat> denominator1;
  std::vector<Bigfloat> denominator2;
};
