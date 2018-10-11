#pragma once

#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions.hpp>
#include <boost/multiprecision/mpfr.hpp>

constexpr int precision(200);
using Bigfloat = boost::multiprecision::mpfr_float;
// using Bigfloat
//   = boost::multiprecision::number<boost::multiprecision::gmp_float<precision>>;

