#pragma once

#include <string>
#include "../Bigfloat.hxx"

struct Dimension
{
  Bigfloat nu;
  int64_t nu_int;
  bool even;
  Dimension(const std::string &);
};