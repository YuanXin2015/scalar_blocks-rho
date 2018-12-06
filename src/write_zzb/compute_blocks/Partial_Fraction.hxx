#pragma once

#include "../../Bigfloat.hxx"
#include <utility>
#include <vector>

struct Partial_Fraction
{
  std::vector<Bigfloat> polynomial;
  std::vector<std::pair<Bigfloat, std::vector<Bigfloat>>> residues;
  Partial_Fraction(const std::vector<Bigfloat> &Polynomial)
      : polynomial(Polynomial)
  {}
};
