#pragma once

#include "../../Bigfloat.hxx"
#include <utility>
#include <vector>

template <typename T>
struct Partial_Fraction
{
  std::vector<T> polynomial;
  std::vector<std::pair<T, std::vector<T>>> residues;
};

