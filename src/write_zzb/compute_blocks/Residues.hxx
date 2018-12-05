#pragma once

#include "../../Bigfloat.hxx"

#include <vector>

struct Residues
{
  std::vector<std::vector<std::vector<Bigfloat>>> alpha, beta, gamma;
  Residues(const int64_t &L_max_recursion, const int64_t &order)
      : alpha(L_max_recursion + 1), beta(L_max_recursion + 1),
        gamma(L_max_recursion + 1)
  {
    for(size_t L = 0; L < alpha.size(); ++L)
      {
        alpha[L].resize(order + 1);
        beta[L].resize(order + 1);
        gamma[L].resize(order + 1);

        // Set residues to zero at recursion_level==0
        const size_t max_pole_order(std::min(order,int64_t(L_max_recursion-L)));
        alpha[L][0].resize(max_pole_order,0);
        beta[L][0].resize(max_pole_order/2,0);
        gamma[L][0].resize(std::min(max_pole_order,L),0);
      }
  }
};
