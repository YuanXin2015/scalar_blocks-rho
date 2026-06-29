#pragma once

#include "../Nu.hxx"
#include "../Timers.hxx"

#include <vector>

struct Residues
{
  std::vector<std::vector<std::vector<Bigfloat>>> alpha, beta, gamma, alpha2;
  // h_infinity is per-spin: h_infinity[L][m] = [r^m] of the (Delta->infinity)
  // seed for spin L.  On the diagonal (eta=1) every spin shares the same seed
  // (G_L(1)=1), so the legacy path broadcasts a single vector to all spins;
  // off the diagonal the seed is genuinely spin-dependent.
  Residues(std::vector<std::vector<Bigfloat>> &h_infinity,
           const int64_t &L_max_recursion,
           const int64_t &order, const Nu &nu, const Bigfloat &Delta_12,
           const Bigfloat &Delta_34, const size_t &num_threads,
           const std::string &timer_prefix, Timers &timers);
};
