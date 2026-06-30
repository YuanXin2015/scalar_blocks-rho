#pragma once

#include "../../Nu.hxx"
#include "../../Timers.hxx"

#include <cstdint>
#include <set>
#include <string>
#include <vector>

// Analytic-in-Delta form of the conformal block at a fixed (rho, rhobar) point.
//
// The block is a rational function of Delta with Delta-independent pole
// locations:
//
//   G_{Delta,L}(rho,rhobar)
//     = r^Delta * [ A_L
//                   + Sum_i ( c1_{L,i}/(Delta - p_{L,i})
//                             + c2_{L,i}/(Delta - p_{L,i})^2 ) ].
//
// A single pole term is {location p, residue c1, double_residue c2}; c2 is the
// (Delta - p)^{-2} coefficient and is nonzero only for the even-d double poles.
struct Pole_Term
{
  Bigfloat location, c1, c2;
};

// Per-spin analytic block: the constant A_L (= blockConst[L]) plus the list of
// pole terms (= blockPoles[L]).  All poles are kept (no truncation).
struct Block_Symbolic
{
  int64_t L;
  Bigfloat A;
  std::vector<Pole_Term> poles;
};

// Build the analytic-in-Delta form for each requested spin.  Mirrors
// eval_blocks_rho exactly (same seed, same residue recursion, same pole
// formulas and the same even-d gamma exclusion) but records (pole, residue,
// double_residue) instead of substituting a numeric Delta, then collapses the
// radial (r^m) sum and groups the contributions by pole.
std::vector<Block_Symbolic>
eval_blocks_rho_symbolic(const Nu &nu, const Bigfloat &Delta_12,
                         const Bigfloat &Delta_34, const Bigfloat &r,
                         const Bigfloat &eta, const std::set<int64_t> &spins,
                         const int64_t &order, const size_t &num_threads,
                         const std::string &timer_prefix, Timers &timers);
