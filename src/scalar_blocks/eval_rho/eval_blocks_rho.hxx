#pragma once

#include "../../Nu.hxx"
#include "../../Timers.hxx"

#include <set>
#include <utility>
#include <vector>

// Evaluate the conformal block G_{Delta,L}(rho, rhobar) at a fixed numerical
// point, for each requested spin L, by directly summing the radial series
//
//   G = r^Delta * sum_{m=0}^{order} h^L_m(Delta, eta) * r^m,
//
// where h^L_m is the m-th radial-series coefficient produced by the existing
// (eta-independent) residue recursion fed with an eta-aware, per-spin seed.
// ALL poles are kept (no truncation / pole shifting).
//
// Returns a vector of (L, G) pairs, one per spin in `spins`.
std::vector<std::pair<int64_t, Bigfloat>>
eval_blocks_rho(const Nu &nu, const Bigfloat &Delta_12,
                const Bigfloat &Delta_34, const Bigfloat &r,
                const Bigfloat &eta, const Bigfloat &Delta,
                const std::set<int64_t> &spins, const int64_t &order,
                const size_t &num_threads, const std::string &timer_prefix,
                Timers &timers);
