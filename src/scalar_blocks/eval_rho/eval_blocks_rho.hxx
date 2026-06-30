#pragma once

#include "../../Nu.hxx"
#include "../../Timers.hxx"

#include <cstdint>
#include <set>
#include <string>
#include <tuple>
#include <vector>

// Evaluate the conformal block G_{Delta,L}(rho, rhobar) at a fixed numerical
// point, for each requested spin L and each requested Delta, by directly
// summing the radial series
//
//   G = r^Delta * sum_{m=0}^{order} h^L_m(Delta, eta) * r^m,
//
// where h^L_m is the m-th radial-series coefficient produced by the existing
// (eta-independent) residue recursion fed with an eta-aware, per-spin seed.
// ALL poles are kept (no truncation / pole shifting).
//
// The expensive part (the seed + residue recursion) is independent of Delta,
// so it is built ONCE; the Delta loop only does the cheap radial sum.  The
// single-`--delta` path passes a 1-element `Deltas` vector, so single == list
// by construction.
//
// Returns a vector of (Delta, L, G) tuples, ordered Delta-major / spin-minor:
// for each Delta (in input order) the spins are emitted in ascending order.
std::vector<std::tuple<Bigfloat, int64_t, Bigfloat>>
eval_blocks_rho(const Nu &nu, const Bigfloat &Delta_12,
                const Bigfloat &Delta_34, const Bigfloat &r,
                const Bigfloat &eta, const std::vector<Bigfloat> &Deltas,
                const std::set<int64_t> &spins, const int64_t &order,
                const size_t &num_threads, const std::string &timer_prefix,
                Timers &timers);
