#pragma once

#include "../Bigfloat.hxx"

#include <vector>

// Per-spin, eta-dependent (Delta -> infinity) seed for the radial recursion.
//
// Returns h_inf[L][m] = [r^m] of
//
//   (1 - r^2)^(-nu)
//     * (1 + r^2 - 2 r eta)^( (Delta_12 - Delta_34 - 1)/2 )
//     * (1 + r^2 + 2 r eta)^( (Delta_34 - Delta_12 - 1)/2 )
//     * G_L(eta),
//
//   G_L(eta) = GegenbauerC[L, nu, eta] * L! / Pochhammer[2 nu, L]   (G_L(1)=1),
//
// for L = 0..L_max and m = 0..order.  This is the full-eta generalization of
// compute_h_infinity (which is the eta=1, spin-independent special case: there
// (1+-r) factors appear because 1+r^2 -+ 2r = (1 -+ r)^2, and G_L(1) = 1).
//
// See tests/CBFromRecursion-4-24-14.m:111,116 for the reference form.
std::vector<std::vector<Bigfloat>>
compute_h_infinity_full(const Bigfloat &nu, const Bigfloat &Delta_12,
                        const Bigfloat &Delta_34, const int64_t &L_max,
                        const Bigfloat &eta, const int64_t &order);
