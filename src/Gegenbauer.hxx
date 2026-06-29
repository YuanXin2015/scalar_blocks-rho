#pragma once

#include "Bigfloat.hxx"

#include <vector>

// Normalized Gegenbauer factor used in the radial expansion of conformal
// blocks:
//
//   G_L(eta) = GegenbauerC[L, nu, eta] * L! / Pochhammer[2 nu, L]
//            = C_L^{nu}(eta) / C_L^{nu}(1),
//
// which satisfies G_L(1) = 1 for every L.  This is exactly the per-spin
// factor that multiplies the (Delta -> infinity) seed in
// tests/CBFromRecursion-4-24-14.m:116.  The current scalar_blocks code only
// ever needs eta = 1 (the diagonal), where G_L(1) = 1 and the seed is
// spin-independent; for a general (rho, rhobar) evaluation eta != 1 and the
// seed becomes spin-dependent through this factor.
//
// nu = (d-2)/2.  d = 2 gives nu = 0, where the Gegenbauer degenerates to a
// Chebyshev polynomial of the first kind: G_L(eta) = T_L(eta).

inline std::vector<Bigfloat>
gegenbauer_normalized_table(const int64_t &L_max, const Bigfloat &nu,
                            const Bigfloat &eta)
{
  std::vector<Bigfloat> G(std::max<int64_t>(L_max + 1, 1), Bigfloat(0));
  G[0] = Bigfloat(1);
  if(L_max < 1)
    return G;

  if(nu == 0)
    {
      // Chebyshev T_L: T_0 = 1, T_1 = eta, T_{m} = 2 eta T_{m-1} - T_{m-2}.
      G[1] = eta;
      for(int64_t m = 2; m <= L_max; ++m)
        G[m] = 2 * eta * G[m - 1] - G[m - 2];
      return G;
    }

  // Unnormalized Gegenbauer via the standard 3-term recurrence:
  //   C_0 = 1, C_1 = 2 nu eta,
  //   C_m = (1/m)[2 eta (m - 1 + nu) C_{m-1} - (m - 2 + 2 nu) C_{m-2}].
  // Then normalize so that G_L(1) = 1:  G_L = C_L * L! / Pochhammer[2 nu, L].
  std::vector<Bigfloat> C(L_max + 1, Bigfloat(0));
  C[0] = Bigfloat(1);
  C[1] = 2 * nu * eta;
  for(int64_t m = 2; m <= L_max; ++m)
    C[m] = (2 * eta * (m - 1 + nu) * C[m - 1] - (m - 2 + 2 * nu) * C[m - 2])
           / Bigfloat(m);

  for(int64_t L = 1; L <= L_max; ++L)
    G[L] = C[L] * factorial(L) / Pochhammer(2 * nu, L);
  return G;
}
