#pragma once

#include "../../Bigfloat.hxx"

#include <utility>

// Coordinate conversions for the (rho, rhobar) evaluation fork.
//
//   rho(z) = z / (1 + sqrt(1-z))^2          (the |rho| < 1 branch)
//   r      = sqrt(rho * rhobar)
//   eta    = (rho + rhobar) / (2 r) = cos(theta),   rho = r e^{i theta}.
//
// First cut: real rho, rhobar (covers real z,zbar and complex-conjugate
// z,zbar, for which r and eta are real).  Complex rho != conj(rhobar) would
// need a complex Bigfloat path.

inline Bigfloat rho_of_z(const Bigfloat &z)
{
  Bigfloat s(sqrt(1 - z));
  return z / ((1 + s) * (1 + s));
}

// (rho, rhobar) -> (r, eta)
inline std::pair<Bigfloat, Bigfloat>
r_eta_from_rho(const Bigfloat &rho, const Bigfloat &rhobar)
{
  Bigfloat r(sqrt(rho * rhobar));
  Bigfloat eta((rho + rhobar) / (2 * r));
  return {r, eta};
}
