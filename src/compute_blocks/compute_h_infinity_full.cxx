#include "compute_h_infinity_full.hxx"
#include "../Sacado_Bigfloat.hxx"
#include "../Gegenbauer.hxx"

std::vector<std::vector<Bigfloat>>
compute_h_infinity_full(const Bigfloat &nu, const Bigfloat &Delta_12,
                        const Bigfloat &Delta_34, const int64_t &L_max,
                        const Bigfloat &eta, const int64_t &order)
{
  // h0(r) = (1-r^2)^{-nu} (1+r^2-2 r eta)^{e2} (1+r^2+2 r eta)^{e3}
  // expanded as a Taylor series in r about r=0 (so the coefficients are the
  // radial-series coefficients [r^m]).  Each base has constant term 1, so the
  // fractional/negative powers are analytic at r=0.
  Sacado::Tay::Taylor<Bigfloat> r(order);
  r.fastAccessCoeff(0) = 0;
  r.fastAccessCoeff(1) = 1;
  Sacado::Tay::Taylor<Bigfloat> r2(r * r);
  const Bigfloat two_eta(2 * eta);

  Sacado::Tay::Taylor<Bigfloat> base1(1 - r2);
  Sacado::Tay::Taylor<Bigfloat> base2((1 + r2) - two_eta * r);
  Sacado::Tay::Taylor<Bigfloat> base3((1 + r2) + two_eta * r);

  const Bigfloat e2((Delta_12 - Delta_34 - 1) / 2);
  const Bigfloat e3((Delta_34 - Delta_12 - 1) / 2);

  Sacado::Tay::Taylor<Bigfloat> h0(pow(base1, -nu) * pow(base2, e2)
                                   * pow(base3, e3));

  std::vector<Bigfloat> h0_coeffs;
  h0_coeffs.reserve(order + 1);
  for(int64_t m = 0; m <= h0.degree(); ++m)
    h0_coeffs.emplace_back(h0.coeff(m));

  const std::vector<Bigfloat> G(gegenbauer_normalized_table(L_max, nu, eta));

  std::vector<std::vector<Bigfloat>> result(L_max + 1);
  for(int64_t L = 0; L <= L_max; ++L)
    {
      result[L].reserve(h0_coeffs.size());
      for(const Bigfloat &c : h0_coeffs)
        result[L].emplace_back(c * G[L]);
    }
  return result;
}
