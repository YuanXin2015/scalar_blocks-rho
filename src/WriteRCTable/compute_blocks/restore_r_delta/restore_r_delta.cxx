#include "../Partial_Fraction.hxx"
#include "../Matrix.hxx"
#include "../../../Bigfloat.hxx"

#include <boost/math/tools/polynomial.hpp>

#include <vector>
#include <utility>

std::vector<Matrix<boost::math::tools::polynomial<Bigfloat>>>
r_delta_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
                 const Bigfloat &r_crossing, const int64_t &n_max);

void restore_r_delta(const Partial_Fraction &partial_fraction,
                     const std::vector<std::pair<int64_t, int64_t>> &derivs,
                     const Bigfloat &r_crossing, const int64_t &n_max)
{
  std::vector<Matrix<boost::math::tools::polynomial<Bigfloat>>> matrices(
    r_delta_matrices(derivs, r_crossing, n_max));

  
}
