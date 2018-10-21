#include "../dot.hxx"
#include "../Partial_Fraction.hxx"
#include "../Matrix.hxx"
#include "../../Delta_Fraction.hxx"

#include <vector>
#include <utility>

std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
r_delta_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
                 const Bigfloat &r_crossing, const int64_t &n_max);

std::vector<Delta_Fraction>
restore_r_delta(const Partial_Fraction &partial_fraction,
                const std::vector<std::pair<int64_t, int64_t>> &derivs,
                const Bigfloat &r_crossing, const int64_t &n_max)
{
  // FIXME: Do this once outside of this function
  std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>> r_delta(
    r_delta_matrices(derivs, r_crossing, n_max));

  std::vector<std::vector<std::pair<boost::math::tools::polynomial<Bigfloat>,
                                    boost::math::tools::polynomial<Bigfloat>>>>
    pole_products;
  for(auto &residue : partial_fraction.residues)
    {
      pole_products.emplace_back();
      auto &pole_products_back(pole_products.back());
      for(size_t deriv_element(0); deriv_element < derivs.size();
          ++deriv_element)
        {
          boost::math::tools::polynomial<Bigfloat> r_dot_residue;
          for(size_t deriv_of_derivs(0); deriv_of_derivs < derivs.size();
              ++deriv_of_derivs)
            {
              r_dot_residue += r_delta[deriv_element][deriv_of_derivs]
                               * residue.second[deriv_of_derivs];
            }
          boost::math::tools::polynomial<Bigfloat> divisor(
            {-residue.first, 1});
          pole_products_back.push_back(
            boost::math::tools::quotient_remainder(r_dot_residue, divisor));
        }
    }

  std::vector<Delta_Fraction> result;
  for(size_t deriv_element(0); deriv_element < derivs.size(); ++deriv_element)
    {
      result.emplace_back();
      auto &polynomial(result.back().polynomial);
      for(size_t deriv_of_derivs(0); deriv_of_derivs < derivs.size();
          ++deriv_of_derivs)
        {
          polynomial += r_delta[deriv_element][deriv_of_derivs]
                        * partial_fraction.polynomial[deriv_of_derivs];
        }
      for(auto &pole_product : pole_products)
        {
          polynomial += pole_product[deriv_element].first;
        }

      auto &residues(result.back().residues);
      for(size_t pole(0); pole < pole_products.size(); ++pole)
        {
          residues.emplace_back(partial_fraction.residues[pole].first,
                                pole_products[pole][deriv_element].second[0]);
        }
    }
  return result;
}
