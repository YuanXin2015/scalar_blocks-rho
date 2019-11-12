#include "../../Nu.hxx"

#include <vector>

std::pair<std::vector<Bigfloat>, std::vector<Bigfloat>>
cb_poles(const Nu &nu, const int64_t &L, const int64_t &order)
{
  std::vector<Bigfloat> result, result_double;
  // Set up callbacks
  std::function<void(const int64_t &)> int64_fn([&](const int64_t &nu_int) {
    for(int64_t k = 1; k <= order; ++k)
      {
        if(2 * nu_int + 2 * L + 2 * k <= order)
          {
            result_double.push_back(1 - L - k);
          }
        else
          {
            result.push_back(1 - L - k);
          }
      }
    for(int k = 1; 2 * k <= order && k <= nu_int - 1; ++k)
      {
        result.push_back(1 + nu_int - k);
      }
    for(int k = 1; k <= order && k <= 2 * L + 2 * nu_int; ++k)
      {
        // FIXME: Shouldn't I be able to just invert this?
        if(k > L && k < L + 2 * nu_int)
          continue;
        result.push_back(1 + 2 * nu_int + L - k);
      }
  });
  std::function<void(const Bigfloat &)> Bigfloat_fn(
    [&](const Bigfloat &nu_Bigfloat) {
      for(int64_t n = 1; n <= order; ++n)
        {
          result.push_back(-(n + L - 1));
        }
      for(int64_t k = 1; k <= order / 2; ++k)
        {
          result.push_back(-(-nu_Bigfloat + k - 1));
        }
      for(int64_t n = 1; n <= std::min(order, L); ++n)
        {
          result.push_back(-(-L - 2 * nu_Bigfloat + n - 1));
        }
    });
  // Fill the results
  nu.visit(int64_fn, Bigfloat_fn);
  return std::make_pair(result, result_double);
}
