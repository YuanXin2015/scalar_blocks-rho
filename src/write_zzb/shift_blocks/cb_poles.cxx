#include "../../Bigfloat.hxx"

#include <vector>

std::vector<Bigfloat> cb_poles(const Bigfloat &nu,
                               const int64_t &L,
                               const int64_t &order)
{
  std::vector<Bigfloat> result;
  for(int64_t n=1; n<=order; ++n)
    {
      result.push_back(-(n+L-1));
    }
  for(int64_t k=1; k<=order/2; ++k)
    {
      result.push_back(-(-nu+k-1));
    }
  for(int64_t n=1; n<=std::min(order,L); ++n)
    {
      result.push_back(-(-L-2*nu+n-1));
    }
  return result;
}
