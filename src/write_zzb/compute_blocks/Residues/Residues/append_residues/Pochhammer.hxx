#pragma once

#include "../../../../../Bigfloat.hxx"

// We compute the rising factorial by hand because the boost
// implementation of rising_factorial is horrifically slow.
inline Bigfloat Pochhammer(const Bigfloat &alpha, const int64_t &n)
{
  Bigfloat result(1);
  for(int64_t kk = 0; kk < n; ++kk)
    {
      result *= alpha + kk;
    }
  return result;
}
