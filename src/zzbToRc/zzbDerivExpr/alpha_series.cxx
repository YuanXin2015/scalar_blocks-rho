#include "../../Bigfloat.hxx"

// For reasons that are really unclear, this has to be defined before
// we #include Sacado
namespace std
{
  inline Bigfloat exp(const Bigfloat &m)
  {
    return boost::multiprecision::exp(m);
  }
  inline Bigfloat log(const Bigfloat &m)
  {
    return boost::multiprecision::log(m);
  }
  inline Bigfloat sqrt(const Bigfloat &m)
  {
    return boost::multiprecision::sqrt(m);
  }
}

#include <Sacado_No_Kokkos.hpp>

template <typename T>
T rho(const T& z)
{
  return z*pow(1+sqrt(1-z),-2);
}

template <typename T>
T lambda(const T& z)
{
  return sqrt(rho(z)/rho(Bigfloat(0.5)));
}
  
std::vector<Bigfloat> alpha_series(const int64_t &p, const int64_t &order)
{
  std::vector<Bigfloat> result;
  if(p==0)
    {
      result.emplace_back(1);
      result.resize(1+order,Bigfloat(0));
    }
  else
    {
      Sacado::Tay::Taylor<Bigfloat> z(order);
      z.fastAccessCoeff(0) = 0.5;
      z.fastAccessCoeff(1) = 1.0;
      Sacado::Tay::Taylor<Bigfloat> u = pow(lambda(z),p);
      std::copy(u.coeff(),u.coeff()+u.degree()+1,std::back_inserter(result));
    }
  return result;
}

// compile with
// mpicxx src/zzbToRc/zzbDerivExpr/alpha_series.cxx -o alpha_series -I/usr/include/trilinos -ltrilinos_teuchoscomm -ltrilinos_teuchoscore -ltrilinos_kokkoscore -lmpfr -g

// int main()
// {
//   boost::multiprecision::mpfr_float::default_precision(precision);
//   std::cout.precision(precision);
//   for(auto &term: alpha_series(6,6))
//     {
//       std::cout << term << "\n";
//     }
// }
