#include "../../Bigfloat.hxx"

#include <Eigen/LU>

#include <vector>

std::vector<std::pair<Bigfloat, Bigfloat>>
shift_poles(const std::vector<std::pair<Bigfloat, Bigfloat>> &unprotected_poles,
            const std::vector<Bigfloat> &keep)
{
  // // Eigen only supports MPFR, not GMP
  // mpfr::mpreal::set_default_prec(precision);
  // using Eigen_Matrix
  //   = Eigen::Matrix<mpfr::mpreal, Eigen::Dynamic, Eigen::Dynamic>;
  // using Eigen_Vector = Eigen::Matrix<mpfr::mpreal, Eigen::Dynamic, 1>;

  using Eigen_Matrix
    = Eigen::Matrix<Bigfloat, Eigen::Dynamic, Eigen::Dynamic>;
  using Eigen_Vector = Eigen::Matrix<Bigfloat, Eigen::Dynamic, 1>;
  const int64_t size(keep.size());
  Eigen_Matrix A(size, size);

  for(int64_t row = 0; row < size; ++row)
    {
      int64_t m(row - (size / 2));
      for(int64_t column = 0; column < size; ++column)
        {
          A(row,column)=pow(keep[column],m);
        }
    }
  Eigen_Vector b(size);
  for(int64_t row = 0; row < size; ++row)
    {
      int64_t m(row - (size / 2));
      b(row) = 0;
      for(auto &pole : unprotected_poles)
        {
          b(row) += pole.second + pow(pole.first, m);
        }
    }

  Eigen_Vector x = A.lu().solve(b);
  std::vector<std::pair<Bigfloat, Bigfloat>> result(size);
  for(int64_t row = 0; row < size; ++row)
    {
      result.emplace_back(keep[row], x(row));
    }
  return result;
}
