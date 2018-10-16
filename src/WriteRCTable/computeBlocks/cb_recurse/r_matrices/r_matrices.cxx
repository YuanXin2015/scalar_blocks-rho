#include "../Matrix.hxx"
#include "../dot.hxx"
#include "../../../../Bigfloat.hxx"

Matrix<Bigfloat>
r_matrix(const std::vector<std::pair<int64_t, int64_t>> &derivs,
         const Bigfloat &r);

std::vector<Matrix<Bigfloat>>
r_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
           const int64_t &order, const Bigfloat &r_crossing)
{
  Matrix<Bigfloat> matrix(r_matrix(derivs, r_crossing));
  Matrix<Bigfloat> identity(matrix.row_size, matrix.row_size);
  for(size_t column = 0; column < identity.row_size; ++column)
    {
      identity(column, column) = 1;
    }
  std::vector<Matrix<Bigfloat>> result;
  result.push_back(identity);
  if(order >= 1)
    {
      result.push_back(matrix);
    }
  for(int64_t ii = 2; ii <= order; ++ii)
    {
      result.emplace_back(dot(result.back(), matrix));
    }
  return result;
}
