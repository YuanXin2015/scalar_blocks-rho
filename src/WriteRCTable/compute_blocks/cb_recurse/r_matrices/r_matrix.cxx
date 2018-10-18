#include "../../Matrix.hxx"
#include "../../../../Bigfloat.hxx"

Matrix<Bigfloat>
r_matrix(const std::vector<std::pair<int64_t, int64_t>> &derivs,
         const Bigfloat &r)
{
  const size_t size(derivs.size());
  Matrix<Bigfloat> result(size, size);

  for(size_t row = 0; row < size; ++row)
    {
      result(row, row) = r;
      auto deriv(derivs.at(row));
      if(deriv.first != 0)
        {
          auto column(
            std::find(derivs.begin(), derivs.end(),
                      std::make_pair(deriv.first - 1, deriv.second)));
          if(column == derivs.end())
            {
              throw std::runtime_error(
                "Incompatible input to rMatrix.  Could not find <"
                + std::to_string(deriv.first - 1) + ","
                + std::to_string(deriv.second) + ">");
            }
          result(row, std::distance(derivs.begin(), column)) = deriv.first;
        }
    }
  return result;
}
