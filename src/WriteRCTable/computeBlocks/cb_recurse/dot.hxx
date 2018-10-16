#pragma once

#include "Matrix.hxx"

template <typename T>
Matrix<T> dot(const Matrix<T> &a, const Matrix<T> &b)
{
  Matrix<T> result(a.row_size,b.column_size);
  for(size_t a_row=0; a_row<a.row_size; ++a_row)
    for(size_t b_column=0; b_column<a.column_size; ++b_column)
      {
        result(a_row,b_column)=0;
        for(size_t a_column=0; a_column<a.column_size; ++a_column)
          for(size_t b_row=0; b_row<b.row_size; ++b_row)
            {
              result(a_row,b_column)+=a(a_row,a_column) * b(b_row, b_column);
            }
      }
  return result;
}
