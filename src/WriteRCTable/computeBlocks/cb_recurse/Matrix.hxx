#pragma once

#include <vector>

template <typename T> struct Matrix
{
  size_t row_size, column_size;
  std::vector<T> data;

  Matrix(const size_t &Row_size, const size_t &Column_size)
      : row_size(Row_size), column_size(Column_size),
        data(row_size * column_size)
  {}
  T &operator()(const size_t &row, const size_t &column)
  {
    return data.at(row + row_size * column);
  }
  T operator()(const size_t &row, const size_t &column) const
  {
    return data.at(row + row_size * column);
  }
};
