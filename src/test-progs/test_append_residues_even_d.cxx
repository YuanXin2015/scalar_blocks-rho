#include <iostream>
#include <vector>

template <typename T>
std::ostream &operator<<(std::ostream &os, std::vector<T> val)
{
  os << "[";
  for(size_t a = 0; a + 1 < val.size(); ++a)
    {
      os << val.at(a) << ",";
    }
  if(val.size() > 0)
    {
      os << val.at(val.size() - 1);
    }
  os << "]";
  return os;
}

int main(int argc, char *argv[])
{
  std::vector<std::vector<int>> test;
  test.resize(5);
  for(int a = 0; a < 5; ++a)
    {
      test.at(a).resize(a, a);
    }
  std::cout << "test ran!" << std::endl;
  std::cout << test << std::endl;
  return 0;
}
