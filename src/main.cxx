#include "Bigfloat.hxx"

#include <boost/filesystem.hpp>

#include <vector>

void write_rc_table(const boost::filesystem::path &directory,
                    const int64_t &dim, const std::string &Delta_12,
                    const std::string &Delta_34, const int64_t &L_max,
                    const int64_t &n_max,
                    const std::vector<int64_t> &kept_pole_orders,
                    const int64_t &order);

int main()
{
  const int64_t dim(3), order(5), n_max(6), L_max(21);
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2))), nu((dim - 2) / 2.0);

  const std::string Delta_12("0.8791"), Delta_34("0.8791");
  boost::filesystem::path directory("tests/output_new");
  std::vector<int64_t> kept_pole_orders({6});

  write_rc_table(directory, dim, Delta_12, Delta_34, L_max, n_max,
                 kept_pole_orders, order);
}
