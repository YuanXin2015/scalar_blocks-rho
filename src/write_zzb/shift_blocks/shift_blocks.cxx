#include "../cb_poles.hxx"
#include "../Delta_Fraction.hxx"
#include "../Single_Spin.hxx"
#include "../../Timers.hxx"
#include "../../Nu.hxx"

#include <list>
#include <thread>
#include <limits>
#include <algorithm>

namespace
{
  inline bool
  is_protected(const Bigfloat &p, const int64_t &L, const Bigfloat &nu)
  {
    // 100 seems big enough to account for any rounding errors
    return boost::multiprecision::abs(p - (L == 0 ? -nu : Bigfloat(0)))
           <= std::numeric_limits<Bigfloat>::epsilon() * 100;
  }
}

Delta_Fraction
shift_fraction(const Delta_Fraction &fraction, const Bigfloat &offset);

std::vector<
  std::vector<std::pair<Bigfloat, boost::math::tools::polynomial<Bigfloat>>>>
shift_poles(
  const std::vector<
    std::vector<std::pair<Bigfloat, boost::math::tools::polynomial<Bigfloat>>>>
    &unprotected_poles,
  const std::vector<std::vector<Bigfloat>> &keep);

boost::math::tools::polynomial<Bigfloat> together_with_factors(
  const std::vector<
    std::vector<std::pair<Bigfloat, boost::math::tools::polynomial<Bigfloat>>>>
    &all_kept_poles,
  const boost::math::tools::polynomial<Bigfloat> &polynomial);

std::vector<Single_Spin>
shift_blocks(const std::vector<std::vector<Delta_Fraction>> &blocks,
             const Nu &nu, const int64_t &kept_pole_order,
             const std::vector<std::vector<std::vector<Bigfloat>>> &user_poles,
             const size_t &num_threads, const std::string &timer_prefix,
             Timers &timers)
{
  const Bigfloat nu_Bigfloat(nu.to_Bigfloat());
  std::vector<Single_Spin> result(blocks.size());

  std::list<std::thread> threads;
  for(size_t thread_rank = 0; thread_rank < num_threads; ++thread_rank)
    {
      Timer &thread_timer(timers.add_and_start(timer_prefix + "thread_"
                                               + std::to_string(thread_rank)));
      threads.emplace_back(
        [&](const size_t &thread_rank, Timer &timer) {
          for(size_t L = thread_rank; L < blocks.size(); L += num_threads)
            {
              const std::vector<std::vector<Bigfloat>> poles(
                user_poles.empty()
                  ? cb_poles(nu, L, kept_pole_order)
                  : (user_poles.size() > L
                       ? user_poles.at(L)
                       : std::vector<std::vector<Bigfloat>>()));
              result[L].denominators.resize(poles.size());
              std::vector<std::vector<Bigfloat>> keep(poles.size());
              for(size_t index(0); index != poles.size(); ++index)
                {
                  for(auto &pole : poles[index])
                    {
                      Bigfloat pole_to_keep(pole - (L + 2 * nu_Bigfloat));
                      result[L].denominators[index].push_back(pole_to_keep);
                      if(!is_protected(pole_to_keep, L, nu_Bigfloat))
                        {
                          keep[index].push_back(pole_to_keep);
                        }
                    }
                }
              for(auto &fraction : blocks[L])
                {
                  const Delta_Fraction shifted(
                    shift_fraction(fraction, L + 2 * nu_Bigfloat));
                  std::vector<std::vector<std::pair<
                    Bigfloat, boost::math::tools::polynomial<Bigfloat>>>>
                    all_kept_poles(std::max(size_t(2),poles.size())),
                    unprotected_poles(std::max(size_t(2),poles.size()));

                  for(auto &residue : shifted.residues)
                    {
                      if(is_protected(residue.first, L, nu_Bigfloat))
                        {
                          all_kept_poles.at(0).push_back(residue);
                        }
                      else
                        {
                          unprotected_poles.at(0).push_back(residue);
                        }
                    }
                  for(auto &residue : shifted.double_residues)
                    {
                      if(is_protected(residue.first, L, nu_Bigfloat))
                        {
                          all_kept_poles.at(1).push_back(residue);
                        }
                      else
                        {
                          unprotected_poles.at(1).push_back(residue);
                        }
                    }
                  std::vector<std::vector<std::pair<
                    Bigfloat, boost::math::tools::polynomial<Bigfloat>>>>
                    shifted_poles(shift_poles(unprotected_poles, keep));

                  for(size_t index(0); index != shifted_poles.size(); ++index)
                    {
                      for(auto &pole : shifted_poles[index])
                        {
                          all_kept_poles[index].push_back(pole);
                        }
                    }
                  result[L].numerator.push_back(
                    together_with_factors(all_kept_poles, shifted.polynomial));
                }
              timer.stop();
            }
        },
        thread_rank, std::ref(thread_timer));
    }
  for(auto &thread : threads)
    {
      thread.join();
    }

  return result;
}
