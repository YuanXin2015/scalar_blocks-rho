#include "Residues.hxx"
#include "Partial_Fraction.hxx"
#include "Matrix.hxx"
#include "dot.hxx"
#include "../Delta_Fraction.hxx"
#include "../../Timers.hxx"

#include <list>
#include <thread>

std::vector<Bigfloat>
compute_h_infinity(const Bigfloat &nu, const Bigfloat &Delta_12,
                   const Bigfloat &Delta_34, const int64_t &order);

std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
r_delta_matrices(const std::vector<std::pair<int64_t, int64_t>> &derivs,
                 const Bigfloat &r_crossing, const int64_t &n_max);

std::vector<Delta_Fraction> restore_r_delta(
  const Partial_Fraction &partial_fraction,
  const std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>>
    &r_delta,
  const std::vector<std::pair<int64_t, int64_t>> &derivs);

std::vector<std::vector<Delta_Fraction>>
compute_blocks(const std::vector<std::pair<int64_t, int64_t>> &derivs,
               const int64_t &L_max, const Bigfloat &nu,
               const Bigfloat &Delta_12, const Bigfloat &Delta_34,
               const int64_t &n_max, const int64_t &order,
               const size_t &num_threads, const std::string &timer_prefix,
               Timers &timers)
{
  const int64_t L_max_recursion(L_max + order);
  const Bigfloat r_crossing(3 - 2 * sqrt(Bigfloat(2)));

  Timer &compute_residues_timer(
    timers.add_and_start(timer_prefix + "compute_residues"));
  std::vector<Bigfloat> h_infinity(
    compute_h_infinity(nu, Delta_12, Delta_34, order));
  Residues residues(h_infinity, L_max_recursion, order, nu, Delta_12, Delta_34);
  compute_residues_timer.stop();

  Matrix<Bigfloat> derivs_around_rho(2 * n_max, order + 1);
  for(size_t n = 0; n < derivs_around_rho.row_size; ++n)
    for(size_t m = n; m < derivs_around_rho.column_size; ++m)
      {
        const int64_t diff(m - n);
        derivs_around_rho(n, m) = (boost::math::factorial<Bigfloat>(m)
                        / boost::math::factorial<Bigfloat>(diff))
                       * pow(r_crossing, diff);
      }

  Partial_Fraction fraction(dot(derivs_around_rho, h_infinity));
  
  Timer &r_delta_timer(timers.add_and_start(timer_prefix + "r_delta"));
  std::vector<std::vector<boost::math::tools::polynomial<Bigfloat>>> r_delta(
    r_delta_matrices(derivs, r_crossing, n_max));
  r_delta_timer.stop();

  std::vector<std::vector<Delta_Fraction>> result(L_max+1);

  for(int64_t L=0; L<=L_max; ++L)
    {
      fraction.residues.clear();

      // for(size_t r=0; r<alpha[L].size(); ++r)
      //   {
      //     size_t oo(0);
      //     for(auto &a: alpha[L][r])
      //       {
              
      //     ++oo;
      //   }
      // for(auto &a: beta[L][r])
      //   {
      //     std::cout << "residue: " << L << " " << r << " " << oo << " "
      //               << a << "\n";
      //     ++oo;
      //   }
      // for(auto &a: gamma[L][r])
      //   {
      //     std::cout << "residue: " << L << " " << r << " " << oo << " "
      //               << a << "\n";
      //     ++oo;
      //   }
      
      std::vector<std::vector<Bigfloat>> poles(residues.alpha[L].front().size() +
                                               residues.beta[L].front().size() +
                                               residues.gamma[L].front().size());
      for(auto &pole: poles)
        {
          pole.resize(2*n_max,0);
        }

      int64_t oo(0);
      for(size_t o=0; o<residues.alpha[L].front().size(); ++o, ++oo)
        for(int64_t n=0; n<2*n_max; ++n)
          for(size_t m=0; m<residues.alpha[L].size(); ++m)
            {
              poles[oo][n]+=residues.alpha[L][m][o] * derivs_around_rho(n,m);
            }

      for(size_t o=0; o<residues.beta[L].front().size(); ++o, ++oo)
        for(int64_t n=0; n<2*n_max; ++n)
          for(size_t m=0; m<residues.beta[L].size(); ++m)
            {
              poles[oo][n]+=residues.beta[L][m][o] * derivs_around_rho(n,m);
            }

      for(size_t o=0; o<residues.gamma[L].front().size(); ++o, ++oo)
        for(int64_t n=0; n<2*n_max; ++n)
          for(size_t m=0; m<residues.gamma[L].size(); ++m)
            {
              poles[oo][n]+=residues.gamma[L][m][o] * derivs_around_rho(n,m);
            }
      
      for(auto &pole: poles)
        {
        for(auto &p: pole)
          std::cout << "pole: " << L << " " << p << "\n";
        std::cout << "\n";
        }
      
      // for(size_t r=0; r<alpha[L].size(); ++r)
      //   {
      //     for(auto &pole: poles)
      //       {
      //         poles.resize(alpha[L][r].size() + beta[L][r].size() + gamma[L][r].size());
      //       }
      //   }
      
          // size_t oo(0);
          // for(auto &a: alpha[L][r])
          //   {
          //     std::cout << "residue: " << L << " " << r << " " << oo << " "
          //               << a << "\n";
          //     ++oo;
          //   }
          // for(auto &a: beta[L][r])
          //   {
          //     std::cout << "residue: " << L << " " << r << " " << oo << " "
          //               << a << "\n";
          //     ++oo;
          //   }
          // for(auto &a: gamma[L][r])
          //   {
          //     std::cout << "residue: " << L << " " << r << " " << oo << " "
          //               << a << "\n";
          //     ++oo;
          //   }
      // for(size_t n=0; n<derivs_around_rho.row_size; ++n)
      //   {


      //     Bigfloat element(0);
          
      //   for(size_t m = 0; m < derivs_around_rho.column_size; ++m)
      //     {
      //       element+=derivs_around_rho(n,m)*residues.alpha
      //     }
    }
  
  // std::list<std::thread> threads;
  // for(size_t thread_rank = 0; thread_rank < num_threads; ++thread_rank)
  //   {
  //     Timer &thread_timer(timers.add_and_start(timer_prefix + "thread_"
  //                                              +
  //                                              std::to_string(thread_rank)));
  //     threads.emplace_back(
  //       [&](const size_t &thread_rank, Timer &timer) {
  //         for(size_t index = thread_rank; index < blocks.size();
  //             index += num_threads)
  //           {
  //             result[index] = restore_r_delta(blocks[index], r_delta,
  //             derivs);
  //           }
  //         timer.stop();
  //       },
  //       thread_rank, std::ref(thread_timer));
  //   }
  // for(auto &thread : threads)
  //   {
  //     thread.join();
  //   }
  return result;
}
