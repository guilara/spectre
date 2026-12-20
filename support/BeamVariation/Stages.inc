// Distributed under the MIT License.
// See LICENSE.txt for details.
using Pair = std::array<double, 35>;
namespace oi = boost::numeric::odeint;
struct Stats {
  double tries{}, accepted{}, would{}, minimum{1e99}, central{}, first{},
      second{}, calls{}, passmax{};
  std::vector<double> history{};
  bool keep{};
};
thread_local Stats result;
thread_local size_t index_in_batch;
void set_beam_index(size_t p) { index_in_batch = p; }
struct DriverError {
  double atol, rtol;
  template <class A, class S>
  double error(A& algebra, const S& x, const S& f, S& err, double dt) const {
    oi::default_error_checker<double, A, oi::default_operations> base(atol,
                                                                      rtol);
    base.error(algebra, x, f, err, dt);
    auto it = std::max_element(err.begin(), err.begin() + 21);
    double passenger = *std::max_element(err.begin(), err.begin() + 7);
    if constexpr (std::tuple_size_v<S> == 35)
      passenger =
          std::max(passenger, *std::max_element(err.begin() + 21, err.end()));
    auto& r = result;
    r.tries++;
    if (*it <= 1) {
      r.accepted++;
      if (passenger > 1)
        r.would++;
      r.passmax = std::max(r.passmax, passenger);
      r.minimum = std::min(r.minimum, std::abs(dt));
      if (it - err.begin() < 7)
        r.central++;
      else if (it - err.begin() < 14)
        r.first++;
      else
        r.second++;
      if (r.keep) {
        r.history.insert(r.history.end(),
                         {dt, *it, passenger, double(it - err.begin())});
        r.history.insert(r.history.end(), x.begin(), x.end());
      }
    }
    return *it;
  }
};
template <class S>
auto controller(double a, double r) {
  using RK = oi::runge_kutta_dopri5<S>;
  if constexpr (std::tuple_size_v<S> == 7)
    return oi::make_dense_output(a, r, RK{});
  else {
    using C = oi::controlled_runge_kutta<RK, DriverError>;
    return oi::dense_output_runge_kutta<C>(C(DriverError{a, r}));
  }
}
