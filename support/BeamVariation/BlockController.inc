// Distributed under the MIT License.
// See LICENSE.txt for details.
using Kerr = WrappedGr<gr::Solutions::KerrSchild>;
namespace oi = boost::numeric::odeint;
beam_error::Settings resolved(beam_error::Pair{1.e-10, 1.e-10});
thread_local size_t index_in_batch;
thread_local beam_error::Audit result;
void set_beam_index(size_t p) { index_in_batch = p; }
std::array<std::vector<double>, 72> records;
extern "C" __attribute__((visibility("default"))) int configure_blocks(
    const double* pairs, size_t n) {
  if (n != 12 || pairs == nullptr)
    return 0;
  beam_error::Groups groups{};
  for (size_t i = 0; i < 6; ++i)
    groups[i] = {pairs[2 * i], pairs[2 * i + 1]};
  try {
    resolved = beam_error::Settings(groups);
  } catch (const std::invalid_argument&) {
    return 0;
  }
  for (auto& v : records)
    v.clear();
  return 1;
}
extern "C" __attribute__((visibility("default"))) size_t
block_record(size_t i, double* dst) {
  const auto& v = records.at(i);
  if (dst != nullptr)
    std::copy(v.begin(), v.end(), dst);
  return v.size();
}
struct DriverError {
  double atol, rtol;
  template <class A, class S>
  double error(A& alg, const S& x, const S& f, S& err, double dt) const {
    S raw{};
    if (result.trace)
      raw = err;
    double ratio{};
    if (result.legacy) {
      oi::default_error_checker<double, A, oi::default_operations> base(atol,
                                                                        rtol);
      ratio = base.error(alg, x, f, err, dt);
    } else
      ratio = beam_error::normalize(resolved, x, f, err, dt);
    result.observe(x, f, raw, err, dt);
    return ratio;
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
