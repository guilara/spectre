// Distributed under the MIT License.
// See LICENSE.txt for details.
using Kerr = WrappedGr<gr::Solutions::KerrSchild>;
#include "Stages.inc"
struct Variational {
  const Kerr& bg;
  StencilOptions stencil;
  bool analytic;
  mutable std::vector<size_t> order{};
  mutable std::array<std::vector<size_t>, 2> side{};
  template <class S>
  void operator()(const S& s, S& out, double t) const {
    result.calls++;
    Vars y{};
    std::copy_n(s.begin(), 7, y.begin());
    auto f = geodesic_rhs(bg, y, t, make_not_null(&order)).value();
    std::copy(f.begin(), f.end(), out.begin());
    std::optional<variation::Fields> fields;
    if (analytic || s.size() > 21)
      fields.emplace(y);
    for (size_t k = 7; k < s.size(); k += 7) {
      Vars w{};
      std::copy_n(s.begin() + k, 7, w.begin());
      for (size_t i = 0; i < 3; i++)
        w[i] *= stencil.length_scale;
      Vars v{};
      if ((k < 21) == analytic)
        v = fields->rate(y, w, f);
      else
        v = numerical_column_rates(bg, y, w, t, stencil, make_not_null(&side))
                .value();
      for (size_t i = 0; i < 3; i++)
        v[i] *= 1. / stencil.length_scale;
      std::copy(v.begin(), v.end(), out.begin() + k);
    }
  }
};
template <class S>
void dump(const S& s, const Kerr& bg, double t, double length,
          const BeamVars& launch) {
  auto& r = result;
  std::vector<double> buf{r.tries, r.accepted, r.would, r.minimum, r.central,
                          r.first, r.second,   r.calls, r.passmax, t};
  buf.insert(buf.end(), launch.begin(), launch.end());
  Vars y{};
  std::copy_n(s.begin(), 7, y.begin());
  std::vector<size_t> order;
  auto f = geodesic_rhs(bg, y, t, make_not_null(&order)).value();
  buf.insert(buf.end(), f.begin(), f.end());
  variation::Fields fields(y);
  for (size_t k = 0; k < s.size(); k += 7) {
    Vars w{};
    std::copy_n(s.begin() + k, 7, w.begin());
    if (k)
      for (size_t i = 0; i < 3; i++)
        w[i] *= length;
    buf.insert(buf.end(), w.begin(), w.end());
    buf.push_back(fields.constraint(y, w, k != 0));
  }
  std::ofstream file(std::string(std::getenv("BEAM_PATH")) + "/" +
                         std::to_string(index_in_batch),
                     std::ios::binary);
  file.write(reinterpret_cast<char*>(buf.data()), buf.size() * sizeof(double));
  if (r.keep)
    file.write(reinterpret_cast<char*>(r.history.data()),
               r.history.size() * sizeof(double));
  if (!file)
    throw std::runtime_error("Missing audit file");
}
extern "C" __attribute__((visibility("default"))) void local_rates(
    double a, double eta, const double* data, double* dst) {
  Kerr bg{gr::Solutions::KerrSchild(1., {{0., 0., a}}, {{0., 0., 0.}})};
  Vars y{}, w{};
  std::copy_n(data, 7, y.begin());
  std::copy_n(data + 7, 7, w.begin());
  std::vector<size_t> order;
  std::array<std::vector<size_t>, 2> side;
  auto f = geodesic_rhs(bg, y, 0., make_not_null(&order)).value();
  variation::Fields fields(y, a);
  auto v = fields.rate(y, w, f);
  auto n =
      numerical_column_rates(bg, y, w, 0., {100., eta, 4}, make_not_null(&side))
          .value();
  for (auto& x : {f, v, n})
    dst = std::copy(x.begin(), x.end(), dst);
  auto vars =
      bg.variables(tnsr::I<double, 3, ::Frame::Inertial>{{{y[0], y[1], y[2]}}},
                   0.)
          .value();
  auto save = [&](const variation::Jet& j, double val) {
    *dst++ = j.z;
    *dst++ = val;
  };
  struct B : BackgroundSpacetime {
    using BackgroundSpacetime::DerivInvSpatialMetric;
    using BackgroundSpacetime::DerivLapse;
    using BackgroundSpacetime::DerivShift;
  };
  save(fields.alpha, get(get<gr::Tags::Lapse<double>>(vars)));
  for (size_t i = 0; i < 3; i++) {
    save(fields.alpha.part(i), get<B::DerivLapse>(vars).get(i));
    save(fields.beta[i],
         get<gr::Tags::Shift<double, 3, ::Frame::Inertial>>(vars).get(i));
    for (size_t j = 0; j < 3; j++) {
      save(fields.beta[j].part(i), get<B::DerivShift>(vars).get(i, j));
      save(fields.G[i][j],
           get<gr::Tags::InverseSpatialMetric<double, 3, ::Frame::Inertial>>(
               vars)
               .get(i, j));
      save(fields.K[i][j],
           get<gr::Tags::ExtrinsicCurvature<double, 3, ::Frame::Inertial>>(vars)
               .get(i, j));
      for (size_t k = 0; k < 3; k++)
        save(fields.G[j][k].part(i),
             get<B::DerivInvSpatialMetric>(vars).get(i, j, k));
    }
  }
}
