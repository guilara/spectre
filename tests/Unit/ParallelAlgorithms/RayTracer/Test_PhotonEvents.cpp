// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/PhotonEvents.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/Math.hpp"

namespace ray_tracing {
namespace {
using FlatSpace = WrappedGr<gr::Solutions::Minkowski<3>>;
struct Expanding : FlatSpace {
  int fault = 0;
  std::optional<tuples::tagged_tuple_from_typelist<tags>> variables(
      const tnsr::I<double, 3>& x, double time,
      std::optional<gsl::not_null<std::vector<size_t>*>> hints) const override {
    if (time < -.25) {
      if (fault == 1)
        return std::nullopt;
      if (fault == 2)
        throw std::runtime_error("failed query");
      if (fault == 3)
        throw std::logic_error("provider bug");
    }
    auto f = FlatSpace::variables(x, time, hints);
    const double a = 1. + .1 * time;
    for (size_t i = 0; i < 3; ++i) {
      get<gr::Tags::InverseSpatialMetric<double, 3>>(*f).get(i, i) =
          1. / (a * a);
      get<gr::Tags::ExtrinsicCurvature<double, 3>>(*f).get(i, i) = -.1 * a;
    }
    if (fault == 4)
      get(get<gr::Tags::Lapse<double>>(*f)) = 0.;
    if (fault == 5)
      get<gr::Tags::Shift<double, 3>>(*f).get(0) =
          std::numeric_limits<double>::quiet_NaN();
    return f;
  }
};

void algebra() {
  using namespace PhotonEvents_detail;
  PhotonOptions opt{1.};
  size_t work = 0;
  auto generated = [&](auto position, auto energy) {
    DenseStep step{};
    for (size_t i = 0; i < 9; ++i) {
      const double u = static_cast<double>(i) / 8.;
      step.fraction[i] = u;
      step.state[i][0] = position(u);
      step.state[i][6] = energy(u);
    }
    return step;
  };
  const auto zero = [](double) { return 0.; };
  const auto line = [](double u) { return 2. * u; };
  const auto solve = [&](const DenseStep& s) {
    return resolve(s, opt, true, false, work);
  };
  auto s = generated(line, zero);
  CHECK_FALSE(solve(generated(zero, zero)));
  CHECK_FALSE(solve(generated([](double u) { return 2. - 2. * u; }, zero)));
  CHECK(solve(s)->fraction == approx(.5));
  CHECK(
      solve(generated([](double u) { return 4. * u - 2.; }, zero))->fraction ==
      approx(.75));
  opt.escape_radius = .75;
  CHECK(solve(s)->stop == PhotonStop::EscapeRadius);
  opt.escape_radius = 1.25;
  CHECK(solve(s)->stop == PhotonStop::Source);
  opt.escape_radius = 1.;
  const auto tie = solve(s);
  REQUIRE(tie);
  CHECK(tie->source);
  CHECK(tie->escape);
  opt.escape_radius = std::nextafter(1., 2.);
  CHECK(solve(s)->stop == PhotonStop::Ambiguous);
  opt.escape_radius.reset();
  opt.energy_limit = 0.;
  CHECK_FALSE(solve(generated(zero, zero)));
  CHECK_FALSE(solve(generated(zero, [](double u) { return u - 1.; })));
  CHECK_FALSE(solve(generated(zero, [](double u) { return -square(u - .5); })));
  auto rise = solve(generated(zero, line));
  REQUIRE(rise);
  CHECK(rise->fraction == 0.);
  CHECK(rise->energy);
  auto hidden =
      solve(generated(zero, [](double u) { return (u - .25) * (.75 - u); }));
  REQUIRE(hidden);
  CHECK(hidden->fraction == approx(.25));
  // Both roots lie strictly between consecutive dense sample times.
  const auto narrow = solve(
      generated(zero, [](double u) { return (u - .28125) * (.3125 - u); }));
  REQUIRE(narrow);
  CHECK(narrow->fraction == approx(.28125));
  const auto multiple = solve(generated(
      zero, [](double u) { return (u - .25) * (u - .5) * (u - .75); }));
  REQUIRE(multiple);
  CHECK(multiple->fraction == approx(.25));
  CHECK(solve(generated(zero, [](double u) { return u * u; }))->fraction == 0.);
  const auto near = solve(
      generated([](double u) { return 1. + 1.e-15 - square(u - .5); }, zero));
  REQUIRE(near);
  CHECK(near->stop == PhotonStop::Ambiguous);
  auto coincident = solve(generated(line, [](double u) { return u - .5; }));
  REQUIRE(coincident);
  CHECK(coincident->source);
  CHECK(coincident->energy);
  auto tangent =
      solve(generated([](double u) { return 1. - square(u - .5); }, zero));
  REQUIRE(tangent);
  CHECK(tangent->stop == PhotonStop::Ambiguous);
  CHECK(tangent->grazing);
  s.state[2][0] = 8.;
  CHECK(solve(s)->stop == PhotonStop::Ambiguous);
  s.fraction[2] = 0.;
  CHECK(solve(s)->stop == PhotonStop::Ambiguous);
  opt.max_root_work = work + 2;
  CHECK(solve(generated(line, zero))->stop == PhotonStop::RootLimit);
}

void flat_cases() {
  FlatSpace flat{};
  const PhotonState y{0., 0., 0., -1., 0., 0., 0.};
  PhotonOptions o{1.};
  o.abs_tol = 4.;
  const auto trace = [&]() { return trace_photon(flat, y, 3., 2., o); };
  const auto r = trace();
  REQUIRE(r.event);
  CHECK(r.visibility == SourceVisibility::Reached);
  CHECK(r.event->epoch == approx(2.));
  CHECK(r.event->state[0] == approx(1.));
  CHECK(r.elapsed == approx(1.));
  CHECK(r.safe->epoch == 3.);
  CHECK(r.searched[1] == r.event->epoch);
  CHECK(r.at_source);
  CHECK(r.outward);
  CHECK(r.accepted == 1);
  CHECK(r.time_uncertainty < 1.e-9);
  const auto final = trace_photon(flat, y, 3., 1., o);
  CHECK(final.at_time_limit);
  CHECK(final.stop == PhotonStop::Source);
  o.emission = std::array{2., 3.};
  CHECK(trace().at_support_end);
  CHECK(trace().stop == PhotonStop::Source);
  o.emission = std::array{1., 2.};
  CHECK(trace().stop == PhotonStop::Source);
  o.emission = std::array{1., 1.5};
  CHECK(trace().evidence == SourceEvidence::SearchedSupport);
  o.emission = std::array{0., 1.5};
  const auto incomplete = trace();
  CHECK(incomplete.stop == PhotonStop::TimeLimit);
  CHECK(incomplete.visibility == SourceVisibility::Unknown);
  o.emission = std::array{2., 2.};
  CHECK(trace().visibility == SourceVisibility::Reached);
  o.emission = std::array{4., 5.};
  CHECK(trace().evidence == SourceEvidence::EmptySupport);
  o.emission = std::array{5., 4.};
  CHECK_THROWS_AS(trace(), std::invalid_argument);
  o.emission.reset();
  o.escape_radius = .75;
  CHECK(trace().stop == PhotonStop::EscapeRadius);
  o.escape_radius = 1.;
  const auto simultaneous = trace();
  CHECK(simultaneous.at_source);
  CHECK(simultaneous.at_escape);
  CHECK(simultaneous.visibility == SourceVisibility::Reached);
  o.escape_radius = std::nextafter(1., 2.);
  const auto ambiguous = trace();
  CHECK(ambiguous.ambiguous);
  CHECK(ambiguous.visibility == SourceVisibility::Unknown);
  CHECK_FALSE(ambiguous.event);
  o.escape_radius.reset();
  o.energy_limit = -1.;
  CHECK(trace().elapsed == 0.);
  o.energy_limit.reset();
  CHECK(trace_photon(flat, {}, 0., 1., o).stop == PhotonStop::InvalidData);
  auto launch = y;
  launch[0] = 1.;
  CHECK(trace_photon(flat, launch, 0., 2., o).elapsed == 0.);
  launch[3] = 0.;
  launch[4] = 1.;
  CHECK(trace_photon(flat, launch, 0., 2., o).grazing);
  // A transverse crossing can be poorly conditioned for derivatives.
  const double offset = std::sqrt(1. - 2.5e-7);
  const auto shallow =
      trace_photon(flat, {0., offset, 0., -1., 0., 0., 0.}, 0., 1., o);
  REQUIRE(shallow.event);
  CHECK(shallow.grazing);
  CHECK(shallow.stop == PhotonStop::Source);
  CHECK(std::abs(shallow.elapsed - .0005) < 1.e-10);
  CHECK(trace_photon(flat, {1., 0., 0., -.0005, offset, 0., 0.}, 0., 1., o)
            .grazing);
  o.max_trials = 0;
  CHECK(trace().stop == PhotonStop::TrialLimit);
  o.max_trials = 5;
  o.max_queries = 2;
  auto missing = trace();
  CHECK(missing.stop == PhotonStop::QueryLimit);
  CHECK(missing.queries == 2);
  CHECK_FALSE(missing.event);
  CHECK(missing.diagnostic_epoch.has_value());
  o.max_queries = 100;
  o.max_root_work = 0;
  CHECK(trace().stop == PhotonStop::RootLimit);
  o.rel_tol = 0.;
  CHECK_THROWS_AS(trace(), std::invalid_argument);
  o.rel_tol = 1.e-6;
  o.radius = 0.;
  CHECK_THROWS_AS(trace(), std::invalid_argument);
}

void expanding_cases() {
  Expanding bg{};
  PhotonOptions o{4.95};
  o.abs_tol = o.rel_tol = 1.e-11;
  o.energy_limit = .5;
  const auto trace = [&]() {
    return trace_photon(bg, {0., 0., 0., -1., 0., 0., 0.}, 0., 9.96, o);
  };
  const auto source = trace();
  CHECK(source.stop == PhotonStop::Source);
  CHECK(std::abs(source.elapsed - 10. * (1. - std::exp(-.495))) < 2.e-8);
  o.radius = 5.1;
  auto limited = trace();
  REQUIRE(limited.event);
  CHECK(limited.stop == PhotonStop::EnergyLimit);
  CHECK(limited.visibility == SourceVisibility::Unknown);
  CHECK(limited.event->state[6] == approx(.5));
  CHECK(limited.rejected > 0);
  o.energy_limit.reset();
  CHECK(trace().stop == PhotonStop::Source);
  o.radius = 52.;
  o.energy_limit = 5.;
  CHECK(trace().stop == PhotonStop::EnergyLimit);
  o.energy_limit.reset();
  CHECK(trace().event->state[6] == approx(5.2));
  bg.fault = 1;
  auto fail = trace();
  CHECK(fail.stop == PhotonStop::Unavailable);
  REQUIRE(fail.diagnostic_epoch);
  CHECK(*fail.diagnostic_epoch < fail.safe->epoch);
  CHECK_FALSE(fail.event);
  bg.fault = 2;
  CHECK(trace().stop == PhotonStop::Failed);
  bg.fault = 3;
  CHECK_THROWS_AS(trace(), std::logic_error);
  for (int i : {4, 5}) {
    bg.fault = i;
    CHECK(trace().stop == PhotonStop::InvalidData);
  }
  bg.fault = 0;
  CHECK(trace().visibility == SourceVisibility::Reached);
}
void holes() {
  WrappedGr<gr::Solutions::KerrSchild> hole{
      gr::Solutions::KerrSchild{1., {0., 0., 0.}, {0., 0., 0.}}};
  PhotonOptions o{100.};
  o.abs_tol = o.rel_tol = 1.e-11;
  const auto radial = [&](double r, double sign) {
    return trace_photon(hole,
                        {r, 0., 0., sign * std::sqrt(1. + 2. / r), 0., 0., 0.},
                        16.59321112642601, 220., o);
  };
  // Use the binary64 momentum returned by Camera for the generator.
  const auto generator =
      trace_photon(hole, {2., 0., 0., 1.4142135623730949, 0., 0., 0.},
                   16.59321112642601, 220., o);
  REQUIRE(generator.event);
  CHECK(generator.stop == PhotonStop::EnergyLimit);
  CHECK(generator.visibility == SourceVisibility::Unknown);
  CHECK(std::abs(generator.elapsed - 20.) < 1.e-9);
  CHECK(generator.event->state[0] == approx(2.));
  for (double r : {10., 2., 1.5}) {
    const auto visible = radial(r, -1.);
    REQUIRE(visible.stop == PhotonStop::Source);
    CHECK(std::abs(visible.elapsed - (100. - r)) < 2.e-8);
    CHECK(radial(r, 1.).visibility == SourceVisibility::Unknown);
  }
  // The oracle selects the two sides of the critical cone at r=2.
  // The generic tracer cannot prove darkness on the disconnected side.
  for (double delta : {-1.e-9, 1.e-9}) {
    const double mu = -23. / 31. + delta;
    const double energy = (1.5 + .5 * mu) / std::sqrt(2.);
    const auto edge = trace_photon(hole,
                                   {2., 0., 0., (-.5 - 1.5 * mu) / energy, 0.,
                                    -std::sqrt(1. - mu * mu) / energy, 0.},
                                   16.59321112642601, 220., o);
    CHECK(edge.visibility ==
          (delta > 0. ? SourceVisibility::Reached : SourceVisibility::Unknown));
  }
  o.energy_limit = .06637895930197166;
  const auto hidden = trace_photon(
      hole, {10., 0., 0., .91112032476529781, 0., -.55517246104219575, 0.}, 0.,
      220., o);
  REQUIRE(hidden.stop == PhotonStop::EnergyLimit);
  CHECK(std::abs(hidden.elapsed - 8.1467646) < 2.e-7);
  WrappedGr<gr::Solutions::KerrSchild> kerr{
      gr::Solutions::KerrSchild{1., {0., 0., .5}, {0., 0., 0.}}};
  o.energy_limit = 5.;
  // Spherical parent 3 at phase .37, rotated about the spin axis.
  for (double angle :
       {0., .58687401635883307 - .37, 1.2900715845526252 - .37}) {
    const double c = std::cos(angle), s = std::sin(angle);
    const double x = 6.5429189402525925, y = 2.5377572266243078;
    const double a = 1.1132642048684518, b = -.061263600294746104;
    const auto result = trace_photon(kerr,
                                     {x * c - y * s, y * c + x * s, 0.,
                                      a * c - b * s, b * c + a * s, 0., 0.},
                                     .625, 60., o);
    REQUIRE(result.stop == PhotonStop::EnergyLimit);
    CHECK(std::abs(result.elapsed - 33.56396893924) < 2.e-9);
    CHECK(result.event->state[6] == approx(5.));
  }
}
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.PhotonEvents",
                  "[Unit][ParallelAlgorithms]") {
  algebra();
  flat_cases();
  expanding_cases();
  holes();
}
}  // namespace
}  // namespace ray_tracing
