// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <boost/numeric/odeint/util/odeint_error.hpp>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing::RayTracer_detail {
namespace {
struct Probe {
  double time;
  size_t lane;
  double y;
  std::vector<size_t> previous;
  size_t capacity;
};

// Used only for synchronous solves and a single-pixel submission.
struct Lookup : WrappedGr<gr::Solutions::Minkowski<3>> {
  enum class Mode { Flat, Shrink, Missing, SideError, Unexpected, Rapid, Jump };
  Mode mode = Mode::Flat;
  std::vector<Probe>* probes = nullptr;

  std::optional<tuples::tagged_tuple_from_typelist<tags>> variables(
      const tnsr::I<double, 3, Frame>& x, const double time,
      const std::optional<gsl::not_null<std::vector<size_t>*>> order)
      const override {
    if (order.has_value()) {
      const double y = get<1>(x);
      const double z = get<2>(x);
      const size_t lane = y > 0. ? 1 : y < 0. ? 2 : z > 0. ? 3 : z < 0. ? 4 : 0;
      auto& ids = **order;
      probes->push_back({time, lane, y, ids, ids.capacity()});
      ids = {0, 1, 2, 3, 4};
      std::swap(ids.front(), ids.at(lane));
      if (mode == Mode::Missing or (mode == Mode::Shrink and y > .1)) {
        return std::nullopt;
      }
      if (lane != 0 and mode == Mode::SideError) {
        throw std::runtime_error("side");
      }
      if (mode == Mode::Unexpected) {
        throw std::logic_error("unexpected");
      }
    }
    auto fields = WrappedGr::variables(x, time);
    if (mode == Mode::Jump) {
      if (probes->size() > 14) {
        throw std::logic_error("unexpected retry evaluations");
      }
      get(get<gr::Tags::Lapse<double>>(*fields)) = time == 0x1p53 ? 1. : 1.e6;
    }
    if (mode == Mode::Rapid) {
      get(get<gr::Tags::Lapse<double>>(*fields)) = 2. + sin(4000. * time);
    }
    return fields;
  }
};

bool continuous(const std::vector<Probe>& probes, const size_t lanes) {
  std::array<size_t, 5> counts{};
  for (const auto& p : probes) {
    if (p.lane >= lanes) {
      return false;
    }
    if (gsl::at(counts, p.lane)++ == 0) {
      if (not p.previous.empty()) {
        return false;
      }
    } else if (p.previous.size() != 5 or p.previous.front() != p.lane) {
      return false;
    }
  }
  for (size_t i = 0; i < lanes; ++i) {
    if (gsl::at(counts, i) < 2) {
      return false;
    }
  }
  return true;
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.HintHistory",
                  "[Unit][ParallelAlgorithms]") {
  std::vector<Probe> probes{};
  Lookup lookup{};
  lookup.probes = &probes;
  const BackgroundSpacetime& background = lookup;
  TraceOptions options{};
  Vars ray{};
  const auto ordinary = [&]() {
    probes.clear();
    ray = {0., 0., 0., 1., 0., 0., 0.};
    return integrate_ray(make_not_null(&ray), 0., .002, background, options,
                         std::nullopt, 0);
  };
  lookup.mode = Lookup::Mode::Unexpected;
  CHECK_THROWS_AS(ordinary(), std::logic_error);
  REQUIRE(probes.size() == 1);
  lookup.mode = Lookup::Mode::Flat;
  CHECK(ordinary() == RayStatus::TimeLimitReached);
  CHECK(continuous(probes, 1));
  CHECK(ray[0] == approx(.002));
  CHECK(probes.size() == 14);
  lookup.mode = Lookup::Mode::Rapid;
  CHECK(ordinary() == RayStatus::TimeLimitReached);
  REQUIRE(probes.size() > 7);
  // DOPRI5 ends its first attempt with two endpoint stages. A smaller
  // subsequent stage time demonstrates a rejected forward step.
  CHECK(probes[5].time == probes[6].time);
  CHECK(probes[7].time < probes[6].time);
  size_t rejections = 0;
  for (size_t i = 1; i < probes.size(); ++i) {
    if (probes[i].time < probes[i - 1].time) {
      ++rejections;
      REQUIRE(i >= 2);
      CHECK(probes[i - 1].time == probes[i - 2].time);
    }
  }
  CHECK(rejections > 0);
  CHECK(continuous(probes, 1));
  CHECK(ray[0] == approx(.004 + (1. - cos(8.)) / 4000.).margin(2.e-5));

  const auto augmented = [&]() {
    probes.clear();
    BeamVars beam{};
    beam[3] = 1.;
    beam[8] = 1.;
    beam[16] = 1.;
    CrossingSearch search{
        .radius = 1., .grazing_tolerance = 1.e-8, .num_samples = 2};
    return integrate_light_beam(make_not_null(&beam), 0., .002, background,
                                options, {1., .125, 1}, make_not_null(&search));
  };
  lookup.mode = Lookup::Mode::Missing;
  CHECK_THROWS_AS(augmented(), BackgroundUnavailable);
  REQUIRE(probes.size() == 1);
  CHECK(probes.front().lane == 0);
  lookup.mode = Lookup::Mode::SideError;
  CHECK_THROWS_AS(augmented(), BeamSideUnavailable);
  REQUIRE(probes.size() == 2);
  CHECK(probes.back().lane == 1);
  lookup.mode = Lookup::Mode::Shrink;
  CHECK(augmented() == RayStatus::TimeLimitReached);
  REQUIRE(continuous(probes, 5));
  REQUIRE(probes.size() == 84);
  for (size_t i = 0; i < probes.size(); i += 6) {
    CHECK(probes[i].lane == 0);
    CHECK(probes[i + 1].y == .125);
    CHECK(probes[i + 2].y == .0625);
    CHECK(probes[i + 3].y == -.0625);
    CHECK(probes[i + 4].lane == 3);
    CHECK(probes[i + 5].lane == 4);
  }
  std::swap(probes[9].previous, probes[10].previous);
  CHECK_FALSE(continuous(probes, 5));
  lookup.mode = Lookup::Mode::Flat;
  CHECK(augmented() == RayStatus::TimeLimitReached);
  REQUIRE(continuous(probes, 5));
  REQUIRE(probes.size() == 70);
  for (size_t i = 5; i < probes.size(); ++i) {
    CHECK(probes[i].capacity >= 5);
    CHECK(probes[i].time == probes[i - i % 5].time);
  }
  probes[6].previous.clear();
  CHECK_FALSE(continuous(probes, 5));
  probes.clear();
  std::array<std::vector<size_t>, 2> sides{{{1, 0}, {0, 1}}};
  const auto original = sides;
  const auto rate =
      numerical_column_rates(background, ray, {0., 0., 0., 0., 0., 0., 1.}, 0.,
                             {1., .125, 1}, make_not_null(&sides));
  REQUIRE(rate.has_value());
  CHECK(*rate == Vars{});
  CHECK(sides == original);
  CHECK(probes.empty());

  // A side failure must restart at the launch with an empty center hint.
  Camera camera{{{0., 0., 0.}},
                {{1., 0., 0.}},
                {{0., 0., 1.}},
                PerspectiveProjection{{{60., 60.}}},
                {{3, 3}},
                true,
                0.,
                0.,
                1,
                2.,
                false,
                {{0., 0., 0.}}};
  lookup.mode = Lookup::Mode::SideError;
  const auto beams = trace_light_beams(
      make_not_null(&lookup), make_not_null(&camera), 0, {{1., 1.}}, options,
      {.target_radius = 1., .length_scale = 1.});
  REQUIRE(beams.size() == 1);
  CHECK(beams[0].status == LightBeamStatus::Unavailable);
  CHECK(beams[0].ray_status == RayStatus::Escaped);
  CHECK(std::isnan(beams[0].sky_jacobian[0][0]));
  CHECK(beams[0].sky_direction[0] == approx(1.));
  REQUIRE(probes.size() > 4);
  REQUIRE(probes.back().time != 0.);
  size_t launches = 0;
  for (const auto& p : probes) {
    if (p.time == 0. and p.previous.empty()) {
      ++launches;
    }
  }
  CHECK(launches == 6);
  size_t restart = 0;
  for (size_t i = 1; i < probes.size(); ++i) {
    if (probes[i].time == 0. and probes[i - 1].time != 0.) {
      CHECK(restart == 0);
      restart = i;
    }
  }
  REQUIRE(restart > 0);
  REQUIRE(restart + 1 < probes.size());
  CHECK(probes[restart].previous.empty());
  CHECK(probes[restart + 1].previous == std::vector<size_t>{0, 1, 2, 3, 4});
}
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.IntegrateRay",
                  "[Unit][ParallelAlgorithms]") {
  const WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  CHECK(is_recoverable(std::runtime_error("local")));
  CHECK(is_recoverable(boost::numeric::odeint::step_adjustment_error("step")));
  CHECK_FALSE(is_recoverable(std::overflow_error("invariant")));
  const Vars state{2., -3., 4., .6, -.8, 0., 17.};
  std::vector<size_t> order{};
  const auto rhs = geodesic_rhs(flat, state, 1., make_not_null(&order));
  REQUIRE(rhs.has_value());
  CHECK(*rhs == Vars{{.6, -.8, 0., 0., 0., 0., 0.}});
  std::array<std::vector<size_t>, 2> sides{};
  const StencilOptions stencil{2., .125, 0};
  const auto rate =
      numerical_column_rates(flat, state, {0., 0., 0., 0., 0., 1., 0.}, 1.,
                             stencil, make_not_null(&sides));
  REQUIRE(rate.has_value());
  CHECK(*rate == Vars{{0., 0., 1., 0., 0., 0., 0.}});
  const auto energy =
      numerical_column_rates(flat, state, {0., 0., 0., 0., 0., 0., 3.}, 1.,
                             stencil, make_not_null(&sides));
  REQUIRE(energy.has_value());
  CHECK(*energy == Vars{});
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.DenseEvents",
                  "[Unit][ParallelAlgorithms]") {
  const WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  // The affine solution has zero local truncation error. Choose the
  // initial step larger than the interval so both events share a step.
  TraceOptions options{};
  options.abs_tol = 4.;
  options.escape_radius = .25;
  options.num_output_steps = 5;
  RayTraces history("straight", 1, 5);
  for (double sign : {-1., 1.}) {
    for (double energy : {0., 6.}) {
      Vars state{0., 0., 0., 1., 0., 0., energy};
      CrossingSearch search{
          .radius = .625, .grazing_tolerance = 1.e-12, .num_samples = 4};
      const auto status =
          integrate_ray(make_not_null(&state), 3., sign, flat, options, history,
                        0, make_not_null(&search));
      for (size_t i = 0; i < 5; ++i) {
        CHECK(history(0, i, 0) == approx(sign * i / 4.));
        CHECK(history(0, i, 6) == approx(energy));
      }
      if (energy > 5.) {
        CHECK(status == RayStatus::Captured);
        CHECK_FALSE(search.time.has_value());
      } else {
        CHECK(status == RayStatus::Escaped);
        REQUIRE(search.time.has_value());
        CHECK(*search.time == approx(3. + sign * .625));
        CHECK(state[0] == approx(sign * .625));
        CHECK_FALSE(search.grazing);
      }
    }
  }
  Vars state{0., 0., 0., 1., 0., 0., 0.};
  CrossingSearch distant{.radius = 2., .grazing_tolerance = 1.e-12};
  CHECK(integrate_ray(make_not_null(&state), 0., 1., flat, options, history, 0,
                      make_not_null(&distant)) == RayStatus::Escaped);
  CHECK_FALSE(distant.time.has_value());
  options.escape_radius.reset();
  CHECK(integrate_ray(make_not_null(&state), 1., .125, flat, options, history,
                      0) == RayStatus::TimeLimitReached);
  CHECK(state[0] == approx(1.125));
}
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.InvalidInterval",
                  "[Unit][ParallelAlgorithms]") {
  const WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  const double epoch = 0x1p53;
  TraceOptions options{};
  options.abs_tol = .0625;
  options.rel_tol = 1.e-20;
  options.num_output_steps = 3;
  options.max_redshift = -1.;
  const RayTraces history("invalid", 1, 3);
  for (const double sign : {-1., 1.}) {
    Vars ray{0., 0., 0., 1., 0., 0., 0.};
    CrossingSearch search{
        .radius = .125, .grazing_tolerance = 1.e-6, .num_samples = 2};
    for (const double duration : {.25, 4.}) {
      history(0, 1, 0) = 42.;
      history(0, 2, 0) = 43.;
      CHECK_THROWS_AS(
          integrate_ray(make_not_null(&ray), epoch, sign * duration, flat,
                        options, history, 0, make_not_null(&search)),
          std::runtime_error);
      CHECK(ray[0] == 0.);
      CHECK_FALSE(search.time.has_value());
      CHECK(history(0, 1, 0) == 42.);
      CHECK(history(0, 2, 0) == 43.);
    }
  }
  options.num_output_steps = 0;
  options.rel_tol = 1.e308;
  Vars ray{10., 0., 0., 1., 0., 0., 0.};
  CHECK_THROWS_AS(integrate_ray(make_not_null(&ray), 0., 1., flat, options,
                                std::nullopt, 0),
                  std::runtime_error);
  CHECK(ray[0] == 10.);
  for (const size_t slot : std::array<size_t, 2>{13, 20}) {
    BeamVars beam{};
    beam[3] = 1.;
    beam.at(slot) = 10.;
    CrossingSearch search{
        .radius = .5, .grazing_tolerance = 1.e-6, .num_samples = 2};
    CHECK_THROWS_AS(
        integrate_light_beam(make_not_null(&beam), 0., 1., flat, options,
                             {1., 1.e-5, 1}, make_not_null(&search)),
        std::runtime_error);
    CHECK_FALSE(search.time.has_value());
    CHECK(beam[0] == 0.);
  }
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.TimeProgress",
                  "[Unit][ParallelAlgorithms]") {
  const WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  const double epoch = 0x1p53;
  TraceOptions options{};
  options.abs_tol = 16.;
  options.rel_tol = 1.e-20;
  for (const double dt : {-1., 0., 2.}) {
    Vars state{0., 0., 0., 1., 0., 0., 0.};
    CHECK(integrate_ray(make_not_null(&state), epoch, dt, flat, options,
                        std::nullopt, 0) == RayStatus::TimeLimitReached);
    CHECK(state[0] == approx(dt));
  }
  // The initial step of two advances by one ULP. The jump in lapse at
  // the endpoint forces rejection and shrinkage below half an ULP.
  std::vector<Probe> probes{};
  Lookup lookup{};
  lookup.probes = &probes;
  lookup.mode = Lookup::Mode::Jump;
  const BackgroundSpacetime& background = lookup;
  options.abs_tol = 4.;
  Vars state{0., 0., 0., 1., 0., 0., 0.};
  CHECK_THROWS_AS(integrate_ray(make_not_null(&state), epoch, 4., background,
                                options, std::nullopt, 0),
                  std::runtime_error);
  REQUIRE(probes.size() == 7);
  CHECK(probes[0].time == epoch);
  CHECK(probes[6].time == epoch + 2.);
  CHECK(state[0] == 0.);
  options.abs_tol = .0625;
  BeamVars beam{};
  beam[3] = 1.;
  CrossingSearch search{
      .radius = .5, .grazing_tolerance = 1.e-6, .num_samples = 2};
  probes.clear();
  CHECK_THROWS_AS(
      integrate_light_beam(make_not_null(&beam), epoch, -4., background,
                           options, {1., 1.e-5, 1}, make_not_null(&search)),
      std::runtime_error);
  CHECK(probes.empty());
  CHECK_FALSE(search.time.has_value());
}
}  // namespace
}  // namespace ray_tracing::RayTracer_detail
