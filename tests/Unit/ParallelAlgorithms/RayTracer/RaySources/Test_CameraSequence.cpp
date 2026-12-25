// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/CameraSequence.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/Serialization/Serialize.hpp"

namespace ray_tracing {
namespace {
// Flat space with dT/dt = 1+t/8. Record the serial central query after
// each load. Inject faults only for the middle event.
class Clock : public WrappedGr<gr::Solutions::Minkowski<3>> {
 public:
  std::vector<std::array<double, 2>> loads;
  explicit Clock(std::vector<double>& queries) : launches(queries) {}
  std::vector<double>& launches;
  bool fail = false;

  void initialize(std::array<double, 2> bounds) override {
    loads.push_back(bounds);
  }
  std::optional<tuples::tagged_tuple_from_typelist<tags>> variables(
      const tnsr::I<double, 3, Frame>& x, double t,
      std::optional<gsl::not_null<std::vector<size_t>*>> order) const override {
    if (not order and launches.size() < loads.size()) {
      launches.push_back(t);
    }
    if (not order and t == 2. and x.get(1) == 1.) {
      return std::nullopt;
    }
    auto fields =
        WrappedGr<gr::Solutions::Minkowski<3>>::variables(x, t, order);
    get(get<gr::Tags::Lapse<double>>(*fields)) =
        fail and t == 2. ? 0. : 1. + t / 8.;
    return fields;
  }
};

ObserverState event(double t) {
  return {t,
          {t, 0., 0.},
          {1. / (1. + t / 8.), 0., 0., 0.},
          {0., 1., 0., 0.},
          {0., 0., 0., 1.},
          {0., 0., -1., 0.}};
}

SPECTRE_TEST_CASE("Unit.RayTracer.RaySources.CameraSequence",
                  "[Unit][ParallelAlgorithms]") {
  const auto make = [](std::vector<ObserverState> states) {
    return CameraSequence{std::move(states),
                          PerspectiveProjection{{60., 40.}},
                          {1, 1},
                          true,
                          .25};
  };
  const auto a = event(1.), b = event(2.), c = event(4.5);
  CHECK_THROWS_AS(make({}), std::invalid_argument);
  CHECK_THROWS_AS(make({a, a}), std::invalid_argument);
  CHECK_THROWS_AS(make({b, a}), std::invalid_argument);
  auto bad = b;
  bad.position[2] = std::numeric_limits<double>::infinity();
  CHECK_THROWS_AS(make({a, bad}), std::invalid_argument);
  bad = b;
  bad.epoch = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(make({bad}), std::invalid_argument);
  bad = b;
  bad.epoch = 1.e20;
  CHECK_THROWS_AS(make({bad}), std::invalid_argument);
  CHECK(make({a}).size() == 1);
  std::vector<ObserverState> events{a, b, c};
  const auto original = make(events);
  events.clear();
  const auto sequence = serialize_and_deserialize(original);
  CHECK(sequence.size() == 3);
  CHECK(sequence.state(2).position == c.position);
  CHECK_THROWS_AS(sequence.state(3), std::out_of_range);
  CHECK_THROWS_AS(sequence.resolve(3), std::out_of_range);
  std::vector<double> initial;
  Clock clock{initial};
  auto camera = sequence.resolve(2);
  CHECK(camera.num_frames() == 3);
  CHECK_THROWS_AS(camera.time_bounds(1), std::invalid_argument);
  clock.initialize(camera.time_bounds(2));
  camera.initialize(2, clock);
  auto restored = serialize_and_deserialize(camera);
  CHECK_THROWS_AS(restored(0, clock), std::logic_error);
  CHECK_THROWS_AS(restored.initialize(0, clock), std::invalid_argument);
  restored.initialize(2, clock);
  CHECK(restored == camera);
  CHECK(restored.observer_state().epoch == 4.5);
  std::vector<double> epochs;
  Clock bg{epochs};
  using Indices = std::vector<size_t>;
  auto ptr = make_not_null(&bg);
  CHECK_THROWS_AS(trace_sequence(ptr, sequence, Indices{0, 3}),
                  std::out_of_range);
  CHECK_THROWS_AS(trace_sequence(ptr, sequence, std::nullopt, 1, 1),
                  std::invalid_argument);
  CHECK_THROWS_AS(
      trace_sequence(ptr, sequence, Indices{1, 1}, 0, 1, {}, "duplicate.h5"),
      std::invalid_argument);
  CHECK(trace_sequence(ptr, sequence, Indices{}).empty());
  CHECK(bg.loads.empty());
  bg.fail = true;
  CHECK_THROWS_AS(trace_sequence(ptr, sequence), std::runtime_error);
  CHECK(bg.launches == std::vector<double>{1., 2.});
  bg.fail = false;
  TraceOptions options{};
  options.num_output_steps = 3;
  const auto result =
      trace_sequence(ptr, sequence, Indices{2, 1, 0, 2}, 0, 1, options);
  REQUIRE(result.size() == 4);
  CHECK(bg.launches == std::vector<double>{1., 2., 4.5, 2., 1., 4.5});
  REQUIRE(bg.loads.size() == 6);
  for (size_t i = 0; i < result.size(); ++i) {
    const auto& row = result[i];
    const double t = bg.launches[i + 2];
    CHECK(bg.loads[i + 2] == std::array<double, 2>{t - .25, t});
    CHECK(row.epoch == t);
    CHECK(sequence.state(row.frame).epoch == t);
    CHECK(row.first_ray == 0);
    CHECK(row.statuses(0) == RayStatus::TimeLimitReached);
    REQUIRE(row.history.has_value());
    CHECK((*row.history)(0, 0, 0) == t);
    CHECK((*row.history)(0, 0, 6) == 0.);
    CHECK(row.results(0, 0) == approx(t + .25 * (1. + (t - .125) / 8.)));
  }
  const CameraSequence screen{
      {a, b, c}, OrthographicProjection{{2., 1.}}, {3, 1}, false, .25};
  const auto displaced = trace_sequence(ptr, screen);
  REQUIRE(displaced.size() == 3);
  CHECK(displaced[1].statuses(0) == RayStatus::OutsideBackground);
  CHECK(std::isnan(displaced[1].results(0, 0)));
  CHECK(displaced[1].statuses(1) == RayStatus::TimeLimitReached);
  CHECK(displaced[2].statuses(0) == RayStatus::TimeLimitReached);
  CHECK(displaced[2].results(0, 1) == 1.);
}
}  // namespace
}  // namespace ray_tracing
