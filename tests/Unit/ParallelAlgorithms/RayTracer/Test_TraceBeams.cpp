// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "DataStructures/DataBox/Prefixes.hpp"
#include "DataStructures/Matrix.hpp"
#include "DataStructures/TaggedTuple.hpp"
#include "DataStructures/Tensor/EagerMath/CrossProduct.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "IO/H5/Dat.hpp"
#include "IO/H5/File.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "Utilities/FileSystem.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Math.hpp"
#include "Utilities/PrettyType.hpp"
#include "Utilities/Serialization/CharmPupable.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing {
namespace {
using Vector = std::array<double, 3>;
constexpr double target_radius = 40.0;

Vector cross(const Vector& lhs, const Vector& rhs) {
  const auto result =
      cross_product(tnsr::I<double, 3>{lhs}, tnsr::I<double, 3>{rhs});
  return {{get<0>(result), get<1>(result), get<2>(result)}};
}

// Equal, counting NaNs as equal
bool same(const double lhs, const double rhs) {
  return lhs == rhs or (std::isnan(lhs) and std::isnan(rhs));
}

Camera make_camera(const std::array<size_t, 2>& resolution) {
  return Camera{/* position */ {{20.0, 0.0, 0.0}},
                /* focus */ {{0.0, 0.0, 0.0}},
                /* up */ {{0.0, 0.0, 1.0}},
                PerspectiveProjection{{{30.0, 20.0}}},
                resolution,
                /* center_rays */ true,
                /* start_time */ 0.0,
                /* interval */ 0.0,
                /* num_frames */ 1,
                /* integration_time */ 200.0};
}

LightBeamOptions make_beam_options() {
  LightBeamOptions beam_options{};
  beam_options.target_radius = target_radius;
  beam_options.length_scale = target_radius;
  return beam_options;
}

// Flat spacetime that is not available in the box [lower, upper] and throws in
// the box [trap_lower, trap_upper], to produce unavailable and failed beams.
// It is not one of the analytic backgrounds that `background_identifier`
// knows.
class TrapMinkowski : public BackgroundSpacetime {
 public:
  using Frame = ::Frame::Inertial;

  TrapMinkowski() = default;
  explicit TrapMinkowski(CkMigrateMessage* msg) : BackgroundSpacetime(msg) {}
  TrapMinkowski(const Vector& lower_in, const Vector& upper_in,
                const Vector& trap_lower_in, const Vector& trap_upper_in)
      : lower(lower_in),
        upper(upper_in),
        trap_lower(trap_lower_in),
        trap_upper(trap_upper_in) {}

  auto get_clone() const -> std::unique_ptr<BackgroundSpacetime> override {
    return std::make_unique<TrapMinkowski>(lower, upper, trap_lower,
                                           trap_upper);
  }

  // clang-tidy: internal charm++ warnings
  WRAPPED_PUPable_decl_base_template(BackgroundSpacetime,  // NOLINT
                                     TrapMinkowski);
  // NOLINTNEXTLINE(google-runtime-references)
  void pup(PUP::er& p) override { BackgroundSpacetime::pup(p); }

  std::optional<tuples::tagged_tuple_from_typelist<BackgroundSpacetime::tags>>
  variables(
      const tnsr::I<double, 3, Frame>& x, const double /*t*/,
      const std::optional<gsl::not_null<std::vector<size_t>*>> /*block_order*/
      = std::nullopt) const override {
    if (inside(x, trap_lower, trap_upper)) {
      throw std::runtime_error("Trapped");
    }
    if (inside(x, lower, upper)) {
      return std::nullopt;
    }
    using LapseTag = gr::Tags::Lapse<double>;
    using ShiftTag = gr::Tags::Shift<double, 3, Frame>;
    using InvMetricTag = gr::Tags::InverseSpatialMetric<double, 3, Frame>;
    tuples::tagged_tuple_from_typelist<BackgroundSpacetime::tags> result{};
    get(get<LapseTag>(result)) = 1.0;
    get<::Tags::deriv<LapseTag, tmpl::size_t<3>, Frame>>(result) =
        tnsr::i<double, 3, Frame>(0.0);
    get<ShiftTag>(result) = tnsr::I<double, 3, Frame>(0.0);
    get<::Tags::deriv<ShiftTag, tmpl::size_t<3>, Frame>>(result) =
        tnsr::iJ<double, 3, Frame>(0.0);
    get<InvMetricTag>(result) = tnsr::II<double, 3, Frame>(0.0);
    for (size_t i = 0; i < 3; ++i) {
      get<InvMetricTag>(result).get(i, i) = 1.0;
    }
    get<::Tags::deriv<InvMetricTag, tmpl::size_t<3>, Frame>>(result) =
        tnsr::iJJ<double, 3, Frame>(0.0);
    get<gr::Tags::ExtrinsicCurvature<double, 3, Frame>>(result) =
        tnsr::ii<double, 3, Frame>(0.0);
    return result;
  }

  Vector lower{};
  Vector upper{};
  Vector trap_lower{};
  Vector trap_upper{};

 private:
  static bool inside(const tnsr::I<double, 3, Frame>& x, const Vector& low,
                     const Vector& high) {
    bool result = true;
    for (size_t i = 0; i < 3; ++i) {
      result = result and x.get(i) >= gsl::at(low, i) and
               x.get(i) <= gsl::at(high, i);
    }
    return result;
  }
};

PUP::able::PUP_ID TrapMinkowski::my_PUP_ID = 0;  // NOLINT

// Geometric invariants of a valid row: unit source direction, both columns of
// S tangent to the sphere, signed determinant n . (S_1 x S_2), and the Gram
// determinant det(S^T S) equal to det(J)^2. The tolerances are absolute,
// scaled by the size of S, so they hold near singular maps.
void check_invariants(const BeamTable& table, const size_t p,
                      const double tolerance) {
  CAPTURE(p);
  const Vector n{{table.sky_direction(p, 0), table.sky_direction(p, 1),
                  table.sky_direction(p, 2)}};
  std::array<Vector, 2> sky_jacobian{};
  for (size_t a = 0; a < 2; ++a) {
    for (size_t i = 0; i < 3; ++i) {
      gsl::at(gsl::at(sky_jacobian, a), i) = table.sky_jacobian(p, i, a);
    }
  }
  const auto& s1 = sky_jacobian[0];
  const auto& s2 = sky_jacobian[1];
  const double scale = std::max(1.0, magnitude(s1) * magnitude(s2));
  CHECK(std::abs(magnitude(n) - 1.0) < tolerance);
  CHECK(std::abs(dot(n, s1)) < tolerance * std::max(1.0, magnitude(s1)));
  CHECK(std::abs(dot(n, s2)) < tolerance * std::max(1.0, magnitude(s2)));
  const double determinant = table.angular_determinant(p);
  CHECK(std::abs(determinant - dot(n, cross(s1, s2))) < tolerance * scale);
  const double gram = dot(s1, s1) * dot(s2, s2) - square(dot(s1, s2));
  CHECK(std::abs(gram - square(determinant)) < tolerance * square(scale));
  // Escape-radius condition: valid beams stop as escaped on the target sphere
  CHECK(table.ray_status(p) == RayStatus::Escaped);
  const double radius =
      sqrt(square(table.state(p, 0)) + square(table.state(p, 1)) +
           square(table.state(p, 2)));
  CHECK(std::abs(radius - target_radius) < tolerance * target_radius);
}

void remove_file(const std::string& file_name) {
  if (file_system::check_if_file_exists(file_name)) {
    file_system::rm(file_name, true);
  }
}

void test_source_basis() {
  // Ties go to the lowest index
  {
    const auto basis = oriented_source_basis({{0.0, 0.0, 1.0}});
    CHECK_ITERABLE_APPROX(basis[0], (Vector{{1.0, 0.0, 0.0}}));
    CHECK_ITERABLE_APPROX(basis[1], (Vector{{0.0, 1.0, 0.0}}));
  }
  {
    const auto basis = oriented_source_basis({{0.0, -1.0, 0.0}});
    CHECK_ITERABLE_APPROX(basis[0], (Vector{{1.0, 0.0, 0.0}}));
    CHECK_ITERABLE_APPROX(basis[1], (Vector{{0.0, 0.0, 1.0}}));
  }
  {
    // Least aligned axis is z
    const auto basis = oriented_source_basis({{0.6, -0.8, 0.0}});
    CHECK_ITERABLE_APPROX(basis[0], (Vector{{0.0, 0.0, 1.0}}));
  }
  const std::array<Vector, 4> directions{{{{1.0, 2.0, 3.0}},
                                          {{1.0, 1.0, 1.0}},
                                          {{-3.0, 0.5, 2.0}},
                                          {{0.1, -4.0, -0.2}}}};
  for (const auto& direction : directions) {
    const Vector n = direction / magnitude(direction);
    CAPTURE(n);
    const auto basis = oriented_source_basis(n);
    CHECK(magnitude(basis[0]) == approx(1.0));
    CHECK(magnitude(basis[1]) == approx(1.0));
    CHECK(dot(basis[0], n) == approx(0.0));
    CHECK(dot(basis[1], n) == approx(0.0));
    CHECK(dot(basis[0], basis[1]) == approx(0.0));
    CHECK_ITERABLE_APPROX(cross(basis[0], basis[1]), n);
    // det J = n . (S_1 x S_2) for any S_A orthogonal to n
    const Vector s1 = cross(n, {{0.3, -1.2, 0.7}});
    const Vector s2 = cross(n, {{2.0, 0.4, -0.5}});
    const auto jacobian = angular_jacobian(n, {{s1, s2}});
    CHECK(jacobian[0][0] * jacobian[1][1] - jacobian[0][1] * jacobian[1][0] ==
          approx(dot(n, cross(s1, s2))));
  }
}

void test_signed_table() {
  LightBeam beam{};
  beam.status = LightBeamStatus::Valid;
  beam.screen.direction = {0., 0., 1.};
  beam.screen.tangents = {{{1., 0., 0.}, {0., 1., 0.}}};
  beam.sky_direction = {0., 0., 1.};
  beam.sky_jacobian = {{{2., 0., 0.}, {0., -3., 0.}}};
  const auto table = [&beam]() {
    return RayTracer_detail::beam_table({BeamSample{2, {}, 3}}, {3}, {beam}, 0);
  };
  CHECK(table().angular_determinant(0) == -6.);
  beam.sky_jacobian[1][1] = 1.e-15;
  CHECK(table().angular_determinant(0) == 2.e-15);
  beam.sky_jacobian[1][1] = std::numeric_limits<double>::infinity();
  CHECK(std::isnan(table().angular_determinant(0)));
  beam.screen.tangents[0][0] = -1.;
  CHECK_THROWS_WITH(table(),
                    Catch::Matchers::ContainsSubstring("not right-handed"));
}

void test_cache_key() {
  BeamMetadata metadata{};
  metadata.text["Background"] = "Minkowski";
  metadata.numbers["Epoch"] = 0.1;
  metadata.numbers["AbsTol"] = 1.e-6;
  metadata.numbers["Rank"] = 1.0;
  metadata.numbers["NumRanks"] = 2.0;
  metadata.numbers["NumSamples"] = 9.0;
  const std::string expected =
      "AbsTol=9.9999999999999995e-07\nBackground=Minkowski\n"
      "Epoch=0.10000000000000001\n";
  CHECK(beam_cache_key(metadata) == expected);
  // Changing the sky or the partition leaves the key unchanged
  auto with_sky = metadata;
  with_sky.text["Sky"] = "Checkerboard";
  with_sky.numbers["SkyRotation"] = 0.25;
  with_sky.numbers["Rank"] = 0.0;
  with_sky.numbers["NumRanks"] = 5.0;
  with_sky.numbers["NumSamples"] = 20.0;
  CHECK(beam_cache_key(with_sky) == expected);
  auto moved = metadata;
  moved.numbers["Epoch"] = 0.2;
  CHECK(beam_cache_key(moved) != expected);
}

// Compare two rows of beam tables, except for the keys and offsets
void check_same_row(const BeamTable& lhs, const size_t p, const BeamTable& rhs,
                    const size_t q) {
  CHECK(lhs.ray_status(p) == rhs.ray_status(q));
  CHECK(lhs.beam_status(p) == rhs.beam_status(q));
  CHECK(same(lhs.time(p), rhs.time(q)));
  CHECK(same(lhs.launch_energy(p), rhs.launch_energy(q)));
  CHECK(same(lhs.angular_determinant(p), rhs.angular_determinant(q)));
  for (size_t r = 0; r < num_vars; ++r) {
    CHECK(same(lhs.state(p, r), rhs.state(q, r)));
  }
  for (size_t i = 0; i < 3; ++i) {
    CHECK(same(lhs.sky_direction(p, i), rhs.sky_direction(q, i)));
    CHECK(same(lhs.launch_direction(p, i), rhs.launch_direction(q, i)));
    for (size_t a = 0; a < 2; ++a) {
      CHECK(same(lhs.sky_jacobian(p, i, a), rhs.sky_jacobian(q, i, a)));
      CHECK(same(lhs.launch_axes(p, a, i), rhs.launch_axes(q, a, i)));
    }
  }
  for (size_t a = 0; a < 2; ++a) {
    for (size_t m = 0; m < 2; ++m) {
      CHECK(same(lhs.pixel_jacobian(p, a, m), rhs.pixel_jacobian(q, a, m)));
    }
  }
}

void test_trace_and_write() {
  WrappedGr<gr::Solutions::Minkowski<3>> background{};
  for (const bool spherical : {false, true}) {
    Camera::Projection::type projection = OrthographicProjection{{3., 2.}};
    if (spherical) {
      projection = SphericalProjection{{270., 120.}};
    }
    Camera source{{0., 0., 0.}, {1., 0., 0.}, {0., 0., 1.}, projection, {5, 3},
                  true,         0.,           0.,           1,          10.};
    const auto metadata =
        beam_metadata(make_not_null(&background), make_not_null(&source), 0, {},
                      make_beam_options());
    CHECK(metadata.text.at("Projection") ==
          (spherical ? "Spherical(AngularExtent)" : "Orthographic(Extent)"));
    CHECK(metadata.numbers.at("ProjectionParameter1") ==
          (spherical ? 120. : 2.));
  }
  const auto legend = beam_table_legend();
  REQUIRE(legend.size() == 40);
  CHECK(legend.back() == "AngularDeterminant");
  auto camera = make_camera({{3, 2}});
  const TraceOptions options{};
  const auto beam_options = make_beam_options();
  const std::string file_name = "Unit.RayTracer.TraceBeams.h5";
  remove_file(file_name);
  const auto beams =
      trace_beams(make_not_null(&background), make_not_null(&camera), 0, 0, 1,
                  options, beam_options, std::nullopt, "Minkowski", file_name);
  const auto& table = beams.table;
  REQUIRE(table.size() == 6);
  const auto saved = table.sample_id(5);
  table.sample_id(5) = 1ULL << 53;
  CHECK_THROWS_AS(write_beams(file_name, 0, beams), std::invalid_argument);
  table.sample_id(5) = saved;
  table.ray_index(5) = table.ray_index(0);
  CHECK_THROWS_AS(write_beams(file_name, 0, beams), std::invalid_argument);
  table.ray_index(5) = 5;
  CHECK_THROWS_AS(BeamTable(std::numeric_limits<size_t>::max()),
                  std::overflow_error);
  CHECK(beams.metadata.text.at("Background") == "Minkowski");
  CHECK(beams.metadata.text.at("Projection") == "Perspective(OpeningAngle)");
  CHECK(beams.metadata.text.at("BackgroundLabel") == "Minkowski");
  CHECK(beams.metadata.numbers.at("CacheReusable") == 1.0);
  CHECK(beams.metadata.numbers.at("Batch") == 0.0);
  CHECK(beams.metadata.numbers.at("NumSamples") == 6.0);
  CHECK(beams.metadata.numbers.at("TargetRadius") == target_radius);
  CHECK(std::isnan(beams.metadata.numbers.at("EscapeRadius")));
  for (size_t p = 0; p < table.size(); ++p) {
    CAPTURE(p);
    CHECK(table.ray_index(p) == p);
    CHECK(table.sample_id(p) == 0);
    CHECK(table.beam_status(p) == LightBeamStatus::Valid);
    CHECK(table.ray_status(p) == RayStatus::Escaped);
    // Flat spacetime and a static camera: the sky Jacobian is a rotation
    CHECK(table.angular_determinant(p) == approx(1.0).epsilon(1.e-6));
    const Vector n{{table.sky_direction(p, 0), table.sky_direction(p, 1),
                    table.sky_direction(p, 2)}};
    std::array<Vector, 2> sky_jacobian{};
    for (size_t a = 0; a < 2; ++a) {
      for (size_t i = 0; i < 3; ++i) {
        gsl::at(gsl::at(sky_jacobian, a), i) = table.sky_jacobian(p, i, a);
      }
    }
    CHECK(table.angular_determinant(p) ==
          approx(dot(n, cross(sky_jacobian[0], sky_jacobian[1]))));
    check_invariants(table, p, 1.e-10);
  }

  // Round trip through the H5 file
  {
    const h5::H5File<h5::AccessType::ReadOnly> h5file(file_name);
    const auto& datfile = h5file.get<h5::Dat>("Beams/Frame0");
    CHECK(datfile.get_legend() == beam_table_legend());
    CHECK(datfile.get_version() == beam_schema_version);
    const auto data = datfile.get_data();
    REQUIRE(data.rows() == 6);
    REQUIRE(data.columns() == 40);
    for (size_t p = 0; p < table.size(); ++p) {
      CAPTURE(p);
      CHECK(data(p, 0) == static_cast<double>(table.ray_index(p)));
      CHECK(data(p, 5) == 1.0);
      CHECK(data(p, 6) == 1.0);
      CHECK(data(p, 8) == table.time(p));
      for (size_t r = 0; r < num_vars; ++r) {
        CHECK(data(p, 9 + r) == table.state(p, r));
      }
      // Row-major S[i][A] and A[A][m]
      CHECK(data(p, 21) == table.sky_jacobian(p, 0, 1));
      CHECK(data(p, 22) == table.sky_jacobian(p, 1, 0));
      CHECK(data(p, 27) == table.pixel_jacobian(p, 0, 1));
      CHECK(data(p, 28) == table.pixel_jacobian(p, 1, 0));
      CHECK(data(p, 39) == table.angular_determinant(p));
    }
  }
  remove_file(file_name);

  // A global list of samples split over ranks gives the same rows as one rank,
  // and the same physical direction gives the same launch on any rank
  const std::vector<BeamSample> samples{{4, {{0.0, 0.0}}},
                                        {1, {{0.5, -0.25}}},
                                        {4, {{1.0, 0.0}}},
                                        {5, {{0.0, 0.0}}},
                                        {1, {{0.0, 0.0}}}};
  const auto all =
      trace_beams(make_not_null(&background), make_not_null(&camera), 0, 0, 1,
                  options, beam_options, samples);
  REQUIRE(all.table.size() == 5);
  CHECK(all.table.sample_id(0) == 0);
  CHECK(all.table.sample_id(1) == 0);
  CHECK(all.table.sample_id(2) == 1);
  CHECK(all.table.sample_id(3) == 0);
  CHECK(all.table.sample_id(4) == 1);
  // Pixel 4 shifted right by one output pixel is pixel 5
  check_same_row(all.table, 2, all.table, 3);
  check_same_row(all.table, 3, table, 5);
  size_t num_rows = 0;
  for (size_t rank = 0; rank < 3; ++rank) {
    const auto part =
        trace_beams(make_not_null(&background), make_not_null(&camera), 0, rank,
                    3, options, beam_options, samples);
    CHECK(part.metadata.numbers.at("NumSamples") == 5.0);
    CHECK(beam_cache_key(part.metadata) == beam_cache_key(all.metadata));
    for (size_t q = 0; q < part.table.size(); ++q) {
      for (size_t p = 0; p < all.table.size(); ++p) {
        if (all.table.ray_index(p) == part.table.ray_index(q) and
            all.table.sample_id(p) == part.table.sample_id(q)) {
          ++num_rows;
          check_same_row(all.table, p, part.table, q);
        }
      }
    }
  }
  CHECK(num_rows == 5);

  // A rank without rays still writes an empty table
  auto small_camera = make_camera({{2, 1}});
  remove_file(file_name);
  const auto empty =
      trace_beams(make_not_null(&background), make_not_null(&small_camera), 0,
                  0, 3, options, beam_options, std::nullopt, "", file_name);
  CHECK(empty.table.size() == 0);
  CHECK(empty.metadata.text.at("Background").find("Minkowski") !=
        std::string::npos);
  {
    const h5::H5File<h5::AccessType::ReadOnly> h5file(file_name);
    CHECK(h5file.get<h5::Dat>("Beams/Frame0").get_data().rows() == 0);
  }
  remove_file(file_name);

  CHECK_THROWS_WITH(
      trace_beams(make_not_null(&background), make_not_null(&camera), 0, 0, 1,
                  options, beam_options,
                  std::vector<BeamSample>{{6, {{0.0, 0.0}}}}),
      Catch::Matchers::ContainsSubstring("has ray index 6"));
  CHECK_THROWS_WITH(
      trace_beams(make_not_null(&background), make_not_null(&camera), 0, 2, 2,
                  options, beam_options),
      Catch::Matchers::ContainsSubstring("out of range"));
}

void test_background_identifiers() {
  const WrappedGr<gr::Solutions::KerrSchild> kerr{
      gr::Solutions::KerrSchild{1.0, {{0.0, 0.0, 0.5}}, {{0.0, 0.0, 0.0}}}};
  CHECK(background_identifier(kerr) ==
        std::optional<std::string>{
            "KerrSchild(Mass=1,Spin=[0,0,0.5],Center=[0,0,0])"});
  const WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  CHECK(background_identifier(flat) == std::optional<std::string>{"Minkowski"});
  const double infinity = std::numeric_limits<double>::infinity();
  const Vector nowhere{{infinity, infinity, infinity}};
  TrapMinkowski unknown{nowhere, nowhere, nowhere, nowhere};
  CHECK(not background_identifier(unknown).has_value());

  // Analytic parameters enter the cache key even with the same label
  auto camera = make_camera({{1, 1}});
  const TraceOptions options{};
  const auto beam_options = make_beam_options();
  const auto metadata_for = [&](BackgroundSpacetime& background,
                                const std::string& background_id) {
    return trace_beams(make_not_null(&background), make_not_null(&camera), 0, 0,
                       1, options, beam_options, std::nullopt, background_id)
        .metadata;
  };
  WrappedGr<gr::Solutions::KerrSchild> light{
      gr::Solutions::KerrSchild{1.0, {{0.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}}}};
  WrappedGr<gr::Solutions::KerrSchild> heavy{
      gr::Solutions::KerrSchild{1.5, {{0.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}}}};
  WrappedGr<gr::Solutions::KerrSchild> spinning{
      gr::Solutions::KerrSchild{1.0, {{0.0, 0.0, 0.5}}, {{0.0, 0.0, 0.0}}}};
  const auto light_metadata = metadata_for(light, "BlackHole");
  CHECK(light_metadata.text.at("Background") ==
        "KerrSchild(Mass=1,Spin=[0,0,0],Center=[0,0,0])");
  CHECK(light_metadata.text.at("BackgroundLabel") == "BlackHole");
  CHECK(beam_cache_reusable(light_metadata));
  auto legacy = light_metadata;
  legacy.numbers.erase("BackgroundBoostY");
  CHECK_FALSE(beam_cache_reusable(legacy));
  legacy = light_metadata;
  legacy.text["Background"] = "KerrSchild(Mass=1)";
  CHECK_FALSE(beam_cache_reusable(legacy));
  legacy = light_metadata;
  legacy.numbers["BackgroundBoostZ"] = infinity;
  CHECK_FALSE(beam_cache_reusable(legacy));
  WrappedGr<gr::Solutions::KerrSchild> boosted{
      gr::Solutions::KerrSchild{1., {}, {}, {{0., .125, 0.}}}};
  const auto moving =
      beam_metadata(make_not_null(&boosted), make_not_null(&camera), 0, options,
                    beam_options, "BlackHole");
  CHECK(moving.numbers.at("BackgroundBoostY") == .125);
  CHECK(moving.text.at("Background") == light_metadata.text.at("Background"));
  CHECK(beam_cache_key(moving) != beam_cache_key(light_metadata));
  WrappedGr<gr::Solutions::KerrSchild> shifted{
      gr::Solutions::KerrSchild{1., {}, {{0., 1., 0.}}}};
  CHECK(background_identifier(shifted) != background_identifier(light));
  CHECK(beam_cache_key(metadata_for(light, "BlackHole")) ==
        beam_cache_key(light_metadata));
  CHECK(beam_cache_key(metadata_for(heavy, "BlackHole")) !=
        beam_cache_key(light_metadata));
  CHECK(beam_cache_key(metadata_for(spinning, "BlackHole")) !=
        beam_cache_key(light_metadata));
  CHECK(beam_cache_reusable(metadata_for(light, "")));

  // A background that is only known by its type can't be reused from a cache
  // unless the identifier describes it
  for (const std::string& background_id :
       {std::string{""}, std::string{"TrapMinkowski"},
        pretty_type::get_runtime_type_name(unknown)}) {
    CAPTURE(background_id);
    const auto metadata = metadata_for(unknown, background_id);
    CHECK_FALSE(beam_cache_reusable(metadata));
    CHECK(metadata.numbers.at("CacheReusable") == 0.0);
    CHECK(metadata.text.at("Background") ==
          pretty_type::get_runtime_type_name(unknown));
  }
  const auto described = metadata_for(unknown, "TrapMinkowski(box=none,v2)");
  CHECK_FALSE(beam_cache_reusable(described));
  CHECK(described.text.at("Background") == "TrapMinkowski(box=none,v2)");
  CHECK(described.text.at("BackgroundType") ==
        pretty_type::get_runtime_type_name(unknown));
}

void test_sample_ids() {
  WrappedGr<gr::Solutions::Minkowski<3>> background{};
  auto camera = make_camera({{3, 2}});
  const TraceOptions options{};
  const auto beam_options = make_beam_options();
  const auto trace = [&](const std::vector<BeamSample>& samples,
                         const size_t rank, const size_t num_ranks) {
    return trace_beams(make_not_null(&background), make_not_null(&camera), 0,
                       rank, num_ranks, options, beam_options, samples, "",
                       std::nullopt, /* batch */ 2);
  };
  // Caller-supplied IDs, e.g. a refinement batch of pixel 4
  const std::vector<BeamSample> batch{
      {4, {{-0.25, -0.25}}, 7}, {4, {{0.25, 0.25}}, 3}, {1, {{0.0, 0.0}}, 3}};
  const auto beams = trace(batch, 0, 1);
  REQUIRE(beams.table.size() == 3);
  CHECK(beams.table.sample_id(0) == 7);
  CHECK(beams.table.sample_id(1) == 3);
  CHECK(beams.table.sample_id(2) == 3);
  CHECK(beams.table.pixel_offset(0, 0) == -0.25);
  CHECK(beams.metadata.numbers.at("Batch") == 2.0);
  // The batch number doesn't change the configuration
  CHECK(beam_cache_key(beams.metadata) ==
        beam_cache_key(trace_beams(make_not_null(&background),
                                   make_not_null(&camera), 0, 0, 1, options,
                                   beam_options)
                           .metadata));
  // The IDs don't depend on the partition
  for (size_t rank = 0; rank < 2; ++rank) {
    const auto part = trace(batch, rank, 2);
    for (size_t q = 0; q < part.table.size(); ++q) {
      for (size_t p = 0; p < beams.table.size(); ++p) {
        if (beams.table.ray_index(p) == part.table.ray_index(q) and
            beams.table.sample_id(p) == part.table.sample_id(q)) {
          CHECK(part.table.pixel_offset(q, 0) ==
                beams.table.pixel_offset(p, 0));
          check_same_row(beams.table, p, part.table, q);
        }
      }
    }
  }
  CHECK_THROWS_WITH(trace({{4, {{0.0, 0.0}}, 1}, {4, {{0.5, 0.0}}, 1}}, 0, 1),
                    Catch::Matchers::ContainsSubstring("inconsistent offsets"));
  CHECK_THROWS_WITH(trace({{4, {{0.5, 0.0}}, 1}, {4, {{0.5, 0.0}}, 1}}, 0, 1),
                    Catch::Matchers::ContainsSubstring("the same offset"));
  CHECK_THROWS_WITH(trace({{4, {{0.0, 0.0}}, 1}, {4, {{0.5, 0.0}}}}, 0, 1),
                    Catch::Matchers::ContainsSubstring("all samples or none"));
  // Same key on another rank's pixel range is still detected on every rank
  CHECK_THROWS_WITH(trace({{0, {{0.0, 0.0}}, 1}, {0, {{0.5, 0.0}}, 1}}, 1, 2),
                    Catch::Matchers::ContainsSubstring("inconsistent offsets"));
}

void test_status_round_trip() {
  const double infinity = std::numeric_limits<double>::infinity();
  const std::string file_name = "Unit.RayTracer.TraceBeams.Statuses.h5";
  const std::string captured_file_name =
      "Unit.RayTracer.TraceBeams.Captured.h5";
  remove_file(file_name);
  remove_file(captured_file_name);
  // Camera at the origin looking along +x. With L_* = 1 and eta = 1 the sides
  // of the stencil are offset by 1 along the camera axes. The +y side of the
  // central beam runs into a wall without data at y >= 0.3 beyond x = 10, so
  // its derivatives are unavailable. The upper pixel (index 1, about 21
  // degrees up) runs into a trap at z >= 3 beyond x = 10, which fails.
  TrapMinkowski background{{{10.0, 0.3, -infinity}},
                           {{infinity, infinity, infinity}},
                           {{10.0, -infinity, 3.0}},
                           {{infinity, infinity, infinity}}};
  Camera camera{/* position */ {{0.0, 0.0, 0.0}},
                /* focus */ {{10.0, 0.0, 0.0}},
                /* up */ {{0.0, 0.0, 1.0}},
                PerspectiveProjection{{{60.0, 60.0}}},
                {{3, 3}},
                /* center_rays */ true,
                /* start_time */ 0.0,
                /* interval */ 0.0,
                /* num_frames */ 1,
                /* integration_time */ 100.0};
  TraceOptions options{};
  options.abs_tol = 1.e-10;
  options.rel_tol = 1.e-10;
  auto beam_options = make_beam_options();
  beam_options.length_scale = 1.0;
  beam_options.stencil_scale = 1.0;
  beam_options.max_stencil_retries = 1;
  const std::vector<BeamSample> samples{{4, {{0.0, 0.0}}}, {1, {{0.0, 0.0}}}};
  const auto beams = trace_beams(
      make_not_null(&background), make_not_null(&camera), 0, 0, 1, options,
      beam_options, samples, "TrapMinkowski(wall,trap)", file_name);
  REQUIRE(beams.table.size() == 2);
  CHECK(beams.table.beam_status(0) == LightBeamStatus::Unavailable);
  CHECK(beams.table.ray_status(0) == RayStatus::Escaped);
  CHECK(beams.table.ray_status(1) == RayStatus::Failed);
  CHECK(beams.table.beam_status(1) == LightBeamStatus::Missing);

  // A ray captured by a black hole
  WrappedGr<gr::Solutions::KerrSchild> black_hole{
      gr::Solutions::KerrSchild{1.0, {{0.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}}}};
  Camera hole_camera{/* position */ {{20.0, 0.0, 0.0}},
                     /* focus */ {{0.0, 0.0, 0.0}},
                     /* up */ {{0.0, 0.0, 1.0}},
                     PerspectiveProjection{{{60.0, 60.0}}},
                     {{3, 3}},
                     /* center_rays */ true,
                     /* start_time */ 0.0,
                     /* interval */ 0.0,
                     /* num_frames */ 1,
                     /* integration_time */ 200.0};
  const auto hole =
      trace_beams(make_not_null(&black_hole), make_not_null(&hole_camera), 0, 0,
                  1, options, make_beam_options(),
                  std::vector<BeamSample>{{4, {{0.0, 0.0}}}, {3, {{0.0, 0.0}}}},
                  "", captured_file_name);
  REQUIRE(hole.table.size() == 2);
  CHECK(hole.table.ray_status(0) == RayStatus::Captured);
  CHECK(hole.table.beam_status(0) == LightBeamStatus::Missing);
  REQUIRE(hole.table.beam_status(1) == LightBeamStatus::Valid);
  check_invariants(hole.table, 1, 1.e-8);

  // After reloading, captured, failed and unavailable rows stay distinct.
  // Columns: 4 RayStatus, 5 CentralValid, 6 BeamValid, 7 BeamReason, 8 Time,
  // 9 X, 20 Sx1, 39 AngularDeterminant.
  const auto read = [](const std::string& name) {
    const h5::H5File<h5::AccessType::ReadOnly> h5file(name);
    return h5file.get<h5::Dat>("Beams/Frame0").get_data();
  };
  const auto data = read(file_name);
  const auto captured = read(captured_file_name);
  const auto check_row = [](const Matrix& rows, const size_t row,
                            const RayStatus ray_status,
                            const bool central_valid,
                            const LightBeamStatus beam_status) {
    CAPTURE(row);
    CHECK(rows(row, 4) == static_cast<double>(static_cast<int>(ray_status)));
    CHECK(rows(row, 5) == (central_valid ? 1.0 : 0.0));
    CHECK(rows(row, 6) == 0.0);
    CHECK(rows(row, 7) == static_cast<double>(static_cast<int>(beam_status)));
    CHECK(std::isfinite(rows(row, 8)) == central_valid);
    CHECK(std::isfinite(rows(row, 9)) == central_valid);
    CHECK(std::isnan(rows(row, 20)));
    CHECK(std::isnan(rows(row, 39)));
  };
  {
    INFO("Unavailable derivatives of a valid central ray");
    check_row(data, 0, RayStatus::Escaped, true, LightBeamStatus::Unavailable);
  }
  {
    INFO("Failed tracing");
    check_row(data, 1, RayStatus::Failed, false, LightBeamStatus::Missing);
  }
  {
    INFO("Captured ray");
    check_row(captured, 0, RayStatus::Captured, false,
              LightBeamStatus::Missing);
    CHECK(captured(1, 6) == 1.0);
  }
  remove_file(file_name);
  remove_file(captured_file_name);
}
}  // namespace

// [[TimeOut, 10]]
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.TraceBeams",
                  "[Unit][ParallelAlgorithms]") {
  test_source_basis();
  test_signed_table();
  test_cache_key();
  test_trace_and_write();
  test_background_identifiers();
  test_sample_ids();
  test_status_round_trip();
}

}  // namespace ray_tracing
