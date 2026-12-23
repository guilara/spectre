// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/BeamRequest.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/FileSystem.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {
namespace {
constexpr double target_radius = 40.0;

Camera make_camera() {
  return Camera{/* position */ {{20.0, 0.0, 0.0}},
                /* focus */ {{0.0, 0.0, 0.0}},
                /* up */ {{0.0, 0.0, 1.0}},
                PerspectiveProjection{{{30.0, 20.0}}},
                /* resolution */ {{3, 2}},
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

void remove_file(const std::string& file_name) {
  if (file_system::check_if_file_exists(file_name)) {
    file_system::rm(file_name, true);
  }
}

// Equal, counting NaNs as equal
bool same(const double lhs, const double rhs) {
  return lhs == rhs or (std::isnan(lhs) and std::isnan(rhs));
}

// The rows of `lhs` and `rhs` agree exactly, matched by key
void check_same_rows(const BeamTable& lhs, const BeamTable& rhs) {
  REQUIRE(lhs.size() == rhs.size());
  for (size_t p = 0; p < lhs.size(); ++p) {
    size_t q = 0;
    while (q < rhs.size() and not(rhs.ray_index(q) == lhs.ray_index(p) and
                                  rhs.sample_id(q) == lhs.sample_id(p))) {
      ++q;
    }
    CAPTURE(p);
    REQUIRE(q < rhs.size());
    CHECK(lhs.ray_status(p) == rhs.ray_status(q));
    CHECK(lhs.beam_status(p) == rhs.beam_status(q));
    CHECK(same(lhs.time(p), rhs.time(q)));
    for (size_t m = 0; m < 2; ++m) {
      CHECK(lhs.pixel_offset(p, m) == rhs.pixel_offset(q, m));
    }
    for (size_t i = 0; i < 3; ++i) {
      CHECK(same(lhs.sky_direction(p, i), rhs.sky_direction(q, i)));
      for (size_t a = 0; a < 2; ++a) {
        CHECK(same(lhs.sky_jacobian(p, i, a), rhs.sky_jacobian(q, i, a)));
      }
    }
    CHECK(same(lhs.angular_determinant(p), rhs.angular_determinant(q)));
  }
}

void test_beam_request() {
  WrappedGr<gr::Solutions::Minkowski<3>> background{};
  auto camera = make_camera();
  const TraceOptions options{};
  const auto beam_options = make_beam_options();
  const std::string baseline_file = "Unit.RayTracer.BeamRequest.Baseline.h5";
  const std::string request_file = "Unit.RayTracer.BeamRequest.Request.h5";
  const std::vector<std::string> output_files{
      "Unit.RayTracer.BeamRequest.Rank0.h5",
      "Unit.RayTracer.BeamRequest.Rank1.h5"};
  const std::string partial_file = "Unit.RayTracer.BeamRequest.Partial.h5";
  remove_file(baseline_file);
  remove_file(request_file);
  remove_file(partial_file);
  for (const auto& file_name : output_files) {
    remove_file(file_name);
  }

  // Baseline: every pixel with one central sample
  const auto baseline =
      trace_beams(make_not_null(&background), make_not_null(&camera), 0, 0, 1,
                  options, beam_options, std::nullopt, "", baseline_file);

  // The live metadata agree with the metadata of the traced table
  const auto live =
      beam_metadata(make_not_null(&background), make_not_null(&camera), 0,
                    options, beam_options);
  CHECK(beam_cache_key(live) == beam_cache_key(baseline.metadata));
  CHECK(live.numbers.at("NumSamples") == 0.0);

  BeamRequest request{};
  request.frame = 0;
  request.batch = 1;
  request.cache_key = beam_cache_key(baseline.metadata);
  request.fingerprint = "fingerprint";
  request.baseline_digest = "baseline digest";
  request.request_digest = "request digest";
  request.rule = "test rule";
  request.baseline_batches = {0};
  request.eligible_parents = {1, 4};
  request.num_escaped_parents = 2;
  request.samples = {{1, {{1.0 / 3.0, -1.0 / 3.0}}, 1},
                     {4, {{-1.0 / 3.0, 0.0}}, 1},
                     {4, {{1.0 / 3.0, 0.0}}, 2}};
  for (size_t p = 0; p < baseline.table.size(); ++p) {
    request.baseline.push_back({{static_cast<double>(p), 0.0, 0.0, 0.0}});
  }

  {
    INFO("Round trip of the request file");
    auto malformed = request;
    malformed.batch = 1ULL << 53;
    CHECK_THROWS_AS(write_beam_request(request_file, malformed),
                    std::invalid_argument);
    malformed = request;
    malformed.samples.back().sample_id = (1ULL << 53) + 1;
    CHECK_THROWS_AS(write_beam_request(request_file, malformed),
                    std::invalid_argument);
    malformed = request;
    malformed.baseline[0][0] = .5;
    CHECK_THROWS_WITH(write_beam_request(request_file, malformed),
                      Catch::Matchers::ContainsSubstring("RayIndex 0.5"));
    malformed = request;
    malformed.baseline[1] = malformed.baseline[0];
    CHECK_THROWS_WITH(
        write_beam_request(request_file, malformed),
        Catch::Matchers::ContainsSubstring("sorted by unique keys"));
    CHECK_FALSE(file_system::check_if_file_exists(request_file));
    write_beam_request(request_file, request);
    CHECK_THROWS_WITH(write_beam_request(request_file, request),
                      Catch::Matchers::ContainsSubstring("already exists"));
    const auto read = read_beam_request(request_file);
    CHECK(read.frame == request.frame);
    CHECK(read.batch == request.batch);
    CHECK(read.cache_key == request.cache_key);
    CHECK(read.fingerprint == request.fingerprint);
    CHECK(read.baseline_digest == request.baseline_digest);
    CHECK(read.request_digest == request.request_digest);
    CHECK(read.rule == request.rule);
    CHECK(read.baseline == request.baseline);
    CHECK(read.baseline_batches == request.baseline_batches);
    CHECK(read.eligible_parents == request.eligible_parents);
    CHECK(read.num_escaped_parents == 2);
    CHECK(read.subdivision_factor == 3);
    CHECK(read.filter_radius == 2.0);
    REQUIRE(read.samples.size() == request.samples.size());
    for (size_t s = 0; s < read.samples.size(); ++s) {
      CAPTURE(s);
      CHECK(read.samples[s].ray_index == request.samples[s].ray_index);
      CHECK(read.samples[s].sample_id == request.samples[s].sample_id);
      // Offsets keep their float64 bits
      CHECK(read.samples[s].pixel_offset == request.samples[s].pixel_offset);
    }
  }

  {
    INFO("Execution on two ranks matches a direct trace");
    const auto direct = trace_beams(
        make_not_null(&background), make_not_null(&camera), 0, 0, 1, options,
        beam_options, request.samples, "", std::nullopt, request.batch);
    size_t num_rows = 0;
    BeamTable merged{direct.table.size()};
    for (size_t rank = 0; rank < 2; ++rank) {
      const auto beams = execute_beam_request(
          make_not_null(&background), make_not_null(&camera), rank, 2, options,
          beam_options, read_beam_request(request_file), {baseline_file}, "",
          output_files[rank]);
      CHECK(beams.metadata.numbers.at("Batch") == 1.0);
      CHECK(beams.metadata.numbers.at("NumSamples") == 3.0);
      for (size_t p = 0; p < beams.table.size(); ++p) {
        REQUIRE(num_rows < merged.size());
        merged.ray_index(num_rows) = beams.table.ray_index(p);
        merged.sample_id(num_rows) = beams.table.sample_id(p);
        merged.ray_status(num_rows) = beams.table.ray_status(p);
        merged.beam_status(num_rows) = beams.table.beam_status(p);
        merged.time(num_rows) = beams.table.time(p);
        merged.angular_determinant(num_rows) =
            beams.table.angular_determinant(p);
        for (size_t m = 0; m < 2; ++m) {
          merged.pixel_offset(num_rows, m) = beams.table.pixel_offset(p, m);
        }
        for (size_t i = 0; i < 3; ++i) {
          merged.sky_direction(num_rows, i) = beams.table.sky_direction(p, i);
          for (size_t a = 0; a < 2; ++a) {
            merged.sky_jacobian(num_rows, i, a) =
                beams.table.sky_jacobian(p, i, a);
          }
        }
        ++num_rows;
      }
    }
    CHECK(num_rows == direct.table.size());
    check_same_rows(merged, direct.table);
    // The published batch together with the baseline has unique keys
    const auto identities =
        read_beam_identities({baseline_file, output_files[0], output_files[1]},
                             0, request.cache_key);
    CHECK(identities.size() == baseline.table.size() + 3);
  }

  {
    INFO("A different background is rejected before tracing");
    WrappedGr<gr::Solutions::KerrSchild> black_hole{
        gr::Solutions::KerrSchild{0.1, {{0.0, 0.0, 0.5}}, {{0.0, 0.0, 0.0}}}};
    CHECK_THROWS_WITH(
        execute_beam_request(make_not_null(&black_hole), make_not_null(&camera),
                             0, 1, options, beam_options, request,
                             {baseline_file}, "", partial_file),
        Catch::Matchers::ContainsSubstring("differs") and
            Catch::Matchers::ContainsSubstring("Background"));
    CHECK_FALSE(file_system::check_if_file_exists(partial_file));
    auto other_options = beam_options;
    other_options.target_radius = 50.0;
    other_options.length_scale = 50.0;
    CHECK_THROWS_WITH(
        execute_beam_request(make_not_null(&background), make_not_null(&camera),
                             0, 1, options, other_options, request,
                             {baseline_file}, "", partial_file),
        Catch::Matchers::ContainsSubstring("TargetRadius"));
    CHECK_FALSE(file_system::check_if_file_exists(partial_file));
  }

  {
    INFO("Stale or invalid requests are rejected before tracing");
    const auto check = [&](const BeamRequest& changed,
                           const std::vector<std::string>& files) {
      check_beam_request(changed, live, files);
    };
    CHECK_THROWS_WITH(check(request, {}),
                      Catch::Matchers::ContainsSubstring("No baseline files"));
    auto panorama = live;
    panorama.text["Projection"] = "Spherical(AngularExtent)";
    panorama.numbers["ProjectionParameter0"] = 359.999;
    CHECK_THROWS_WITH(check_beam_request(request, panorama, {baseline_file}),
                      Catch::Matchers::ContainsSubstring("ExactLongitude"));
    auto wrong_key = request;
    wrong_key.cache_key += "UnknownSetting=7\n";
    CHECK_THROWS_WITH(check(wrong_key, {baseline_file}),
                      Catch::Matchers::ContainsSubstring("UnknownSetting"));
    auto stale = request;
    stale.baseline[2][2] = 0.5;
    CHECK_THROWS_WITH(check(stale, {baseline_file}),
                      Catch::Matchers::ContainsSubstring("stale"));
    auto existing = request;
    existing.samples.push_back({0, {{0.0, 0.0}}, 0});
    CHECK_THROWS_WITH(check(existing, {baseline_file}),
                      Catch::Matchers::ContainsSubstring("already exists"));
    auto repeated = request;
    repeated.samples.push_back({4, {{0.25, 0.0}}, 2});
    CHECK_THROWS_WITH(check(repeated, {baseline_file}),
                      Catch::Matchers::ContainsSubstring("repeats"));
    auto out_of_range = request;
    out_of_range.samples.push_back({6, {{0.0, 0.0}}, 1});
    CHECK_THROWS_WITH(check(out_of_range, {baseline_file}),
                      Catch::Matchers::ContainsSubstring("invalid"));
    // A baseline file given twice repeats its rank
    CHECK_THROWS_WITH(check(request, {baseline_file, baseline_file}),
                      Catch::Matchers::ContainsSubstring("repeats"));
    // An incomplete batch: one of the two ranks of the new batch
    CHECK_THROWS_WITH(read_beam_identities({baseline_file, output_files[0]}, 0,
                                           request.cache_key),
                      Catch::Matchers::ContainsSubstring("incomplete"));
  }

  {
    INFO("A request without samples traces nothing");
    auto empty = request;
    empty.samples.clear();
    const auto beams = execute_beam_request(
        make_not_null(&background), make_not_null(&camera), 0, 1, options,
        beam_options, empty, {baseline_file}, "", partial_file);
    CHECK(beams.table.size() == 0);
    CHECK_FALSE(file_system::check_if_file_exists(partial_file));
  }

  remove_file(baseline_file);
  remove_file(request_file);
  remove_file(partial_file);
  for (const auto& file_name : output_files) {
    remove_file(file_name);
  }
}
}  // namespace

// [[TimeOut, 10]]
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.BeamRequest",
                  "[Unit][ParallelAlgorithms]") {
  test_beam_request();
}

}  // namespace ray_tracing
