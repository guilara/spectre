// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <variant>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"

namespace ray_tracing {
namespace {
void check_runtime() {
  if (not Kokkos::is_initialized() or Kokkos::is_finalized()) {
    throw std::logic_error("TraceSession requires an active Kokkos runtime");
  }
}
}  // namespace

TraceSession::TraceSession(const BackgroundSpacetime& background, Camera camera,
                           const size_t frame, const TraceOptions& options,
                           const LightBeamOptions& beam_options)
    : camera_(std::move(camera)),
      frame_(frame),
      options_(options),
      beam_options_(beam_options) {
  check_runtime();
  if (frame >= camera_.num_frames() or
      std::holds_alternative<OrthographicProjection>(camera_.projection())) {
    throw std::invalid_argument("Invalid frame or unsupported projection");
  }
  const auto positive = [](double x) { return x > 0.0 and std::isfinite(x); };
  if (not positive(options.abs_tol) or not positive(options.rel_tol) or
      not std::isfinite(options.max_redshift) or
      (options.escape_radius and not positive(*options.escape_radius)) or
      not positive(beam_options.target_radius) or
      not positive(beam_options.length_scale) or
      not positive(beam_options.stencil_scale) or
      not std::isfinite(beam_options.pole_tolerance) or
      beam_options.pole_tolerance < 0.0 or
      not std::isfinite(beam_options.grazing_tolerance) or
      beam_options.grazing_tolerance < 0.0 or
      beam_options.max_stencil_retries == std::numeric_limits<size_t>::max() or
      beam_options.num_crossing_samples >
          std::numeric_limits<size_t>::max() - 2) {
    throw std::invalid_argument("Invalid tracing or crossing settings");
  }
  if (not positive(camera_.integration_time())) {
    throw std::invalid_argument("Expected a positive finite integration time");
  }
  for (const auto extent : camera_.resolution()) {
    if (extent == 0 or (extent == 1 and not camera_.center_rays())) {
      throw std::invalid_argument("Invalid camera resolution");
    }
  }
  background_ = background.get_clone();
  metadata_ =
      beam_metadata(make_not_null(background_.get()), make_not_null(&camera_),
                    frame_, options_, beam_options_);
  // The legacy identifier predates support for boosts. Extend only the
  // session metadata so existing beam files retain their original keys.
  if (const auto* kerr =
          dynamic_cast<const WrappedGr<gr::Solutions::KerrSchild>*>(
              background_.get())) {
    const auto& boost = kerr->wrapped_solution().boost_velocity();
    metadata_.numbers["BackgroundBoostX"] = boost[0];
    metadata_.numbers["BackgroundBoostY"] = boost[1];
    metadata_.numbers["BackgroundBoostZ"] = boost[2];
  }
}

std::string TraceSession::ray_key() const {
  auto metadata = metadata_;
  metadata.text["Solver"] = "Bohn DOPRI5 ordinary 7, dense crossing";
  for (const auto* field :
       {"LengthScale", "StencilScale", "MaxStencilRetries"}) {
    metadata.numbers.erase(field);
  }
  return "TraceSession/v1/ray\n" + beam_cache_key(metadata);
}

std::string TraceSession::beam_key() const {
  return "TraceSession/v1/beam/Bohn21/centered-stencil\n" +
         beam_cache_key(metadata_);
}

std::array<size_t, 2> TraceSession::capacities() {
  const std::lock_guard lock(mutex_);
  return {{ray_states_.capacity(), beam_states_.capacity()}};
}

void TraceSession::validate(const std::vector<BeamSample>& samples) {
  check_runtime();
  keys_.clear();
  keys_.reserve(samples.size());
  for (const auto& s : samples) {
    if (not s.sample_id or s.ray_index >= camera_.num_rays(frame_) or
        not std::isfinite(s.pixel_offset[0]) or
        not std::isfinite(s.pixel_offset[1])) {
      throw std::invalid_argument(
          "Expected an explicit ID, valid parent and finite offsets");
    }
    keys_.emplace_back(s.ray_index, *s.sample_id);
  }
  std::sort(keys_.begin(), keys_.end());
  if (std::adjacent_find(keys_.begin(), keys_.end()) != keys_.end()) {
    throw std::invalid_argument("Duplicate (ray index, sample ID)");
  }
}

RayBatch TraceSession::trace_rays(const std::vector<BeamSample>& samples) {
  const std::lock_guard lock(mutex_);
  validate(samples);
  return {samples, RayTracer_detail::trace_initialized_rays(
                       *background_, camera_, frame_, samples, options_,
                       beam_options_, make_not_null(&ray_states_))};
}

BeamTable TraceSession::trace_beams(const std::vector<BeamSample>& samples) {
  const std::lock_guard lock(mutex_);
  validate(samples);
  const size_t width = camera_.resolution()[0];
  pixels_.resize(samples.size());
  ids_.resize(samples.size());
  for (size_t i = 0; i < samples.size(); ++i) {
    const auto& s = samples[i];
    pixels_[i] = RayTracer_detail::pixel_index(s, width);
    ids_[i] = *s.sample_id;
  }
  RayTracer_detail::trace_initialized_beams(
      *background_, camera_, pixels_, options_, beam_options_,
      make_not_null(&beam_states_), make_not_null(&beams_));
  return RayTracer_detail::beam_table(samples, ids_, beams_, 0);
}
}  // namespace ray_tracing
