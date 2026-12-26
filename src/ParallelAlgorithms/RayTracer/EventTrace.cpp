// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <variant>

#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"
#include "Utilities/StdArrayHelpers.hpp"

namespace ray_tracing {
SourceAssessment assess_source(const PhotonResult& result) {
  switch (result.evidence) {
    case SourceEvidence::Crossing:
      return SourceAssessment::Crossing;
    case SourceEvidence::EmptySupport:
      return SourceAssessment::ModelAbsent;
    case SourceEvidence::SearchedSupport:
      return SourceAssessment::NumericalMiss;
    default:
      return SourceAssessment::Incomplete;
  }
}
namespace {
PhotonOptions settings(const Camera& camera, const TraceOptions& trace,
                       const LightBeamOptions& beam,
                       const EventPolicy& policy) {
  RayTracer_detail::validate_options(trace);
  if (std::holds_alternative<OrthographicProjection>(camera.projection()) ||
      !(beam.length_scale > 0. && std::isfinite(beam.length_scale) &&
        beam.stencil_scale > 0. && std::isfinite(beam.stencil_scale) &&
        beam.grazing_tolerance >= 0. && std::isfinite(beam.grazing_tolerance) &&
        beam.pole_tolerance >= 0. && std::isfinite(beam.pole_tolerance)) ||
      beam.max_stencil_retries == std::numeric_limits<size_t>::max() ||
      trace.num_output_steps != 0 ||
      (policy.method != EventMethod::Ray &&
       policy.method != EventMethod::Tangent &&
       policy.method != EventMethod::Fan) ||
      !(policy.spacing > 32. * std::numeric_limits<double>::epsilon() &&
        policy.spacing <= 1.))
    throw std::invalid_argument(
        "Invalid event method, stencil, projection or fan");
  PhotonOptions opt{beam.target_radius};
  opt.abs_tol = trace.abs_tol;
  opt.rel_tol = trace.rel_tol;
  opt.emission = policy.emission;
  opt.escape_radius = trace.escape_radius;
  if (policy.limit_energy)
    opt.energy_limit = trace.max_redshift;
  else
    opt.energy_limit.reset();
  opt.max_trials = policy.max_trials;
  opt.max_queries = policy.max_queries;
  opt.max_root_work = policy.max_root_work;
  RayTracer_detail::validate_events(camera.time(), camera.integration_time(),
                                    opt);
  return opt;
}

void differentiate_fan(EventSample& row, double h) {
  std::array<std::array<double, 3>, 2> jac{};
  for (size_t a = 0; a < 2; ++a) {
    const auto& plus = *row.members[1 + 2 * a].sky;
    const auto& minus = *row.members[2 + 2 * a].sky;
    if (plus == minus || !(magnitude(plus + minus - 2. * *row.members[0].sky) <=
                           .1 * magnitude(plus - minus) + 1.e-14)) {
      row.reason = DerivativeReason::NotSmooth;
      return;
    }
    jac[a] = (plus - minus) / (2. * h);
  }
  row.jacobian = jac;
  row.reason = DerivativeReason::Valid;
}
}  // namespace

EventSample trace_event_sample(const BackgroundSpacetime& background,
                               const Camera& camera,
                               const std::array<double, 2>& pixel,
                               const TraceOptions& trace,
                               const LightBeamOptions& beam,
                               const EventPolicy& policy) {
  const auto opt = settings(camera, trace, beam, policy);
  if (!std::isfinite(pixel[0]) || !std::isfinite(pixel[1]))
    throw std::invalid_argument("Nonfinite event pixel");
  EventSample row{};
  row.screen = camera.screen_direction(pixel, beam.pole_tolerance);
  const auto& screen = row.screen;
  const bool fan = policy.method == EventMethod::Fan;
  row.members.resize(fan ? 5 : 1);
  if (screen.degenerate_pole) {
    row.reason = DerivativeReason::Pole;
    return row;
  }
  for (size_t k = 0; k < row.members.size(); ++k) {
    auto& member = row.members[k];
    auto direction = screen.direction;
    if (k > 0) {
      const double h = k % 2 ? policy.spacing : -policy.spacing;
      direction =
          (direction + h * screen.tangents[(k - 1) / 2]) / std::hypot(1., h);
    }
    member.energy = camera.launch_energy(direction);
    const auto p = camera.launch_momentum(direction);
    for (size_t i = 0; i < 3; ++i) {
      member.launch[i] = camera.position().get(i);
      member.launch[i + 3] = p.get(i);
    }
    std::optional<std::array<PhotonState, 2>> columns{};
    if (policy.method == EventMethod::Tangent) {
      columns.emplace();
      for (size_t a = 0; a < 2; ++a) {
        const auto dp = camera.launch_variation(direction, screen.tangents[a]);
        for (size_t i = 0; i < 3; ++i)
          (*columns)[a][3 + i] = dp.get(i);
      }
    }
    RayTracer_detail::evolve_member(member, row, background, camera.time(),
                                    camera.integration_time(), opt, trace, beam,
                                    columns, policy.restart_center);
  }
  if (policy.method == EventMethod::Ray ||
      row.reason == DerivativeReason::SideFailure)
    return row;
  for (const auto& m : row.members) {
    if (m.result.ambiguous)
      row.reason = DerivativeReason::Ambiguous;
    else if (!m.sky)
      row.reason = fan ? DerivativeReason::Mixed : DerivativeReason::Missing;
    else if (m.result.grazing)
      row.reason = DerivativeReason::Grazing;
    else if (m.boundary)
      row.reason = DerivativeReason::Boundary;
    else
      continue;
    return row;
  }
  if (fan)
    differentiate_fan(row, policy.spacing);
  return row;
}

BeamMetadata TraceSession::event_metadata(const EventPolicy& policy) const {
  if (!beam_cache_reusable(metadata_))
    throw std::invalid_argument("Unidentified event scene");
  const auto opt = settings(camera_, options_, beam_options_, policy);
  auto meta = metadata_;
  auto& n = meta.numbers;
  auto& t = meta.text;
  t["SchemaName"] = "SpECTRE PhotonEvents";
  t["ArrayOrder"] = "sample, optional member, angular axis, component";
  t["Evolution"] =
      policy.method == EventMethod::Tangent ? "DOPRI5/21" : "DOPRI5/7";
  if (!t.contains("RateBackend"))
    t["Solver"] = "Legacy rates / stored components";
  for (const char* field :
       {"Rank", "Batch", "NumRanks", "NumSamples", "NumCrossingSamples"})
    n.erase(field);
  t["EventPolicy"] = "PhotonEvents/v1/EuclideanOutward/Closed/Independent";
  t["EventMethod"] = policy.method == EventMethod::Ray       ? "Ray"
                     : policy.method == EventMethod::Tangent ? "Tangent"
                                                             : "Fan";
  if (policy.method == EventMethod::Fan)
    n["FanSpacing"] = policy.spacing;
  if (policy.method == EventMethod::Tangent and not policy.restart_center)
    n["RestartCenter"] = 0.;
  if (!opt.energy_limit)
    n.erase("MaxRedshift");
  if (opt.emission) {
    n["EmitFirst"] = opt.emission->front();
    n["EmitLast"] = opt.emission->back();
  }
  n["MaxTrials"] = RayTracer_detail::table_index(opt.max_trials, "Trials");
  n["MaxQueries"] = RayTracer_detail::table_index(opt.max_queries, "Queries");
  n["MaxRootWork"] =
      RayTracer_detail::table_index(opt.max_root_work, "Root work");
  return meta;
}

EventBatch TraceSession::trace_events(const EventRequest& request, size_t rank,
                                      size_t ranks) {
  const std::lock_guard lock(mutex_);
  if (rank >= ranks ||
      request.key != beam_cache_key(event_metadata(request.policy)))
    throw std::invalid_argument("Invalid event rank or stale configuration");
  validate(request.samples);
  for (const auto& s : request.samples)
    RayTracer_detail::table_index(*s.sample_id, "Sample");
  RayTracer_detail::table_index(request.batch, "Batch");
  const size_t count = request.samples.size(), q = count / ranks,
               r = count % ranks;
  EventBatch out{};
  out.first = q * rank + std::min(rank, r);
  out.rows.resize(q + (rank < r ? 1 : 0));
  RayTracer_detail::trace_on_host(
      "Event samples", out.rows.size(), [&](size_t i) {
        out.rows[i] = trace_event_sample(
            *background_, camera_,
            RayTracer_detail::pixel_index(request.samples[out.first + i],
                                          camera_.resolution()[0]),
            options_, beam_options_, request.policy);
      });
  return out;
}
}  // namespace ray_tracing
