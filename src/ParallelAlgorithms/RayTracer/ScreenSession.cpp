// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenSession.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen {
using namespace detail;
namespace {
void check_scene(const Geometry& g, const TraceSession& session) {
  const auto& m = session.metadata();
  require(not session.has_supplied_observer() and g.width > 0 and
          g.height > 0 and beam_cache_reusable(m) and
          g.scene == session.beam_key() and m.numbers.at("CenterRays") == 1);
  const auto& type = m.text.at("Projection");
  const double x = m.numbers.at("ProjectionParameter0"),
               y = m.numbers.at("ProjectionParameter1");
  if (g.panorama) {
    require(type == "Spherical(AngularExtent)" and x == 360 and y == 180 and
            g.width % 2 == 0 and g.height == g.width / 2);
  } else {
    const double rad = std::numbers::pi / 360;
    require(type == "Perspective(OpeningAngle)" and
            std::abs(2 * g.focal * std::tan(rad * x) - 1) < 1.e-12 and
            std::abs(2 * g.focal * std::tan(rad * y) -
                     double(g.height) / g.width) < 1.e-12);
  }
}
BeamSample encode(const Geometry& g, const BeamMetadata& m, Point pixel,
                  uint64_t key) {
  const auto w = static_cast<size_t>(m.numbers.at("ResolutionRight")),
             h = static_cast<size_t>(m.numbers.at("ResolutionDown"));
  require(std::isfinite(pixel[0]) and std::isfinite(pixel[1]) and
          pixel[1] >= 0 and pixel[1] <= g.height and key <= absent);
  if (g.panorama) {
    pixel[0] = std::fmod(pixel[0], g.width);
    if (pixel[0] < 0) {
      pixel[0] += g.width;
    }
  }
  require(pixel[0] >= 0 and pixel[0] <= g.width);
  const double x = pixel[0] / g.width * w - .5,
               y = pixel[1] / g.height * h - .5;
  const auto i =
      static_cast<size_t>(std::clamp(std::round(x), 0., double(w - 1)));
  const auto j =
      static_cast<size_t>(std::clamp(std::round(y), 0., double(h - 1)));
  return {i + w * j, {{x - i, y - j}}, static_cast<size_t>(key)};
}
}  // namespace
BeamSample camera_sample(const Geometry& g, const TraceSession& session,
                         Point pixel, uint64_t key) {
  check_scene(g, session);
  return encode(g, session.metadata(), pixel, key);
}
Nodes session_nodes(const ScreenMesh& mesh, const TraceSession& session,
                    const BeamTable& b, const std::string& beam_key) {
  const auto& g = mesh.geometry();
  check_scene(g, session);
  require(g.scene == beam_key and b.size() == mesh.sites().size());
  const auto rows = b.size();
  require(b.sample_id.extent(0) == rows and b.ray_status.extent(0) == rows and
          b.beam_status.extent(0) == rows and b.time.extent(0) == rows and
          b.sky_direction.extent(0) == rows and
          b.launch_direction.extent(0) == rows and
          b.launch_axes.extent(0) == rows and b.sky_jacobian.extent(0) == rows);
  std::map<size_t, size_t> order;
  for (size_t i = 0; i < b.size(); ++i) {
    require(order.emplace(b.sample_id(i), i).second);
  }
  Nodes nodes{g.scene, g.panorama, {}};
  for (const auto& s : mesh.sites()) {
    require(order.contains(s.id));
    const size_t i = order.at(s.id);
    const auto reason = b.beam_status(i);
    Node n{Visibility::Unknown, reason == LightBeamStatus::Valid, {}, {}, {}};
    if (b.ray_status(i) == RayStatus::Captured) {
      n.visibility = Visibility::Captured;
    }
    if (n.valid or reason == LightBeamStatus::Unavailable) {
      require(b.ray_status(i) == RayStatus::Escaped and
              std::isfinite(b.time(i)));
      n.visibility = Visibility::Sky;
      for (size_t k = 0; k < 3; ++k) {
        n.direction[k] = b.sky_direction(i, k);
      }
    }
    if (reason != LightBeamStatus::DegeneratePole) {
      const Vector launch{b.launch_direction(i, 0), b.launch_direction(i, 1),
                          b.launch_direction(i, 2)};
      require(length(add(launch, scale(unit(s.q), -1))) < 1.e-10);
    }
    if (n.valid) {
      for (size_t k = 0; k < 3; ++k) {
        for (size_t j = 0; j < 2; ++j) {
          n.derivative[j][k] = b.sky_jacobian(i, k, j);
          n.axes[j][k] = b.launch_axes(i, j, k);
        }
      }
    }
    nodes.rows.push_back(n);
  }
  return nodes;
}
std::vector<Answer> resolve(const Geometry& g, TraceSession& session,
                            const Queue& queue, std::vector<Answer> answers,
                            const std::vector<BeamSample>& encoded) {
  check_scene(g, session);
  require(g.scene == queue.scene and queue.scatter.size() == answers.size());
  for (auto i : queue.scatter) {
    require(i == absent or i < queue.requests.size());
  }
  std::vector<BeamSample> samples;
  require(encoded.empty() or encoded.size() == queue.requests.size());
  const auto width =
      static_cast<size_t>(session.metadata().numbers.at("ResolutionRight"));
  for (const auto& request : queue.requests) {
    require(request.reason == Decision::Missing or
            request.reason == Decision::Withheld or
            request.reason == Decision::Conflict);
    const auto nominal =
        encode(g, session.metadata(), request.pixel, request.key);
    if (encoded.empty()) {
      samples.push_back(nominal);
      continue;
    }
    // A camera-frame round trip can change the low bits. Check the supplied
    // encoding against the screen location but pass its exact offsets through.
    const auto& exact = encoded[samples.size()];
    require(exact.sample_id == nominal.sample_id);
    const auto index = [width](const BeamSample& s) {
      return Point{
          static_cast<double>(s.ray_index % width) + s.pixel_offset[0],
          static_cast<double>(s.ray_index / width) + s.pixel_offset[1]};
    };
    const auto difference = delta(index(exact), index(nominal));
    require(std::hypot(difference[0], difference[1]) < 1.e-10);
    samples.push_back(exact);
  }
  if (samples.empty()) {
    return answers;
  }
  const auto batch = session.trace_rays(samples);
  for (size_t i = 0; i < answers.size(); ++i) {
    const auto row = queue.scatter[i];
    if (row == absent) {
      continue;
    }
    const auto& r = batch.rays[row];
    answers[i] = {};
    if (r.ray_status == RayStatus::Captured) {
      answers[i].visibility = Visibility::Captured;
    } else if (r.ray_status == RayStatus::Escaped and r.crossed and
               not r.ambiguous and not r.grazing and not r.degenerate_pole) {
      answers[i] = {Visibility::Sky, r.sky_direction};
    }
  }
  return answers;
}
}  // namespace ray_tracing::screen
