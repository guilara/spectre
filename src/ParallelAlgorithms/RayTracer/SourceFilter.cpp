// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/SourceFilter.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace ray_tracing::screen {
SourcePixel filter_sources(double omega, std::span<const SourceNode> nodes,
                           bool preview_zero) {
  SourcePixel out{};
  double total = 0.;
  bool complete = true;
  for (const auto& a : nodes) {
    if (!(a.weight >= 0.) or
        !(std::isfinite(a.displacement[0]) and
          std::isfinite(a.displacement[1])) or
        static_cast<unsigned>(a.evidence) > 3 or
        static_cast<unsigned>(a.stop) > 11 or
        ((a.stop == PhotonStop::Source) !=
         (a.evidence == SourceEvidence::Crossing)) or
        ((a.stop == PhotonStop::SupportEnd) !=
         (a.evidence == SourceEvidence::EmptySupport or
          a.evidence == SourceEvidence::SearchedSupport))) {
      throw std::invalid_argument("Invalid source contribution");
    }
    total += a.weight;
  }
  if (!(total > 0. and std::isfinite(total) and omega > 0. and
        std::isfinite(omega))) {
    throw std::invalid_argument("Invalid solid angle or weight sum");
  }
  for (const auto& a : nodes) {
    const bool displaced = a.displacement != Point{};
    auto evidence = a.evidence;
    Vector n = a.sky;
    if (evidence == SourceEvidence::Crossing) {
      if (!(std::abs(std::hypot(n[0], n[1], n[2]) - 1.) < 1.e-8)) {
        throw std::invalid_argument("Invalid source direction");
      }
      if (displaced and a.columns.has_value() and not a.flagged) {
        for (size_t i = 0; i < 3; ++i) {
          n[i] += a.displacement[0] * (*a.columns)[0][i] +
                  a.displacement[1] * (*a.columns)[1][i];
        }
        const double length = std::hypot(n[0], n[1], n[2]);
        if (length > 0. and std::isfinite(length)) {
          for (double& v : n)
            v /= length;
        } else {
          evidence = SourceEvidence::Incomplete;
        }
      } else if (displaced) {
        evidence = SourceEvidence::Incomplete;
      }
    } else if (displaced) {
      evidence = SourceEvidence::Incomplete;
    }
    const bool usable = evidence == SourceEvidence::Crossing;
    const bool missing =
        not usable and evidence != SourceEvidence::EmptySupport;
    complete = complete and not(missing and a.weight > 0.);
    out.nodes.push_back(
        {a.weight / total, evidence, usable, displaced or a.flagged, missing});
    out.assessment[static_cast<size_t>(evidence)] += a.weight;
    out.partition[usable ? 0 : missing ? 2 : 1] += a.weight;
    if (usable) {
      const auto colors = diffuse_skies(n);
      for (size_t i = 0; i < colors.size(); ++i)
        out.known[i] += colors[i] * a.weight;
    }
  }
  for (auto& v : out.assessment)
    v /= total;
  for (auto& v : out.partition)
    v /= total;
  for (size_t i = 0; i < out.known.size(); ++i) {
    out.known[i] = omega * (out.known[i] / total);
    out.upper[i] = out.known[i] + omega * out.partition[2];
    out.flux[i] = complete or preview_zero
                      ? out.known[i]
                      : std::numeric_limits<double>::quiet_NaN();
  }
  return out;
}
}  // namespace ray_tracing::screen
