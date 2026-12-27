// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <tuple>
#include <vector>

#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/SphericalFilter.hpp"

namespace ray_tracing::screen::diffuse {
/// Full centered panorama. Supply exact, compatible PhotonEvents keys.
struct Frame {
  size_t width;
  size_t height;
  std::string tangent;
  std::string ordinary;
  std::string identity() const;
};
enum class Kind { Center, Direct };
enum class Status { Completed, Failed, Aborted };
enum class Policy { AmSigma, AmGeom };
struct Work {
  uint64_t queries = 0, attempts = 0, probes = 0;
  bool operator==(const Work&) const = default;
};
struct Terminal {
  SourceAssessment assessment = SourceAssessment::Incomplete;
  PhotonStop stop = PhotonStop::Failed;
  Vector sky{};
};
struct Center {
  Terminal result{};
  Vector launch{};
  Basis axes{}, columns{};
  DerivativeReason reason = DerivativeReason::Missing;
};
/// One request batch, all keys relative to the same frame and kind.
/// Owner and generation are routing data only.
struct Request {
  std::string frame;
  Kind kind;
  uint64_t owner, generation;
  std::vector<size_t> keys;
  /// Optional previously certified aggregate reservation. No live enforcement.
  std::optional<uint64_t> reservation{};
  bool operator==(const Request&) const = default;
};
template <class Value>
struct Reply {
  size_t key;
  Work work;
  Status status;
  Value value;
};
template <class Value>
struct Batch {
  Request request;
  std::vector<Reply<Value>> rows;
};
/// Fractional indices for trace_event_sample (zero at the first center).
Point event_pixel(const Frame& frame, Kind kind, size_t key);
/// Copy a single completed event, without retaining session storage.
Reply<Center> center_reply(size_t key, const EventSample& sample);
Reply<Terminal> direct_reply(size_t key, const EventSample& sample);

/// Validate a complete reply (including explicit failures) and total its work.
/// Reconciliation must precede commit. Missing or repeated keys are errors.
Work reconcile(const Frame& frame, const Request& expected,
               const Batch<Terminal>& batch);
Work reconcile(const Frame& frame, const Request& expected,
               const Batch<Center>& batch);
/// Count and retrospective limits are independent of ranking.
struct Prefix {
  std::vector<size_t> keys;
  uint64_t spent;
  std::optional<uint64_t> next, slack;
};
uint64_t allowance(uint64_t tangent_queries, unsigned numerator,
                   unsigned denominator);
Prefix select(std::span<const size_t> order, std::span<const uint64_t> charges,
              size_t count, std::optional<uint64_t> budget);
struct Score {
  bool boundary = false;
  double influence = 0., mixing = 0.;
  std::optional<double> sigma{}, severity{};
};
/// Exact policy tuple for a validated score and physical key.
std::tuple<int, double, double, size_t> sort_key(const Score& score, size_t key,
                                                 Policy policy);
double footprint_denominator(std::span<const SphericalOccurrence> row);
std::vector<size_t> rank(std::span<const Score> scores, Policy policy);
double stretch(Basis columns);
struct Prediction {
  Vector sky{};
  SourceAssessment assessment = SourceAssessment::Incomplete;
  std::optional<double> excursion{};
};
struct Pixel {
  Colors preview_zero{}, intensity{}, flux{};
  double denominator = 0., omega = 0., unknown = 0.;
};
/// One raw occurrence, before normalization. Empty light means unknown.
/// An established absence has present, all-zero light.
struct Contribution {
  double weight;
  std::optional<Colors> light;
};
Pixel filter_pixel(double omega, std::span<const Contribution> row);

/// Serial validation frame. No session, solver, mutable cache or parallel loop.
/// Borrowed inputs need only live through their call. Scores are immutable.
class Renderer {
 public:
  static size_t storage_bytes(size_t width, size_t height);
  Renderer(const Frame& frame, const Request& expected,
           const Batch<Center>& centers, size_t byte_limit);
  const std::vector<Score>& scores() const { return scores_; }
  const std::vector<Prediction>& predictions() const { return predictions_; }
  const SphericalFilter& layout() const { return layout_; }
  Work tangent_work() const { return total_; }
  /// Each call starts from B. A failed or aborted reply retains B.
  std::vector<Pixel> render(const Request& expected,
                            const Batch<Terminal>& replacements, size_t first,
                            size_t count,
                            SkyFunction sky = diffuse_skies) const;

 private:
  Frame frame_;
  SphericalFilter layout_;
  Work total_;
  std::vector<Score> scores_;
  std::vector<Prediction> predictions_;
};
}  // namespace ray_tracing::screen::diffuse
