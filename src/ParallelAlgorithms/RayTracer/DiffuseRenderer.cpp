// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"

#include <algorithm>
#include <array>
#include <blaze/math/lapack/clapack/gesdd.h>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <tuple>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen::diffuse {
namespace {
using detail::require;
using Assessment = SourceAssessment;
size_t samples(size_t w, size_t h) {
  require(w >= 4 and w % 2 == 0 and h >= 2);
  return C8{w, h, true, 0.}.size();
}
uint64_t plus(uint64_t a, uint64_t b) {
  if (b > std::numeric_limits<uint64_t>::max() - a) {
    throw std::overflow_error("Diffuse work overflow");
  }
  return a + b;
}
void validate(const Terminal& t) {
  require(t.assessment >= Assessment::Crossing and
          t.assessment <= Assessment::Incomplete and
          t.stop >= PhotonStop::Source and t.stop <= PhotonStop::Ambiguous);
  if (t.assessment == Assessment::Crossing) {
    require(t.stop == PhotonStop::Source and
            std::abs(detail::length(t.sky) - 1.) < 1.e-9);
  }
}
void validate(const Center& c) {
  validate(c.result);
  require(c.reason >= DerivativeReason::Valid and
          c.reason <= DerivativeReason::Ambiguous);
  if (c.reason == DerivativeReason::Valid) {
    require(c.result.assessment == Assessment::Crossing);
  }
}
template <typename V>
Work check(const Frame& f, const Request& expected, const Batch<V>& b,
           Kind kind) {
  require(expected.kind == kind and expected.frame == f.identity() and
          b.request == expected and b.rows.size() == expected.keys.size());
  const auto n = samples(f.width, f.height) / (kind == Kind::Center ? 8 : 1);
  std::vector<unsigned char> seen(n);
  for (auto k : expected.keys) {
    require(k < n and seen[k] == 0);
    seen[k] = 1;
  }
  Work total{};
  for (const auto& row : b.rows) {
    require(row.key < n and seen[row.key] == 1);
    seen[row.key] = 2;
    if (row.status == Status::Completed) {
      validate(row.value);
    } else {
      require(row.status == Status::Failed or row.status == Status::Aborted);
    }
    total.queries = plus(total.queries, row.work.queries);
    total.attempts = plus(total.attempts, row.work.attempts);
    total.probes = plus(total.probes, row.work.probes);
  }
  require(not expected.reservation or total.queries <= *expected.reservation);
  return total;
}
template <class Row>
double denominator(const Row& row) {
  double sum = 0.;
  // Neumaier summation matches the binary64 sum used for v1 rows.
  double correction = 0.;
  for (const auto& entry : row) {
    const double x = entry.weight;
    const double next = sum + x;
    correction += sum >= x ? (sum - next) + x : (x - next) + sum;
    sum = next;
  }
  sum += correction;
  require(sum > 0. and std::isfinite(sum));

  return sum;
}
size_t checked_width(const Frame& f, size_t limit) {
  require(Renderer::storage_bytes(f.width, f.height) <= limit);
  return f.width;
}
// Validate the common scene without discarding the path-specific fields
// from the durable frame identity.
auto scene_fields(const std::string& key, bool tangent) {
  std::istringstream stream(key);
  std::map<std::string, std::string> fields;
  for (std::string line; std::getline(stream, line);) {
    const auto i = line.find('=');
    require(i != std::string::npos and i > 0 and i + 1 < line.size());
    require(fields.emplace(line.substr(0, i), line.substr(i + 1)).second);
  }
  require(fields["EventMethod"] == (tangent ? "Tangent" : "Ray"));
  require(fields["Evolution"] == (tangent ? "DOPRI5/21" : "DOPRI5/7"));
  fields.erase("Evolution");
  fields.erase("EventMethod");
  if (tangent) {
    require(fields["RestartCenter"] == "0");
    fields.erase("RestartCenter");
  }
  return fields;
}
}  // namespace
std::string Frame::identity() const {
  samples(width, height);
  auto fields = scene_fields(tangent, true);
  require(fields == scene_fields(ordinary, false));
  require(fields["Projection"] == "Spherical(AngularExtent)" and
          fields["ProjectionParameter0"] == "360" and
          fields["ProjectionParameter1"] == "180" and
          fields["CenterRays"] == "1" and fields["OnlyUpperHalf"] == "0" and
          fields["ResolutionRight"] == std::to_string(width) and
          fields["ResolutionDown"] == std::to_string(height) and
          fields["NumRays"] == std::to_string(width * height));
  for (const auto* name :
       {"Background", "Epoch", "CameraPositionX", "CameraRightX",
        "TargetRadius", "Solver", "AbsTol", "RelTol", "IntegrationTime"}) {
    require(fields.contains(name));
  }
  return std::string(width * height > (1UL << 24)
                         ? "SphericalFilter-v1/C8-r0-v2/7562000/log/"
                         : "SphericalFilter-v1/C8-r0-v1/7562000/log/") +
         std::to_string(width) + "/" + std::to_string(height) + "/" +
         std::to_string(tangent.size()) + "/" + tangent + ordinary;
}

Point event_pixel(const Frame& frame, Kind kind, size_t key) {
  const auto n = samples(frame.width, frame.height);
  if (kind == Kind::Center) {
    require(key < n / 8);
    return {static_cast<double>(key % frame.width),
            static_cast<double>(key / frame.width)};
  }
  require(kind == Kind::Direct and key < n);
  const auto pos = C8{frame.width, frame.height, true, 0.}.position(key);
  return {pos[0] - .5, pos[1] - .5};
}

Reply<Terminal> direct_reply(size_t key, const EventSample& sample) {
  require(sample.members.size() == 1);
  const auto& m = sample.members.front();
  const auto assessment = assess_source(m.result);
  require(assessment != Assessment::Crossing or m.sky.has_value());
  Terminal result{assessment, m.result.stop, m.sky.value_or(Vector{})};
  validate(result);
  return {
      key, {m.result.queries, m.attempts, m.probes}, Status::Completed, result};
}

Reply<Center> center_reply(size_t key, const EventSample& sample) {
  const auto row = direct_reply(key, sample);
  const auto& m = sample.members.front();
  if (sample.reason == DerivativeReason::Valid) {
    require(sample.jacobian.has_value() and
            not sample.screen.degenerate_pole and not m.result.grazing and
            not m.result.ambiguous and not m.boundary);
  }
  Center value{row.value, sample.screen.direction, sample.screen.tangents,
               sample.jacobian.value_or(Basis{}), sample.reason};
  validate(value);
  return {key, row.work, row.status, value};
}

Work reconcile(const Frame& f, const Request& r, const Batch<Terminal>& b) {
  return check(f, r, b, Kind::Direct);
}
Work reconcile(const Frame& f, const Request& r, const Batch<Center>& b) {
  return check(f, r, b, Kind::Center);
}
uint64_t allowance(uint64_t q, unsigned n, unsigned d) {
  require(d != 0 and n <= d);
  return q / d * n + (q % d) * n / d;
}
Prefix select(std::span<const size_t> order, std::span<const uint64_t> charges,
              size_t count, std::optional<uint64_t> budget) {
  require(order.size() == charges.size() and count <= order.size());
  std::vector<bool> seen(order.size());
  for (auto k : order) {
    require(k < order.size() and not seen[k]);
    seen[k] = true;
  }
  Prefix out{{}, 0, std::nullopt, budget};
  out.keys.reserve(count);
  for (size_t k : order) {
    const auto cost = charges[k];
    if (out.keys.size() == count or (budget and cost > *budget - out.spent)) {
      out.next = cost;
      break;
    }
    out.spent = plus(out.spent, cost);
    out.keys.push_back(k);
  }
  if (budget) {
    out.slack = *budget - out.spent;
  }
  return out;
}
double stretch(Basis columns) {
  // Match the archived two-row (angular axis, sky component) DGESDD.
  std::array<double, 6> a{};
  for (size_t j = 0; j < 6; ++j) {
    a[j] = columns[j % 2][j / 2];
    require(std::isfinite(a[j]));
  }
  std::array<double, 2> s{};
  std::array<double, 128> work{};
  std::array<blaze::blas_int_t, 16> indices{};
  blaze::blas_int_t info = 0;
  double u = 0., v = 0.;
  blaze::gesdd('N', 2, 3, a.data(), 2, s.data(), &u, 1, &v, 1, work.data(), 128,
               indices.data(), &info);
  require(info == 0 and std::isfinite(s[0]) and s[0] >= 0.);
  return s[0];
}
std::tuple<int, double, double, size_t> sort_key(const Score& s, size_t q,
                                                 Policy policy) {
  const bool sigma = policy == Policy::AmSigma;
  const bool eligible =
      sigma ? s.sigma.has_value() : s.severity.value_or(0.) > 1.;
  const int tier = s.boundary ? 0 : eligible ? 1 : 2;
  const double value = tier == 0   ? s.mixing
                       : tier == 1 ? *(sigma ? s.sigma : s.severity)
                                   : 0.;
  return {tier, -value, -s.influence, q};
}
double footprint_denominator(std::span<const SphericalOccurrence> row) {
  return denominator(row);
}
std::vector<size_t> rank(std::span<const Score> scores, Policy policy) {
  require(policy == Policy::AmSigma or policy == Policy::AmGeom);
  for (const auto& a : scores) {
    for (double v : {a.influence, a.mixing, a.sigma.value_or(0.),
                     a.severity.value_or(0.)}) {
      require(std::isfinite(v) and v >= 0.);
    }
  }
  std::vector<size_t> order(scores.size());
  std::iota(order.begin(), order.end(), size_t{0});
  const auto priority = [&](size_t q) {
    return sort_key(scores[q], q, policy);
  };
  std::sort(order.begin(), order.end(),
            [&](size_t a, size_t b) { return priority(a) < priority(b); });
  return order;
}
size_t Renderer::storage_bytes(size_t w, size_t h) {
  const size_t n = samples(w, h);
  constexpr size_t per = sizeof(Point) + sizeof(Score) + sizeof(Prediction);
  require(n <= std::numeric_limits<size_t>::max() / per);
  return per * n;
}
Renderer::Renderer(const Frame& f, const Request& expected,
                   const Batch<Center>& b, size_t byte_limit)
    : frame_(f),
      layout_(checked_width(f, byte_limit), f.height),
      total_(reconcile(f, expected, b)),
      scores_(layout_.positions().size()),
      predictions_(scores_.size()) {
  const size_t w = f.width, n = scores_.size() / 8;
  require(b.rows.size() == n);
  std::vector<const Center*> centers(n);
  for (const auto& row : b.rows) {
    require(row.status == Status::Completed);
    centers[row.key] = &row.value;
    const Vector launch =
        layout_.direction({row.key % w + .5, row.key / w + .5});
    require(detail::length(detail::add(
                launch, detail::scale(row.value.launch, -1.))) < 1.e-9);
  }
  for (size_t p = 0; p < n; ++p) {
    const auto& c = *centers[p];
    const size_t x = p % w, base = p - x, pole = base + (x + w / 2) % w;
    const std::array<size_t, 4> adjacent{
        base + (x + w - 1) % w, base + (x + 1) % w, p < w ? pole : p - w,
        p >= n - w ? pole : p + w};
    Score score{};
    const bool valid = c.reason == DerivativeReason::Valid;
    if (valid) {
      score.sigma = stretch(c.columns);
    }
    for (auto k : adjacent) {
      const auto& other = *centers[k];
      score.boundary |= c.result.assessment != other.result.assessment;
      if (valid and other.reason == DerivativeReason::Valid) {
        const auto y = predict_spherical(c.launch, other.launch, c.axes,
                                         c.result.sky, c.columns);
        const double r = detail::angle(y.sky, other.result.sky);
        score.severity = std::max(score.severity.value_or(0.), r / .001);
      }
    }
    for (size_t q = 8 * p; q < 8 * p + 8; ++q) {
      scores_[q] = score;
      auto& result = predictions_[q];
      result.assessment = c.result.assessment;
      result.sky.fill(std::numeric_limits<double>::quiet_NaN());
      if (valid) {
        const auto y = predict_spherical(
            c.launch, layout_.direction(layout_.positions()[q]), c.axes,
            c.result.sky, c.columns);
        result.sky = y.sky;
        result.excursion = y.excursion;
        scores_[q].severity =
            std::max(score.severity.value_or(0.), y.excursion / .01);
      }
    }
  }
  // Accumulate in CSR occurrence order, with explicit fused transpose updates.
  for (size_t p = 0; p < n; ++p) {
    auto row = layout_.occurrences(p);
    const double sum = denominator(row);
    for (auto& entry : row) {
      entry.weight /= sum;
    }
    std::array<double, 4> fractions{};
    for (auto [q, l] : row) {
      fractions[static_cast<size_t>(predictions_[q].assessment)] += l;
    }
    double mixed = 0.;
    for (size_t h = 0; h < 4; ++h) {
      for (size_t k = 0; k < h; ++k) {
        mixed += 2. * fractions[h] * fractions[k];
      }
    }
    const double omega = layout_.area(p);
    for (auto [q, l] : row) {
      auto& s = scores_[q];
      s.influence = std::fma(l, omega, s.influence);
      s.mixing = std::fma(l, omega * mixed, s.mixing);
    }
  }
}

Pixel filter_pixel(double omega, std::span<const Contribution> row) {
  require(omega > 0. and std::isfinite(omega));
  Pixel pixel{};
  pixel.omega = omega;
  pixel.denominator = denominator(row);
  for (const auto& entry : row) {
    require(entry.weight > 0.);
    const double l = entry.weight / pixel.denominator;
    require(l > 0.);
    if (not entry.light) {
      pixel.unknown += l;
      continue;
    }
    for (size_t j = 0; j < pixel.preview_zero.size(); ++j) {
      const double value = (*entry.light)[j];
      require(std::isfinite(value));
      pixel.preview_zero[j] = std::fma(l, value, pixel.preview_zero[j]);
    }
  }
  for (size_t j = 0; j < pixel.intensity.size(); ++j) {
    pixel.intensity[j] = pixel.unknown > 0.
                             ? std::numeric_limits<double>::quiet_NaN()
                             : pixel.preview_zero[j];
    pixel.flux[j] = pixel.omega * pixel.intensity[j];
  }
  return pixel;
}

std::vector<Pixel> Renderer::render(const Request& expected,
                                    const Batch<Terminal>& b, size_t first,
                                    size_t count, SkyFunction sky) const {
  const size_t n = scores_.size() / 8;
  require(first <= n and count <= n - first and sky != nullptr);
  reconcile(frame_, expected, b);
  if (count == 0) {
    return {};
  }
  std::vector<const Terminal*> direct(scores_.size());
  for (const auto& row : b.rows) {
    if (row.status == Status::Completed) {
      direct[row.key] = &row.value;
    }
  }
  std::vector<Pixel> output(count);
  // At most 5 x 5 cells with eight slots each, including aliases.
  std::vector<Contribution> row;
  row.reserve(200);
  for (size_t i = 0; i < count; ++i) {
    row.clear();
    for (auto [q, weight] : layout_.occurrences(first + i)) {
      const auto& pred = predictions_[q];
      const auto* r = direct[q];
      auto& entry = row.emplace_back(Contribution{weight, std::nullopt});
      if (r != nullptr) {
        if (r->assessment == Assessment::ModelAbsent) {
          entry.light = Colors{};
        } else if (r->assessment == Assessment::Crossing) {
          entry.light = sky(r->sky);
        }
      } else if (pred.excursion) {
        entry.light = sky(pred.sky);
      }
    }
    output[i] = filter_pixel(layout_.area(first + i), row);
  }
  return output;
}
}  // namespace ray_tracing::screen::diffuse
