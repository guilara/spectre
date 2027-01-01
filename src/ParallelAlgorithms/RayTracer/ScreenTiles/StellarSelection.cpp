// Distributed under the MIT License.
// See LICENSE.txt for details.
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarPlan.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace screen_tiles::stars {
namespace {
using A = ray_tracing::SourceAssessment;
stellar::Answer sky(A a, bool valid, stellar::Vector v) {
  if (valid && a == A::Crossing)
    return {stellar::State::valid, v};
  return {a == A::ModelAbsent ? stellar::State::captured
                              : stellar::State::unavailable,
          {}};
}
}  // namespace
stellar::Primary primary(const diffuse::Center& c) {
  return {sky(c.result.assessment,
              c.reason == ray_tracing::DerivativeReason::Valid, c.result.sky),
          c.launch, c.axes, c.columns};
}
stellar::Answer prediction(const SamplePlan& plan, size_t q,
                           const diffuse::Center& c) {
  plan.position(q);
  const auto p = diffuse::reconstruct(plan.layout(), q, c);
  return sky(p.assessment, p.excursion.has_value(), p.sky);
}

Purchases select(const SamplePlan& plan, const Centers& get) {
  const auto& l = plan.layout();
  const auto counts = plan.counts();
  const auto b = plan.output();
  const bool full = plan.detector().full;
  const auto targets = full ? b : stellar::stamps;
  // Reconstruct the reverse footprint in global target order. A radius-two
  // stencil cannot see another target outside this expanded native tile.
  using Entry = std::pair<Priority, size_t>;
  std::vector<Entry> heap;
  heap.reserve(counts.purchases);
  size_t seen = 0;
  for (size_t tile = 0; tile < l.count(); ++tile) {
    const auto r = l.rectangle(tile);
    if (!full &&
        (int(r.x) >= b.right + 2 || int(r.y) >= b.bottom + 2 ||
         int(r.x + r.width) <= b.left - 2 || int(r.y + r.height) <= b.top - 2))
      continue;
    const auto owned = l.owned(tile);
    auto pixels = l.pixels(tile, 2);
    std::erase_if(pixels, [&](size_t p) {
      const int x = int(p % l.width()), y = int(p / l.width());
      return x < targets.left || x >= targets.right || y < targets.top ||
             y >= targets.bottom;
    });
    diffuse::Stencil stencil(l, pixels);
    std::vector<A> classes;
    classes.reserve(stencil.keys().size());
    for (auto q : stencil.keys())
      classes.push_back(get(q / 8).result.assessment);
    std::vector<Score> scores(8 * owned.size());
    for (size_t i = 0; i < owned.size(); ++i) {
      const auto p = owned[i];
      const auto [x, y] = l.plane()->center(p);
      if (x < b.left - 2 || y < b.top - 2 || x >= b.right + 2 ||
          y >= b.bottom + 2)
        continue;
      const auto neighbors = diffuse::neighbors(l, p);
      std::array<diffuse::Center, 4> edges;
      for (size_t j = 0; j < 4; ++j)
        edges[j] = get(neighbors[j]);
      std::fill_n(scores.data() + 8 * i, 8,
                  diffuse::donor_score(get(p), edges));
    }
    for (size_t i = 0; i < pixels.size(); ++i)
      diffuse::transpose_row(l, tile, pixels[i], stencil.taps(i),
                             stencil.keys(), stencil.mixture(i, classes),
                             scores, false, owned);
    for (size_t j = 0; j < scores.size(); ++j) {
      const auto q = 8 * owned[j / 8] + j % 8;
      if (!full) {
        const auto [x, y] = l.plane()->center(q / 8);
        if (x < b.left - 2 || y < b.top - 2 || x >= b.right + 2 ||
            y >= b.bottom + 2)
          continue;
      }
      if (!plan.eligible(q))
        continue;
      ++seen;
      if (!(scores[j].influence > 0))
        throw std::logic_error("Missing stellar footprint");
      const Entry entry{priority(scores[j], q), q};
      if (heap.size() == counts.purchases) {
        if (heap.empty() || entry >= heap.front())
          continue;
        std::pop_heap(heap.begin(), heap.end());
        heap.pop_back();
      }
      heap.push_back(entry);
      std::push_heap(heap.begin(), heap.end());
    }
  }
  if (seen != counts.eligible || heap.size() != counts.purchases)
    throw std::logic_error("Incomplete stellar selection");
  Purchases result{};
  result.detector = plan.detector();
  if (!heap.empty()) {
    result.cutoff = heap.front().second;
    result.threshold = heap.front().first;
  }
  result.keys.reserve(heap.size());
  for (auto& entry : heap)
    result.keys.push_back(entry.second);
  std::sort(result.keys.begin(), result.keys.end());
  return result;
}

OwnerMask Purchases::choices(const SamplePlan& plan, size_t owner) const {
  if (plan.detector() != detector)
    throw std::invalid_argument("Wrong stellar mask domain");
  OwnerMask::Bytes bits(OwnerMask::payload_size(plan.layout(), owner));
  plan.owned(owner, [&](Address a, size_t q) {
    if (std::binary_search(keys.begin(), keys.end(), q))
      bits.at(a.local) |= static_cast<uint8_t>(1u << a.slot);
  });
  return OwnerMask(plan.layout(), owner, std::move(bits));
}

JoinedSamples::JoinedSamples(SamplePlan plan, Centers centers,
                             const Purchases& mask,
                             std::span<const Ordinary> replies)
    : plan_(std::move(plan)), centers_(std::move(centers)), replies_(replies) {
  if (!centers_ || mask.detector != plan_.detector() ||
      replies.size() != mask.keys.size() ||
      replies.size() != plan_.counts().purchases)
    throw std::invalid_argument("Incomplete stellar Rays join");
  for (size_t i = 0; i < replies.size(); ++i) {
    const auto& r = replies[i];
    if (r.key != mask.keys[i] || (i && replies[i - 1].key >= r.key) ||
        r.status != diffuse::Status::Completed || r.work.attempts != 1 ||
        !plan_.eligible(r.key))
      throw std::invalid_argument("Invalid stellar replacement");
  }
}
const diffuse::Center& JoinedSamples::center(size_t p) const {
  plan_.grant_owner(p);
  return centers_(p);
}
const Ordinary* JoinedSamples::replacement(size_t q) const {
  plan_.position(q);
  auto it =
      std::lower_bound(replies_.begin(), replies_.end(), q,
                       [](const auto& r, size_t key) { return r.key < key; });
  return it != replies_.end() && it->key == q ? &*it : nullptr;
}
stellar::Site JoinedSamples::site(size_t q,
                                  const stellar::Reply* retained) const {
  const auto xy = plan_.position(q);
  if (retained && retained->key != q)
    throw std::invalid_argument("Wrong retained stellar prediction");
  stellar::Site s{
      q, xy[0], xy[1],
      retained ? retained->answer : prediction(plan_, q, center(q / 8))};
  if (const auto* r = replacement(q))
    s.correction = sky(r->value.assessment, true, r->value.sky);
  return s;
}
}  // namespace screen_tiles::stars
