// Distributed under the MIT License.
// See LICENSE.txt for details.
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarRun.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenResults.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarPlan.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include "IO/StarCatalog/Resident.hpp"

namespace screen_tiles::stars {
namespace d = ray_tracing::screen::diffuse;
using A = ray_tracing::SourceAssessment;
struct Run {
  stellar::Spatial::Handle sky;
  SamplePlan samples{Detector{}};
  stellar::Geometry geometry;
  std::map<size_t, d::Center> centers;
  std::vector<stellar::Reply> predictions;
  std::vector<Ordinary> answers;
  Purchases selected;
  std::vector<Message> grants;
  size_t cursor{};
};
namespace {
void check(bool ok) {
  if (!ok)
    throw std::runtime_error("Invalid stellar grant, answer or join");
}
PhysicalFrame camera(Detector detector) {
  PhysicalFrame f{};
  f.width = detector.width;
  f.height = detector.height;
  f.horizontal = 60.;
  f.margin = true;
  f.event = {
      0.,
      {30., 0., 0.},
      {1.0350983390135313, 0., 0., 0.},
      {-0.06873217490352687, -0.9622504486493763, 0.0890870806374748, 0.},
      {0., 0., 0., 1.},
      {0.0061475926130276455, 0.08606629658238704, 0.9960238411119947, 0.}};
  return f;
}
void predict(Run& run) {
  run.predictions.clear();
  for (const auto& site : run.geometry.sites) {
    run.predictions.push_back(
        {site.id,
         prediction(run.samples, site.id, run.centers.at(site.id / 8))});
  }
}
void grants(Controller& c, Run& run, const Ids& keys, Kind stage) {
  c.stage = stage;
  run.cursor = 0;
  run.grants.clear();
  for (size_t tile = 0; tile < 6; ++tile) {
    Message next{};
    next.generation = c.generation;
    next.kind = stage;
    next.destination = tile;
    const auto flush = [&] {
      if (next.ids.empty())
        return;
      next.ordinal = ++c.seen[tile];
      next.count = next.ids.size();
      run.grants.push_back(next);
      next.ids.clear();
    };
    for (auto key : keys) {
      auto p = stage == Kind::Rays ? key / 8 : key;
      const size_t owner = run.samples.grant_owner(p);
      if (owner != tile)
        continue;
      next.ids.push_back(key);
      if (next.ids.size() == 16)
        flush();
    }
    flush();
  }
  check(!run.grants.empty());
}
void finish(Controller& c, const Request& request) {
  auto& r = *c.stellar_run;
  check(r.centers.size() == 2304 && r.answers.size() == 975 &&
        r.selected.keys.size() == 975 && r.cursor == r.grants.size());
  std::sort(r.answers.begin(), r.answers.end(),
            [](auto& a, auto& b) { return a.key < b.key; });
  const JoinedSamples joined(
      r.samples, [&](size_t p) -> const d::Center& { return r.centers.at(p); },
      r.selected, r.answers);
  for (size_t i = 0; i < r.geometry.sites.size(); ++i) {
    auto& site = r.geometry.sites[i];
    site = joined.site(
        site.id, request.storage == "Retain" ? &r.predictions.at(i) : nullptr);
  }
  const auto counts = launch_counts();
  check(counts.primary == 2304 && counts.ordinary == 975);
  std::printf("STELLAR_RAYS_JOIN,%zu,%zu\n", counts.primary, counts.ordinary);
  check_environment();
  std::optional<stellar::HybridBeam> hybrid;
  if (request.hybrid || request.elliptical) {
    hybrid = stellar::HybridBeam{
        [&joined](stellar::Id pixel) { return primary(joined.center(pixel)); }};
  }
  WindowResult result{};
  if (request.elliptical) {
    stellar::Settings settings{3840, 2160, 1920 * std::sqrt(3.), stellar::crop,
                               stellar::stamps};
    settings.max_pixels = 1024;
    result.frame =
        stellar::render_elliptical(*r.sky, settings, *hybrid, 100000);
  } else {
    result =
        render_window(*r.sky, r.geometry.sites, r.geometry.cells, {}, hybrid);
  }
  publish(request, result.frame.light, result.inside, result.spill,
          r.geometry.sites);
  c.published = true;
  c.stellar_run.reset();
  c.stage = Kind::Release;
  std::puts("STELLAR_DRAINED");
}
}  // namespace
std::optional<Message> start(Controller& c, const Config& config,
                             size_t workers, size_t nodes, size_t count) {
  const auto& request = *config.stellar_request;
  check_environment();
  admit(config.capacity, workers, nodes);
  check(config.width == request.detector.width &&
        config.height == request.detector.height && config.side == 32 &&
        config.capacity == request.budget);
  if (request.detector.full) {
    check(request.validate && request.inventory.empty() && count == 1);
    (void)SamplePlan(request.detector).counts();
    return {};
  }
  check(count == 6 && !c.generation && !c.stellar_run);
  c.generation = 1;
  c.owners = config.placement(workers, {});
  c.seen.assign(6, 0);
  if (!request.inventory.empty()) {
    check(request.validate);
    auto catalog = star_catalog::Resident::open(request.file, request.inventory,
                                                config.capacity);
    size_t hits = 0;
    catalog.visit({{81.28, -57.78}, .15}, 4096, [&](size_t, const auto&) {
      ++hits;
      return true;
    });
    std::printf("Resident D1 crossing hits %zu\n", hits);
    return {};
  }
  if (request.validate) {
    (void)open_sky(request);
    return {};
  }
  image::check_destination(request.directory, plan(request).image,
                           request.attempt);
  auto sky = open_sky(request);
  auto& r = *(c.stellar_run = std::make_shared<Run>());
  r.sky = std::move(sky);
  r.geometry =
      stellar::make_window([&](auto q) { return r.samples.position(q); });
  Ids keys;
  r.samples.visit(r.samples.context(),
                  [&](int, int, auto key) { keys.push_back(key.value()); });
  grants(c, r, keys, Kind::Centers);
  return r.grants.front();
}
Message execute(TileState& state, const Config& config, size_t tile, int pe,
                Message grant) {
  const bool primary = grant.kind == Kind::Centers;
  check(config.stellar_request && !config.stellar_request->validate &&
        (primary || grant.kind == Kind::Rays) && grant.destination == tile &&
        grant.generation == 1 && grant.ordinal == state.generation + 1 &&
        grant.count == grant.ids.size() && grant.count > 0 &&
        grant.count <= 16 && grant.data.empty());
  check(std::is_sorted(grant.ids.begin(), grant.ids.end()) &&
        std::adjacent_find(grant.ids.begin(), grant.ids.end()) ==
            grant.ids.end());
  const SamplePlan samples(config.stellar_request->detector);
  check(!config.stellar_request->detector.full);
  for (auto key : grant.ids) {
    const auto p = primary ? key : key / 8;
    check(tile == samples.grant_owner(p));
  }
  state.generation = grant.ordinal;
  auto f = camera(config.stellar_request->detector);
  for (auto key : grant.ids) {
    const auto launch =
        analytic_launch(f, primary ? d::Kind::Center : d::Kind::Direct, key);
    const auto reply = d::direct_reply(key, launch.sample);
    check(reply.status == d::Status::Completed && reply.work.attempts == 1);
    auto fields = result_fields(launch.sample, reply, primary);
    grant.data.insert(grant.data.end(), fields.begin(), fields.end());
  }
  grant.kind = Kind::Done;
  grant.pe = pe;
  grant.source = tile;
  return grant;
}
std::optional<Message> collect(Controller& c, const Config& config,
                               const Message& msg) {
  check(c.stellar_run && !c.published);
  auto& r = *c.stellar_run;
  const auto& expected = r.grants.at(r.cursor);
  const bool primary = c.stage == Kind::Centers;
  const size_t stride = primary ? 21 : 5;
  check(msg.kind == Kind::Done && msg.generation == c.generation &&
        msg.ordinal == expected.ordinal && msg.source == expected.destination &&
        msg.destination == msg.source && msg.pe >= 0 &&
        size_t(msg.pe) == c.owners.at(msg.source) && msg.ids == expected.ids &&
        msg.count == msg.ids.size() && msg.data.size() == stride * msg.count);
  for (size_t i = 0; i < msg.count; ++i) {
    const auto key = msg.ids[i];
    const auto* v = msg.data.data() + i * stride;
    const auto vec = [v](size_t j) {
      return stellar::Vector{v[j], v[j + 1], v[j + 2]};
    };
    check(v[0] == std::floor(v[0]) && v[1] == std::floor(v[1]) && v[0] >= 0 &&
          v[0] <= 3 && v[1] >= 0 && v[1] <= 11);
    const auto a = static_cast<A>(int(v[0]));
    if (primary) {
      d::Center center{};
      center.result = {a, static_cast<ray_tracing::PhotonStop>(int(v[1])),
                       vec(2)};
      center.launch = vec(5);
      center.axes = {vec(8), vec(11)};
      center.columns = {vec(14), vec(17)};
      check(v[20] == std::floor(v[20]) && v[20] >= 0 && v[20] <= 11);
      center.reason = static_cast<ray_tracing::DerivativeReason>(int(v[20]));
      check(r.centers.emplace(key, center).second);
    } else
      r.answers.push_back(
          {key,
           {0, 1, 0},
           d::Status::Completed,
           {a, static_cast<ray_tracing::PhotonStop>(int(v[1])), vec(2)}});
  }
  if (++r.cursor < r.grants.size())
    return r.grants[r.cursor];
  if (primary) {
    check(r.centers.size() == 2304);
    if (config.stellar_request->storage == "Retain")
      predict(r);
    r.selected = select(r.samples, [&](size_t p) -> const d::Center& {
      return r.centers.at(p);
    });
    grants(c, r, r.selected.keys, Kind::Rays);
    return r.grants.front();
  }
  finish(c, *config.stellar_request);
  return {};
}
}  // namespace screen_tiles::stars
