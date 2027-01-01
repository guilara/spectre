// Distributed under the MIT License.
// See LICENSE.txt for details.
#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <string_view>
#include <yaml-cpp/yaml.h>

#include "Framework/TestHelpers.hpp"
#include "Informer/InfoFromBuild.hpp"
#include "Options/ParseOptions.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OptionTags.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarPlan.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarRun.hpp"

namespace {
using namespace screen_tiles;
using namespace screen_tiles::stars;
namespace d = ray_tracing::screen::diffuse;
using A = ray_tracing::SourceAssessment;
using V = stellar::Vector;
using Id = stellar::Id;

void projection(const SamplePlan& plan, double u, double v) {
  const auto w = plan.layout().width(), h = plan.layout().height();
  const double x = u * w, y = v * h;
  const auto s = plan.direction(x, y);
  V n{x - w * .5, w * std::sqrt(.75), h * .5 - y};
  const double length = std::hypot(n[0], n[1], n[2]);
  for (auto& k : n)
    k /= length;
  for (size_t k = 0; k < 3; ++k) {
    CHECK(std::abs(s.direction[k] - n[k]) < 1.e-13);
    for (size_t j = 0; j < 2; ++j) {
      const double expected =
          (j ? -1. : 1.) * ((k == 2 * j) - n[k] * n[2 * j]) / length;
      const double actual = s.tangents[0][k] * s.pixel_jacobian[0][j] +
                            s.tangents[1][k] * s.pixel_jacobian[1][j];
      CHECK(std::abs((expected - actual) * length) < 1.e-12);
    }
  }
}
size_t oracle(int x, int y, int w, int h) {
  if (y < 0 || y >= h)
    return size_t(w * h + (y < 0 ? y + 2 : y - h + 2) * (w + 4) + x + 2);
  if (x < 0 || x >= w)
    return size_t(w * h + 4 * (w + 4) + 4 * y + (x < 0 ? x + 2 : x - w + 2));
  return size_t(y * w + x);
}
void geometry(Detector spec, size_t side, size_t expected) {
  SamplePlan plan(spec, side);
  const auto c = plan.counts();
  const auto w = spec.width, h = spec.height;
  CHECK(c.visible == w * h);
  CHECK(c.centers == (w + 4) * (h + 4));
  CHECK(c.tiles == expected);
  CHECK(c.sites == 8 * c.centers);
  CHECK(c.purchases == c.eligible / 10);
  std::printf("PLAN,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu\n",
              w, h, side, c.visible, c.tiles, c.centers, c.sites, c.eligible,
              c.purchases, c.center_bytes, c.retained_bytes, c.correction_bytes,
              c.heap_bytes, c.score_bytes);
  size_t covered = 0;
  const auto cols = (w + side - 1) / side;
  for (size_t i = c.tiles; i > 0; --i) {
    const auto b = plan.tile(i - 1);
    const size_t x = (i - 1) % cols * side, y = (i - 1) / cols * side;
    REQUIRE(b.left == int(x));
    REQUIRE(b.top == int(y));
    REQUIRE(b.right == int(std::min(w, x + side)));
    REQUIRE(b.bottom == int(std::min(h, y + side)));
    covered += size_t((b.right - b.left) * (b.bottom - b.top));
  }
  CHECK(covered == c.visible);
  for (double x : {0., .5, .713, 1.})
    for (double y : {0., .5, 1.})
      projection(plan, x, y);
  projection(plan, .5 / w, .5 / h);
  CHECK_THROWS_AS(plan.tile(c.tiles), std::invalid_argument);
  CHECK_THROWS_AS(plan.position(8 * c.centers), std::out_of_range);
  CHECK_THROWS_AS(plan.key({0, 0, 8}), std::invalid_argument);
  CHECK_THROWS_AS(plan.key({c.tiles, 0, 0}), std::invalid_argument);
  for (int x : {-2, -1, 0, int(w) - 1, int(w), int(w) + 1})
    for (int y : {-2, -1, 0, int(h) - 1, int(h), int(h) + 1}) {
      const auto p = oracle(x, y, int(w), int(h));
      CHECK(plan.layout().plane()->cell(x, y) == p);
      CHECK(plan.key(plan.address(8 * p + 7)) == 8 * p + 7);
    }
}

// Whole domain reference. Sum target rows directly by global q, with no
// owner partition, top-k heap or byte encoding.
void selection(Detector spec, size_t side) {
  SamplePlan plan(spec, side);
  const auto& l = plan.layout();
  const auto c = plan.counts();
  std::map<size_t, d::Center> centers;
  plan.visit(plan.context(), [&](int x, int y, auto p) {
    const size_t key = oracle(x, y, int(spec.width), int(spec.height));
    if (p != key)
      throw std::logic_error("center alias");
    auto& r = centers[key];
    if (key % 13 == 0)
      r.result.assessment = A::ModelAbsent;
    else if (key % 7 != 0) {
      auto beam = plan.direction(x + .5, y + .5);
      r.result = {A::Crossing, ray_tracing::PhotonStop::Source, beam.direction};
      r.reason = ray_tracing::DerivativeReason::Valid;
      r.launch = beam.direction;
      r.columns = r.axes = beam.tangents;
    }
  });
  REQUIRE(centers.size() == c.centers);
  const auto lookup = [&](size_t p) -> const d::Center& {
    return centers.at(p);
  };
  std::vector<size_t> targets;
  plan.visit(spec.full ? plan.output() : stellar::stamps,
             [&](int, int, auto p) { targets.push_back(p.value()); });
  d::Stencil all(l, targets);
  std::vector<A> classes;
  for (auto q : all.keys())
    classes.push_back(lookup(q / 8).result.assessment);
  std::map<size_t, d::Score> scores;
  std::map<size_t, size_t> populations;
  const auto out = plan.output();
  ray_tracing::screen::C8 stream{8192, 8192, false, 1.};
  size_t rank = 0;
  plan.visit(plan.donors(), [&](int x, int y, auto cell) {
    for (size_t slot = 0; slot < 8; ++slot) {
      const size_t q = 8 * cell.value() + slot;
      if (plan.site_rank(q) != rank || plan.site_key(rank++) != q)
        throw std::logic_error("site rank alias");
      auto uv = stream.position(q);
      const double u = x + (uv[0] - std::floor(uv[0])),
                   v = y + (uv[1] - std::floor(uv[1]));
      if (plan.position(q) != std::array<double, 2>{u, v})
        throw std::logic_error("wrong edge position");
      const double dx = u - (.5 + std::clamp(x, out.left, out.right - 1));
      const double dy = v - (.5 + std::clamp(y, out.top, out.bottom - 1));
      if (dx * dx + dy * dy > 4)
        continue;
      auto n = d::neighbors(l, q / 8);
      scores[q] = d::donor_score(lookup(q / 8), {lookup(n[0]), lookup(n[1]),
                                                 lookup(n[2]), lookup(n[3])});
      ++populations[l.owner(q / 8)];
    }
  });
  REQUIRE(rank == c.sites);
  CHECK_THROWS_AS(plan.site_key(rank), std::invalid_argument);
  REQUIRE(scores.size() == c.eligible);
  for (size_t i = 0; i < targets.size(); ++i) {
    const auto mix = all.mixture(i, classes);
    const double area = l.plane()->area(targets[i]);
    for (auto [j, w] : all.taps(i)) {
      auto it = scores.find(all.keys()[j]);
      if (it == scores.end())
        continue;
      auto& s = it->second;
      s.influence = std::fma(w / mix.denominator, area, s.influence);
      s.mixing = std::fma(w / mix.denominator, area * mix.mixed, s.mixing);
    }
  }
  std::vector<Id> expected;
  for (const auto& entry : scores)
    expected.push_back(entry.first);
  std::sort(expected.begin(), expected.end(), [&](auto x, auto y) {
    return d::sort_key(scores.at(x), x, d::Policy::AmSigma) <
           d::sort_key(scores.at(y), y, d::Policy::AmSigma);
  });
  expected.resize(c.purchases);
  const auto mask = select(plan, lookup);
  REQUIRE(mask.cutoff == expected.back());
  CHECK(mask.threshold == priority(scores.at(*mask.cutoff), *mask.cutoff));
  std::sort(expected.begin(), expected.end());
  REQUIRE(mask.keys == expected);
  size_t wrong = 0;
  for (auto [owner, count] : populations) {
    wrong += count / 10;
    const auto bits = mask.choices(plan, owner);
    plan.owned(owner, [&](Address, size_t q) {
      if (bits.selected(q) !=
          std::binary_search(expected.begin(), expected.end(), q))
        throw std::logic_error("wrong packed choice");
    });
  }
  std::printf("SELECTION,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu\n", spec.width,
              spec.height, side, c.visible, c.eligible, c.purchases, wrong,
              size_t(*mask.cutoff));
  if (spec.width == 256) {
    CHECK(wrong != c.purchases);
  }
  std::vector<Ordinary> answers;
  for (auto q : expected)
    answers.push_back({q, {0, 1, 0}, d::Status::Completed, {}});
  JoinedSamples joined(plan, lookup, mask, answers);
  if (!spec.full) {
    CHECK(c.centers == 2304);
    CHECK(c.eligible == 9753);
    CHECK(c.sites == 15488);
    CHECK(c.purchases == 975);
    ray_tracing::screen::C8 native{3840, 2160, false, 1.};
    auto original =
        stellar::make_window([&](auto q) { return native.position(q); });
    REQUIRE(original.cells.size() == 30934);
    REQUIRE(original.sites.size() == c.sites);
    // Replay the fixed P1 reverse footprint and priority map independently
    // of owner-local target pruning and the new bounded heap.
    std::map<Priority, size_t> legacy;
    for (const auto& entry : populations) {
      const auto tile = entry.first;
      const auto owned = l.owned(tile);
      std::vector<d::Score> local(owned.size() * 8);
      for (size_t i = 0; i < owned.size(); ++i) {
        const auto p = owned[i];
        if (p % 3840 < 3732 || p % 3840 >= 3768 || p / 3840 < 2052 ||
            p / 3840 >= 2088)
          continue;
        const auto n = d::neighbors(l, p);
        std::fill_n(local.data() + 8 * i, 8,
                    d::donor_score(lookup(p), {lookup(n[0]), lookup(n[1]),
                                               lookup(n[2]), lookup(n[3])}));
      }
      for (size_t i = 0; i < targets.size(); ++i)
        d::transpose_row(l, tile, targets[i], all.taps(i), all.keys(),
                         all.mixture(i, classes), local, false, owned);
      for (auto q : original.eligible)
        if (l.owner(q / 8) == tile) {
          auto j = size_t(std::lower_bound(owned.begin(), owned.end(), q / 8) -
                          owned.begin());
          legacy.emplace(priority(local.at(8 * j + q % 8), q), q);
        }
    }
    std::vector<Id> previous;
    for (const auto& entry : legacy) {
      if (previous.size() == 975)
        break;
      previous.push_back(entry.second);
    }
    std::sort(previous.begin(), previous.end());
    REQUIRE(previous == mask.keys);
    std::printf("P1,%zu,%zu,%zu,%zu\n", centers.size(), previous.size(),
                original.sites.size(), original.cells.size());
    REQUIRE(original.eligible.size() == scores.size());
    for (auto q : original.eligible)
      if (!scores.contains(q))
        throw std::logic_error("changed P1 eligibility");
    const d::Partition before(3840, 2160, 32, 60., true);
    std::vector<stellar::Reply> predictions, direct;
    for (const auto& s : original.sites)
      predictions.push_back({s.id, prediction(plan, s.id, lookup(s.id / 8))});
    for (auto q : previous)
      direct.push_back({q, {}});
    stellar::install_answers(original, predictions, previous, direct);
    for (const auto& s : original.sites) {
      const auto now = joined.site(s.id);
      if (now.prediction.state != s.prediction.state ||
          now.prediction.direction != s.prediction.direction ||
          bool(now.correction) != bool(s.correction) ||
          (s.correction && now.correction->state != s.correction->state))
        throw std::logic_error("changed P1 installation");
      if (before.plane()->sample_direction(s.id) !=
          plan.direction(s.x, s.y).direction)
        throw std::logic_error("changed P1 projection");
      if (plan.position(s.id) != std::array<double, 2>{s.x, s.y} ||
          plan.grant_owner(s.id / 8) !=
              s.id / 8 % 3840 / 32 - 116 + 2 * (s.id / 8 / 3840 / 32 - 63))
        throw std::logic_error("changed P1 address");
    }
  }
  for (auto [q, score] : scores) {
    const bool selected =
        std::binary_search(expected.begin(), expected.end(), q);
    auto site = joined.site(q);
    const auto& center = lookup(q / 8);
    const auto p = d::reconstruct(l, q, center);
    const auto state = p.excursion ? stellar::State::valid
                       : p.assessment == A::ModelAbsent
                           ? stellar::State::captured
                           : stellar::State::unavailable;
    if (site.correction.has_value() != selected ||
        site.prediction.state != state ||
        (p.excursion && site.prediction.direction != p.sky) ||
        (selected && site.correction->state != stellar::State::unavailable))
      throw std::logic_error("wrong overlay");
  }
  auto bad = mask;
  bad.detector.width++;
  CHECK_THROWS_AS(JoinedSamples(plan, lookup, bad, answers),
                  std::invalid_argument);
  answers.pop_back();
  CHECK_THROWS_AS(JoinedSamples(plan, lookup, mask, answers),
                  std::invalid_argument);
}
void options() {
  auto document =
      YAML::LoadAllFromFile(unit_test_src_path() +
                            "/../InputFiles/RayTracing/ScreenFullSensor.yaml")
          .at(1);
  document.remove("ResourceInfo");
  Options::Parser<tmpl::list<screen_tiles::OptionTags::ScreenTiles>> parser{
      "Test"};
  Options::Context context{};
  context.top_level = false;
  parser.parse(Options::Option{document, context});
  auto config = parser.get<screen_tiles::OptionTags::ScreenTiles>();
  const auto& request = config.stellar_request.value();
  CHECK(request.detector.full);
  CHECK(request.hybrid);
  CHECK(config.width == 256);
  CHECK(config.height == 144);
  CHECK(config.layout().cells() == 260 * 148);
  CHECK(serialize_and_deserialize(config) == config);
  CHECK(config.placement(2, {}) == Ids{0});
  const auto starts = launch_counts();
  Controller state{};
  CHECK_FALSE(start(state, config, 2, 1, 1).has_value());
  CHECK_FALSE(state.published);
  CHECK_FALSE(state.stellar_run);
  CHECK(launch_counts().primary == starts.primary);
  CHECK(launch_counts().ordinary == starts.ordinary);
  CHECK_THROWS_AS(stars::plan(request), std::invalid_argument);
  CHECK_THROWS_AS(open_sky(request), std::invalid_argument);
  CHECK_THROWS_AS(start(state, config, 2, 2, 1), std::invalid_argument);
  config.width++;
  CHECK_THROWS_AS(config.placement(2, {}), std::invalid_argument);
  config.width--;
  config.stellar_request->validate = false;
  CHECK_THROWS_AS(start(state, config, 2, 1, 1), std::runtime_error);
  auto root = document["ScreenTiles"];
  for (auto task : {"Run", "Render"}) {
    auto bad = YAML::Clone(root);
    bad["Task"] = task;
    CHECK_THROWS_AS(stars::parse(bad), std::invalid_argument);
  }
  for (auto field : {"ContextPixels", "NativeWindow", "ManifestSHA256",
                     "PayloadSHA256", "DescriptorSHA256", "Orientation",
                     "Reconstruction", "Storage", "PSF"}) {
    auto bad = YAML::Clone(root);
    bad["Rendering"]["Backgrounds"][0]["StarCatalog"][field] = "bad";
    CHECK_THROWS_AS(stars::parse(bad), std::exception);
  }
  for (auto field : {"PSF", "Storage", "Orientation", "Reconstruction",
                     "DescriptorSHA256"}) {
    auto bad = YAML::Clone(root);
    bad["Rendering"]["Backgrounds"][0]["StarCatalog"].remove(field);
    if (std::string_view(field) == "Storage")
      CHECK_THROWS_AS(stars::parse(bad), YAML::InvalidNode);
    else
      CHECK_THROWS_AS(stars::parse(bad), std::invalid_argument);
  }
  auto wrong = YAML::Clone(root);
  wrong["Rendering"]["Backgrounds"][0]["StarCatalog"]["DescriptorSHA256"] =
      std::string(64, '0');
  CHECK_THROWS_AS(stars::parse(wrong), std::invalid_argument);
  wrong = YAML::Clone(root);
  wrong["Camera"]["Origin"] = YAML::Load("[0,0]");
  CHECK_THROWS_AS(stars::parse(wrong), std::invalid_argument);
  auto crop = YAML::Clone(root);
  auto block = crop["Rendering"]["Backgrounds"][0]["StarCatalog"];
  block["ContextPixels"] = 8;
  block["NativeWindow"] = YAML::Load("[3734, 2054, 3766, 2086]");
  CHECK_THROWS_AS(stars::parse(crop), std::invalid_argument);
  for (auto shape : {"[0,1]", "[-1,2]", "[256]", "[256,144,3]",
                     "[18446744073709551615,2]", "[8192,8192]"}) {
    auto bad = YAML::Clone(root);
    bad["Camera"]["Resolution"] = YAML::Load(shape);
    CHECK_THROWS_AS(stars::parse(bad), std::exception);
  }
  CHECK_THROWS_AS(SamplePlan({256, 144, false}, 32), std::invalid_argument);
  CHECK_THROWS_AS(SamplePlan({256, 144, true}, 0), std::invalid_argument);
  CHECK_THROWS_AS(SamplePlan({256, 144, true}, 33), std::invalid_argument);
  CHECK_THROWS_AS(SamplePlan({SIZE_MAX, SIZE_MAX, true}, 32),
                  std::invalid_argument);
  CHECK(SamplePlan({8188, 8188, true}, 32).counts().centers == 67108864);
  CHECK_THROWS_AS(SamplePlan({8189, 8188, true}, 32), std::invalid_argument);
}

void seam() {
  SamplePlan plan({33, 17, true}, 16);
  const auto& l = plan.layout();
  const auto n = plan.counts();
  std::vector<unsigned char> visits(n.sites, 0);
  for (size_t round = 0; round < 2; ++round) {
    const size_t workers = round + 2;
    for (size_t pe = 0; pe < workers; ++pe)
      for (size_t i = 0; i < n.tiles; ++i) {
        if (i % workers != pe)
          continue;
        const auto owner = round ? n.tiles - i - 1 : i;
        const auto owned = l.owned(owner);
        plan.owned(owner, [&](Address a, size_t q) {
          if (8 * owned.at(a.local) + a.slot != q || a.owner != owner ||
              visits.at(q)++ != round)
            throw std::logic_error("ownership alias");
        });
      }
    CHECK(std::count(visits.begin(), visits.end(), round + 1) == int(n.sites));
  }
  size_t missing = 0;
  std::set<size_t> borrowed;
  for (size_t repeat = 0; repeat < 2; ++repeat)
    plan.visit({12, -3, 20, 1}, [&](int, int, auto p) {
      if (!p)
        ++missing;
      else if (l.owner(*p) != 0)
        borrowed.insert(*p);
    });
  const std::vector<std::array<int, 2>> requests{
      {16, 0}, {-3, 0}, {16, 0}, {32, 16}};
  std::vector<std::optional<size_t>> found;
  plan.neighbors(requests, [&](int, int, auto p) { found.push_back(p); });
  CHECK(found == std::vector<std::optional<size_t>>{std::nullopt, 16, 560});
  CHECK_THROWS_AS(
      plan.neighbors(std::vector<std::array<int, 2>>(513), [](auto...) {}),
      std::invalid_argument);
  CHECK(missing == 16);
  CHECK(borrowed.size() == 12);
  CHECK_THROWS_AS(plan.visit({3, 0, 2, 4}, [](auto...) {}),
                  std::invalid_argument);
  CHECK_THROWS_AS(plan.direction(-3, 0), std::invalid_argument);
  d::Center center{};
  auto beam = plan.direction(.5, .5);
  center.launch = center.result.sky = beam.direction;
  center.axes = center.columns = beam.tangents;
  center.reason = ray_tracing::DerivativeReason::Valid;
  center.result.assessment = A::Crossing;
  auto get = [&](size_t) -> const d::Center& { return center; };
  CHECK_THROWS_AS(select(plan,
                         [&](size_t p) -> const d::Center& {
                           if (p == 16)
                             throw std::out_of_range("hole");
                           return center;
                         }),
                  std::out_of_range);
  const auto mask = select(plan, get);
  auto keys = mask.keys;
  std::vector<Ordinary> replies;
  for (auto q : keys)
    replies.push_back(
        {q,
         {0, 1, 0},
         d::Status::Completed,
         {A::ModelAbsent, ray_tracing::PhotonStop::EnergyLimit, {}}});
  auto valid = replies;
  valid.front().value = {
      A::Crossing, ray_tracing::PhotonStop::Source, {1, 0, 0}};
  const JoinedSamples joined(plan, get, mask, valid);
  const auto q = keys.front();
  const stellar::Reply retained{q, prediction(plan, q, center)};
  CHECK(joined.site(q, &retained).correction->direction ==
        valid.front().value.sky);
  CHECK(joined.site(q).prediction.direction == retained.answer.direction);
  CHECK(joined.site(keys.back()).correction->state == stellar::State::captured);
  CHECK(joined.replacement(keys.back())->value.stop ==
        ray_tracing::PhotonStop::EnergyLimit);
  CHECK(primary(joined.center(0)).columns == beam.tangents);
  CHECK_THROWS_AS(joined.site(keys.back(), &retained), std::invalid_argument);
  replies[0].status = d::Status::Failed;
  CHECK_THROWS_AS(JoinedSamples(plan, get, mask, replies),
                  std::invalid_argument);
  replies[0] = replies[1];
  CHECK_THROWS_AS(JoinedSamples(plan, get, mask, replies),
                  std::invalid_argument);
  CHECK(l.owner(15) != l.owner(16));
  CHECK(priority({}, 8 * 15) < priority({}, 8 * 16));
}
}  // namespace
// [[TimeOut, 120]]
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.StellarPlan",
                  "[Unit][Parallel]") {
  options();
  seam();
  geometry({256, 144, true}, 32, 40);
  geometry({1024, 576, true}, 32, 576);
  geometry({3840, 2160, true}, 32, 8160);
  geometry({33, 65, true}, 32, 6);
  selection({256, 144, true}, 32);
  selection({33, 17, true}, 7);
  selection({33, 17, true}, 11);
  selection({}, 32);
}
