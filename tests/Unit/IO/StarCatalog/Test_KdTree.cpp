// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/KdTree.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <future>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "IO/StarCatalog/Catalog.hpp"

namespace {
using namespace star_catalog;
namespace fs = std::filesystem;
using Hit = std::tuple<int64_t, size_t, Membership>;

void check(bool ok) {
  if (not ok) {
    throw std::runtime_error("KD regression");
  }
}

template <class F>
void rejects(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return;
  }
  check(false);
}

KdSource source(std::vector<KdRow> rows) {
  return {rows.size(),
          {{0, 0}, 10},
          std::string(64, 'a'),
          [rows = std::move(rows)](size_t i) { return rows.at(i); }};
}

std::vector<Hit> hits(const KdTree& kd, Cone cone) {
  std::vector<Hit> result;
  auto stats = kd.visit(cone, [&](Match m, Membership flag) {
    result.emplace_back(m.source_id, m.original_row, flag);
    return true;
  });
  check(not stats.cancelled and stats.candidates >= result.size());
  return result;
}

void exhaustive(const KdTree& kd, const KdSource& data, Cone cone) {
  auto actual = hits(kd, cone);
  check(hits(kd, cone) == actual);
  std::sort(actual.begin(), actual.end());
  std::vector<Hit> expected;
  for (size_t i = 0; i < data.count; ++i) {
    auto r = data.at(i);
    const auto m = classify(r.position, cone).membership;
    if (m != Membership::Outside) {
      expected.emplace_back(r.source_id, i, m);
    }
  }
  std::sort(expected.begin(), expected.end());
  check(actual == expected);
}

void fixtures(const fs::path& root) {
  const double tiny = std::numeric_limits<double>::denorm_min();
  const Cone all{{0, 0}, 180};
  std::vector<KdRow> rows{{5, {90, 30}}, {3, {359, 0}},  {4, {1, 0}},
                          {8, {1, 0}},   {7, {180, 0}},  {6, {tiny, 0}},
                          {0, {0, 90}},  {1, {23, -90}}, {2, {0, 0}}};
  for (int i = 0; i < 999; ++i) {
    rows.push_back({9007199254740993LL + i,
                    {i % 2 == 0 ? 1. : std::nextafter(1., 2.), 0}});
  }
  auto data = source(rows);
  const auto path = root / "cluster";
  auto pin = KdTree::build(path, data);
  check(KdTree::build(root / "repeat", data) == pin);
  const KdTree kd(path, data, pin);
  const Cone local{{1, 0}, 0.0001};
  size_t count = 0;
  const auto work = kd.visit(local, [&](Match m, Membership flag) {
    check(flag == Membership::Inside and
          m.source_id == rows.at(m.original_row).source_id);
    ++count;
    return true;
  });
  check(count == 1001 and work.fallbacks == 0 and not work.cancelled);
  check(kd.visit(local, [](Match, Membership) { return false; }).cancelled);
  exhaustive(kd, data, local);
  const auto tiny_data = source({{1, {1.e-44, 1.e-44}}, {2, {-0., -0.}}});
  const auto tiny_path = root / "tiny";
  const auto tiny_pin = KdTree::build(tiny_path, tiny_data);
  const KdTree tiny_tree(tiny_path, tiny_data, tiny_pin);
  const auto fuzzy =
      tiny_tree.visit({{0, 0}, 1.e-44}, [](Match m, Membership flag) {
        check(flag ==
              (m.source_id == 1 ? Membership::Unresolved : Membership::Inside));
        return true;
      });
  check(fuzzy.candidates == 2 and fuzzy.fallbacks == 2);
  for (auto c : std::vector<Cone>{all,
                                  {{0, 0}, 90},
                                  {{0, 0}, 0},
                                  {{0, 0}, tiny},
                                  {{0, 0}, 1},
                                  {{0, 0}, std::nextafter(1., 0.)},
                                  {{0, 0}, std::nextafter(1., 2.)},
                                  {{90, 90}, 0},
                                  {{3, -90}, 0},
                                  {{0, 0}, std::nextafter(180., 0.)},
                                  {{42, 30}, 0}}) {
    exhaustive(kd, data, c);
  }
  auto rim = hits(kd, {{0, 0}, 90});
  check(std::count(rim.begin(), rim.end(), Hit{5, 0, Membership::Unresolved}) ==
        1);
  size_t calls = 0;
  auto stopped = kd.visit(all, [&](Match, Membership) { return ++calls != 3; });
  check(calls == 3 and stopped.cancelled and
        stopped.coverage == Coverage::PartialOrOutside);
  rejects([&] {
    kd.visit(all, [](Match, Membership) -> bool {
      throw std::runtime_error("stop");
    });
  });
  rejects([&] { hits(kd, {{360, 0}, 1}); });
  check(hits(kd, all).size() == rows.size());
  rejects([&] { KdTree::build(path, data); });
  auto invalid = data;
  invalid.at = {};
  rejects([&] { KdTree::build(root / "missing", invalid); });
  invalid = data;
  invalid.base_sha256[0] = 'z';
  rejects([&] { KdTree::build(root / "bad-pin", invalid); });
  invalid = data;
  invalid.footprint.radius = 11;
  rejects([&] { KdTree wrong(path, invalid, pin); });
  invalid = data;
  invalid.at = [&rows](size_t i) {
    auto row = rows.at(i);
    if (i == 0) {
      row.position.dec += 1.e-8;
    }
    return row;
  };
  rejects([&] { KdTree wrong(path, invalid, pin); });
  check(kd.candidates(all, [](size_t) { return false; }).candidates == 1);
  const auto x = detail::project_direction({0, 0});
  const auto pole = detail::project_direction({45, 90});
  check(x[0] == 1 and std::abs(x[1]) < 1.e-11 and std::abs(x[2]) < 1.e-11);
  check(pole[2] == 1 and std::abs(pole[0]) < 1.e-11);
  check(detail::cover_chord(0) > 0 and detail::cover_chord(180) > 2);
  std::reverse(rows.begin(), rows.end());
  rejects([&] { KdTree wrong(path, source(rows), pin); });
  auto other = data;
  other.base_sha256 = std::string(64, 'b');
  rejects([&] { KdTree wrong(path, other, pin); });
  other.count = std::numeric_limits<size_t>::max();
  rejects([&] { KdTree::build(root / "oversize", other); });
  for (auto bad :
       std::vector<KdRow>{{-1, {0, 0}},
                          {3, {0, 0}},
                          {2, {0, 91}},
                          {1, {std::numeric_limits<double>::quiet_NaN(), 0}}}) {
    rejects(
        [&] { KdTree::build(root / "invalid", source({bad, {3, {0, 0}}})); });
  }
  for (size_t count : {0u, 1u, 64u}) {
    std::vector<KdRow> equal;
    for (size_t i = 0; i < count; ++i) {
      equal.push_back({static_cast<int64_t>(i), {0, 0}});
    }
    auto same = source(equal);
    auto dir = root / std::to_string(count);
    auto key = KdTree::build(dir, same);
    KdTree tree(dir, same, key);
    exhaustive(tree, same, {{0, 0}, 0});
    check(hits(tree, {{10, 10}, 0}).empty());
  }
}

void compare(const fs::path& base, const std::string& pin, const fs::path& dir,
             const std::string& key) {
  const auto data = catalog_source(base, pin);
  rejects([&] { data.at(data.count); });
  const Catalog catalog(base, pin);
  const KdTree kd(dir, data, key), second(dir, data, key);
  Cone c{};
  std::vector<Cone> cones;
  while (std::scanf("%lf%lf%lf", &c.center.ra, &c.center.dec, &c.radius) == 3) {
    cones.push_back(c);
    auto actual = hits(kd, c);
    std::sort(actual.begin(), actual.end());
    size_t i = 0;
    auto stats = catalog.visit(c, [&](const Observation& r, Membership flag) {
      check(i < actual.size() and std::get<0>(actual[i]) == r.source_id and
            std::get<2>(actual[i]) == flag and
            data.at(std::get<1>(actual[i])).source_id == r.source_id);
      ++i;
    });
    check(i == actual.size() and kd.candidates(c, [](size_t) {
                                     return true;
                                   }).coverage == stats.coverage);
  }
  check(std::feof(stdin) and not cones.empty());
  auto run = [&](const KdTree& tree, bool reverse) {
    for (size_t i = 0; i < cones.size(); ++i) {
      auto cone = cones[reverse ? cones.size() - 1 - i : i];
      check(hits(tree, cone) == hits(kd, cone));
    }
  };
  auto task = std::async(std::launch::async, [&] { run(second, true); });
  run(kd, false);
  task.get();
}
}  // namespace

int main(int argc, char** argv) {
  try {
    check(argc >= 3);
    const fs::path dir = argv[2];
    if (std::string(argv[1]) == "fixtures") {
      fixtures(dir);
    } else if (std::string(argv[1]) == "equal") {
      check(argc == 4);
      std::vector<KdRow> equal;
      for (int i = 0; i < 64; ++i) {
        equal.push_back({i, {0, 0}});
      }
      KdTree tree(dir, source(equal), argv[3]);
      check(hits(tree, {{0, 0}, 0}).size() == 64);
    } else if (argc == 5) {
      std::puts(KdTree::build(dir, catalog_source(argv[3], argv[4])).c_str());
    } else {
      check(argc == 6);
      compare(argv[3], argv[4], dir, argv[5]);
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
  }
}
