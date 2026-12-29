// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Catalog.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace star_catalog;
using Clock = std::chrono::steady_clock;

void check(bool valid) {
  if (not valid) {
    throw std::runtime_error("Oracle mismatch");
  }
}

double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

std::vector<Stripe> plan(const char* path) {
  std::ifstream in(path);
  in.exceptions(std::ios::failbit | std::ios::badbit);
  size_t count = 0;
  in >> count;
  check(count <= 1024);
  std::vector<Stripe> stripes(count);
  for (auto& s : stripes) {
    in >> s.lower >> s.upper >> s.receipt >> s.cache >> s.sha256;
  }
  return stripes;
}

bool same(const Observation& a, const Observation& b) {
  return a.source_id == b.source_id and a.position.ra == b.position.ra and
         a.position.dec == b.position.dec and a.magnitude == b.magnitude and
         std::bit_cast<std::array<uint64_t, 3>>(a.flux) ==
             std::bit_cast<std::array<uint64_t, 3>>(b.flux) and
         a.g_origin == b.g_origin and a.colour_origin == b.colour_origin and
         a.nulls == b.nulls;
}

// Test only. Deliberately materialize the oracle in a separate process.
void compare(const Catalog& store, const char* path,
             const std::vector<Cone>& cones) {
  std::vector<Observation> all;
  std::vector<size_t> counts(store.shell_counts().size());
  Cone footprint{};
  for (const auto& s : plan(path)) {
    auto unit = read_observations(s.receipt, s.cache, s.sha256);
    footprint = unit.footprint;
    all.insert(all.end(), unit.rows.begin(), unit.rows.end());
    for (size_t i = 0; i < counts.size(); ++i) {
      counts[i] += unit.shell_counts.at(i);
    }
  }
  check(counts == store.shell_counts());
  std::sort(all.begin(), all.end(), [](const auto& a, const auto& b) {
    return a.source_id < b.source_id;
  });
  for (auto cone : cones) {
    size_t pos = 0;
    const auto skip = [&]() {
      while (pos < all.size() and
             classify(all[pos].position, cone).membership ==
                 Membership::Outside) {
        ++pos;
      }
    };
    const auto stats =
        store.visit(cone, [&](const Observation& row, Membership m) {
          skip();
          check(pos < all.size() and same(row, all[pos]) and
                classify(all[pos].position, cone).membership == m);
          ++pos;
        });
    skip();
    check(pos == all.size() and
          stats.coverage == ConeIndex({}, footprint).lookup(cone).coverage);
  }
}

void measure(const Catalog& store, const std::vector<Cone>& cones) {
  for (const auto cone : cones) {
    size_t hits = 0, unknown = 0;
    const auto start = Clock::now();
    const auto stats = store.visit(cone, [&](const Observation&, Membership m) {
      hits += m == Membership::Inside;
      unknown += m == Membership::Unresolved;
    });
    std::printf("%.9f %zu %zu %zu %zu %zu %d\n", elapsed(start), stats.blocks,
                stats.candidates, stats.fallbacks, hits, unknown,
                static_cast<int>(stats.coverage));
  }
}
}  // namespace

int main(int argc, char** argv) {
  try {
    check(argc >= 4);
    const auto start = Clock::now();
    if (std::string(argv[1]) == "build") {
      check(argc == 7);
      auto result = build_catalog(argv[2], plan(argv[3]), std::stoul(argv[4]),
                                  std::stoul(argv[5]), std::stoul(argv[6]));
      std::printf("%s %.9f %.9f %zu %zu\n", result.manifest_sha256.c_str(),
                  elapsed(start) - result.verification_seconds,
                  result.verification_seconds, result.peak_run_bytes,
                  result.peak_merge_inputs);
    } else {
      Catalog store(argv[2], argv[3]);
      std::printf("%.9f\n", elapsed(start));
      std::vector<Cone> cones;
      Cone c{};
      while (std::scanf("%lf%lf%lf", &c.center.ra, &c.center.dec, &c.radius) ==
             3) {
        cones.push_back(c);
      }
      check(std::feof(stdin));
      if (argc == 5) {
        compare(store, argv[4], cones);
      } else {
        measure(store, cones);
      }
    }
  } catch (const std::exception& error) {
    std::fprintf(stderr, "%s\n", error.what());
    return 1;
  }
}
