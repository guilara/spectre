// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/ReadObservations.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "IO/StarCatalog/ConeIndex.hpp"

namespace {
void check(const bool valid) {
  if (not valid) {
    throw std::runtime_error("Golden mismatch");
  }
}

void golden(const star_catalog::Observations& data, const std::string& mode) {
  const bool deep = mode == "deep";
  const bool special = mode == "special";
  const bool left = mode == "left";
  const bool right = mode == "right";
  const bool local = left or right;
  check((local ? data.revision.starts_with("esa-local-")
               : data.revision == "fixture-1") and
        data.footprint.radius == 2 and data.footprint.center.ra == 0 and
        data.footprint.center.dec == 0);
  check(data.shell_counts == (left    ? std::vector<size_t>{0, 1}
                              : right ? std::vector<size_t>{2, 0}
                              : deep  ? std::vector<size_t>{2, 1, 1, 0}
                                      : std::vector<size_t>{2, 1}));
  check(data.exclusive_limits == (deep ? std::vector<double>{18, 19, 20, 21}
                                       : std::vector<double>{18, 19}));
  const std::array<double, 4> ra{359, 2, 0, 0}, dec{0, 0, 1, 1};
  const std::array<float, 4> mag{17, 17.5, 18, 19};
  const std::array<std::array<double, 3>, 4> flux{
      {{0, -1, 2}, {3, 4, 5}, {-2, 0, 7}, {1, 1, 1}}};
  check(data.rows.size() == (left ? 1 : right ? 2 : deep ? 4 : 3));
  for (size_t j = 0; j < data.rows.size(); ++j) {
    const auto& r = data.rows[j];
    const size_t i = left ? 2 : j;
    check(r.source_id == 9007199254740993LL + static_cast<int64_t>(i) and
          r.position.ra == ra[i] and r.position.dec == dec[i] and
          r.magnitude == mag[i]);
    if (special and i == 0) {
      check(r.flux[0] == 0 and std::signbit(r.flux[0]) and
            std::isnan(r.flux[1]) and r.flux[2] == -0x1.123456789abcdp+3 and
            r.g_origin == 7 and r.colour_origin == 0 and r.nulls == 288);
    } else {
      check(r.flux == flux[i] and r.nulls == 0 and r.g_origin == 4 and
            r.colour_origin == 2);
    }
  }
  const star_catalog::ConeIndex index(data.rows, data.footprint);
  const auto all = index.lookup(data.footprint);
  check(all.inside.size() == data.rows.size() and all.unresolved.empty() and
        all.coverage == star_catalog::Coverage::Contained);
}
}  // namespace

int main(int argc, char** argv) {
  if (argc != 5) {
    return 2;
  }
  try {
    const auto rows =
        star_catalog::read_observations(argv[1], argv[2], argv[3]);
    golden(rows, argv[4]);
    std::printf("verified %zu rows, %zu shells\n", rows.rows.size(),
                rows.shell_counts.size());
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
  }
  return 0;
}
