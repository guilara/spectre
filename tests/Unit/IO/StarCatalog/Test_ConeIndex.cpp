// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/ConeIndex.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <vector>

namespace {
using namespace star_catalog;
void check(const bool ok) {
  if (not ok) {
    throw std::runtime_error("Index comparison failed");
  }
}
Observation row(const int64_t id, const Direction position) {
  Observation result{};
  result.source_id = id;
  result.position = position;
  return result;
}

void reject(const std::vector<Observation>& rows) {
  try {
    const ConeIndex index(rows);
  } catch (const std::logic_error&) {
    return;
  }
  check(false);
}
}  // namespace

int main() {
  reject({row(1, {0, 0}), row(1, {2, 1})});
  reject({row(-1, {0, 0})});
  reject({row(0, {360, 0})});
  reject(std::vector<Observation>(max_rows + 1));
  const Cone field{{0, 0}, 2};
  check(ConeIndex({}).lookup(field).coverage == Coverage::Unknown);
  const ConeIndex one({row(2, {0, 1})}, field);
  check(one.lookup(field).coverage == Coverage::Contained);
  check(one.lookup({{0, 0}, 2.1}).coverage == Coverage::PartialOrOutside);
  check(one.lookup({{1, 0}, 1}).coverage == Coverage::Unknown);
  check(one.lookup({{90, 0}, 1}).inside.empty());
  check(one.lookup({{90, 0}, 1}).coverage == Coverage::PartialOrOutside);
  check(ConeIndex({}, Cone{{0, 0}, 180}).lookup(field).coverage ==
        Coverage::Contained);
  const ConeIndex edges({row(4, {0, 2}), row(3, {179, 0}), row(2, {0, 0}),
                         row(1, {0, 70}), row(5, {90, 30})});
  const auto found = edges.lookup(field);
  // Strict upper pruning would lose ID 4. Candidate-only acceptance
  // would include ID 3. The separate lists must expose both mistakes.
  check(found.candidates.size() == 3 and found.inside.size() == 2 and
        found.inside.back().source_id == 4 and
        found.inside.front().source_id == 2);
  check(edges.lookup({{0, 0}, 90}).unresolved.size() == 1);
  std::mt19937_64 gen(73404);
  const auto unit = [&]() {
    return static_cast<double>(gen() >> 11) * 0x1p-53;
  };
  std::vector<Observation> rows;
  for (int i = 0; i < 512; ++i) {
    rows.push_back(
        row(9007199254740993LL + i,
            i < 256 ? Direction{360 * unit(), 180 * unit() - 90}
                    : Direction{42 + unit() * 1.e-7, 12 + unit() * 1.e-7}));
  }
  for (const auto p : {Direction{359, 0}, Direction{1, 0}, Direction{0, 1},
                       Direction{0, std::nextafter(1., 0.)},
                       Direction{0, std::nextafter(1., 2.)}, Direction{0, -90},
                       Direction{179, 90}, Direction{90, 30}, Direction{90, 30},
                       Direction{180, 0}, Direction{0, 0}}) {
    rows.push_back(row(static_cast<int64_t>(rows.size()), p));
  }
  std::vector<Cone> queries{field,
                            {{0, 0}, 1},
                            {{0, 0}, 0},
                            {{0, 0}, 90},
                            {{90, 30}, 0},
                            {{0, 0}, 180},
                            {{0, 0}, std::nextafter(180., 0.)},
                            {{180, 90}, 0},
                            {{359, -90}, 1},
                            {{42, 12}, 1.e-7},
                            {{42, 12}, 1.e-12}};
  for (int i = 0; i < 48; ++i) {
    queries.push_back({{360 * unit(), 180 * unit() - 90}, 90 * unit()});
  }
  size_t total = 0, candidates = 0, inside = 0, ambiguous = 0, fallbacks = 0;
  for (int pass = 0; pass < 2; ++pass) {
    std::shuffle(rows.begin(), rows.end(), gen);
    const ConeIndex index(rows, field);
    std::reverse(queries.begin(), queries.end());
    for (const auto q : queries) {
      const auto result = index.lookup(q);
      const auto repeat = index.lookup(q);
      check(result.inside == repeat.inside and
            result.unresolved == repeat.unresolved and
            result.candidates == repeat.candidates and
            result.coverage == repeat.coverage);
      std::vector<Match> hits, unknown;
      for (size_t i = 0; i < rows.size(); ++i) {
        const auto m = classify(rows[i].position, q).membership;
        if (m == Membership::Outside) {
          continue;
        }
        const Match entry{rows[i].source_id, i};
        check(std::find(result.candidates.begin(), result.candidates.end(),
                        entry) != result.candidates.end());
        (m == Membership::Inside ? hits : unknown).push_back(entry);
      }
      const auto order = [](Match a, Match b) {
        return a.source_id < b.source_id;
      };
      std::sort(hits.begin(), hits.end(), order);
      std::sort(unknown.begin(), unknown.end(), order);
      check(hits == result.inside and unknown == result.unresolved);
      check(std::is_sorted(result.candidates.begin(), result.candidates.end(),
                           order));
      check(std::adjacent_find(result.candidates.begin(),
                               result.candidates.end()) ==
            result.candidates.end());
      total += rows.size();
      candidates += result.candidates.size();
      inside += hits.size();
      ambiguous += unknown.size();
      fallbacks += result.fallbacks;
    }
  }
  check(candidates < total and ambiguous > 0);
  std::printf(
      "pairs %zu candidates %zu inside %zu unresolved %zu fallbacks %zu\n",
      total, candidates, inside, ambiguous, fallbacks);
}
