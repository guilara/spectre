// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <bit>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "IO/StarCatalog/KdTree.hpp"
#include "IO/StarCatalog/Lookup.hpp"

namespace {
using namespace star_catalog;
using Clock = std::chrono::steady_clock;
auto elapsed(Clock::time_point start) {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() -
                                                              start)
      .count();
}
void check_rim() {
  for (double radius :
       {std::nextafter(12., 0.), 12., std::nextafter(12., 13.)}) {
    ConeIndex stars({Observation{1, {0., 12.}}, Observation{2, {12., 0.}},
                     Observation{3, {348., 0.}}});
    auto found = stars.lookup({{0., 0.}, radius});
    if (not found.unresolved.empty() or
        found.inside.size() != (radius < 12. ? 0 : 3)) {
      throw std::runtime_error("closed rim");
    }
  }
}
void print_star(const Star& s) {
  const auto& f = s.fit.value();
  std::cout << "S " << s.original_row << " " << s.observation.source_id << " "
            << int(s.membership) << " " << int(s.g_state) << " "
            << s.unity_available() << " "
            << s.unity_available(ColorMode::Preview) << " "
            << std::bit_cast<uint32_t>(f.log_amplitude) << " " << f.shape << " "
            << int(f.status) << " " << int(f.flags) << " " << f.residual << " "
            << f.excess << " " << f.id_check << "\n";
}
}  // namespace
int main(int argc, char** argv) try {
  using namespace star_catalog;
  const std::string op = argc > 1 ? argv[1] : "--help";
  if (op == "--help" and argc <= 2) {
    std::cout << "StarSpatial build BASE PIN INDEX\nStarSpatial verify BASE "
                 "PIN INDEX SHA [QUERIES]\nStarSpatial query BASE PIN INDEX "
                 "SHA D1 PIN QUERIES (use - - for scan)\nQueries: label RA_deg "
                 "Dec_deg radius_deg visits\n";
    return 0;
  }
  if (op == "test" and argc == 2) {
    check_rim();
    return 0;
  }
  auto start = Clock::now();
  if (argc == 5 and op == "build") {
    std::cout << KdTree::build(argv[4], catalog_source(argv[2], argv[3]))
              << "\n";
    return std::cout.flush() ? 0 : 1;
  }
  std::optional<KdTree> tree;
  std::optional<Lookup> lookup;
  if ((argc == 6 || argc == 7) and op == "verify") {
    tree.emplace(argv[4], catalog_source(argv[2], argv[3]), argv[5]);
    std::cout << "V " << elapsed(start) << "\n";
    if (argc == 6) {
      return std::cout.flush() ? 0 : 1;
    }
  } else if (argc == 9 and op == "query") {
    std::optional<PinnedDirectory> index;
    if ((std::string(argv[4]) == "-") != (std::string(argv[5]) == "-")) {
      throw std::invalid_argument("Use - - together for a scan");
    }
    if (std::string(argv[4]) != "-") {
      index.emplace(PinnedDirectory{argv[4], argv[5]});
    }
    lookup.emplace(PinnedDirectory{argv[2], argv[3]}, index,
                   FitProduct{{argv[6], argv[7]}, FitModel::D1});
    const auto storage = lookup->storage();
    std::cout << "O " << elapsed(start) << " " << int(storage.access) << " "
              << storage.mappings << " " << storage.mapped_bytes << "\n";
  } else {
    std::cerr << "Invalid arguments. See StarSpatial --help\n";
    return 2;
  }
  std::ifstream input(argv[argc - 1]);
  if (not input) {
    throw std::runtime_error("Cannot open query file");
  }
  std::string line;
  while (std::getline(input, line)) {
    std::istringstream fields(line);
    std::string name;
    if (not(fields >> name)) {
      continue;
    }
    Cone c{};
    int repeats = 0;
    std::string extra;
    if (not(fields >> c.center.ra >> c.center.dec >> c.radius >> repeats) or
        repeats < 1 or repeats > 1000 or (fields >> extra)) {
      throw std::invalid_argument("Malformed query " + name);
    }
    validate(c);
    if (tree) {
      std::cout << "C " << name;
      tree->candidates(c, [](size_t row) {
        std::cout << " " << row;
        return true;
      });
      std::cout << "\nK " << name;
      // Returning false would cancel the remaining traversal.
      std::vector<size_t> unresolved;
      tree->visit(c, [&unresolved](Match m, Membership membership) {
        if (membership == Membership::Inside) {
          std::cout << " " << m.original_row;
        } else {
          unresolved.push_back(m.original_row);
        }
        return true;
      });
      std::cout << "\n";
      if (not unresolved.empty()) {
        std::cout << "U " << name;
        for (const auto row : unresolved) {
          std::cout << " " << row;
        }
        std::cout << "\n";
      }
      continue;
    }
    std::vector<Star> hits;
    for (int i = 0; i < repeats; ++i) {
      hits.clear();
      start = Clock::now();
      const auto stats = lookup->visit(c, [&](const Star& s) {
        hits.push_back(s);
        return true;
      });
      const auto ns = elapsed(start);
      std::cout << "Q " << name << " " << i << " " << ns << " " << stats.inside
                << " " << stats.unresolved << " " << stats.product_reads << " "
                << stats.product_bytes << " " << int(stats.coverage) << "\n";
      if (i == 0) {
        for (const auto& s : hits) {
          print_star(s);
        }
      }
    }
  }
  return input.eof() and not input.bad() and std::cout.flush() ? 0 : 1;
} catch (const std::exception& error) {
  std::cerr << error.what() << "\n";
  return 1;
}
