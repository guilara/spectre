// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "IO/StarCatalog/Catalog.hpp"
#include "IO/StarCatalog/Photometry.hpp"

// Private pipe protocol for the offline Python planner.
int main(int argc, char** argv) try {
  using namespace star_catalog;
  static_assert(sizeof(Fit) == 16 and sizeof(Photometry::Rates) == 24);
  if (argc != 5 or std::endian::native != std::endian::little) {
    throw std::invalid_argument(
        "Expected base, pin, shape count and skip on LE");
  }
  const size_t count = std::stoull(argv[3]);
  const size_t skip = std::stoull(argv[4]);
  if (count > 59024) {
    throw std::invalid_argument("Too many shapes");
  }
  std::vector<Photometry::Rates> grid(count);
  if (std::fread(grid.data(), 24, count, stdin) != count or
      std::fgetc(stdin) != EOF or std::ferror(stdin) != 0) {
    throw std::runtime_error("Invalid rate stream");
  }
  const Photometry model(std::move(grid));
  const Catalog base(argv[1], argv[2]);
  size_t ordinal = 0;
  base.visit({{0., 0.}, 180.}, [&](const Observation& row, Membership) {
    if (ordinal++ >= skip) {
      const auto fit = model.fit(row);
      if (std::fwrite(&row.source_id, 8, 1, stdout) != 1 or
          std::fwrite(&fit, 16, 1, stdout) != 1) {
        throw std::runtime_error("Failed to write fit");
      }
    }
  });
  if (ordinal < skip or std::fflush(stdout) != 0) {
    throw std::runtime_error("Invalid skip or write failure");
  }
  return 0;
} catch (const std::exception& error) {
  std::fprintf(stderr, "%s\n", error.what());
  return 1;
}
