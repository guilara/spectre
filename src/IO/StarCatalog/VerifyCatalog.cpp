// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <cstdio>
#include <exception>

#include "IO/StarCatalog/Catalog.hpp"

// Offline tools must authenticate all three files before streaming rows.
int main(int argc, char** argv) try {
  if (argc != 3) {
    return 2;
  }
  const star_catalog::Catalog catalog(argv[1], argv[2]);
  return 0;
} catch (const std::exception& error) {
  std::fprintf(stderr, "%s\n", error.what());
  return 1;
}
