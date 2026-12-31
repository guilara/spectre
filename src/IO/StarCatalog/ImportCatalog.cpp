// Distributed under the MIT License.
// See LICENSE.txt for details.
#include <exception>
#include <iostream>
#include <string>

#include "IO/StarCatalog/Catalog.hpp"

// Private binary pipe for the offline importer. Never open a published base.
int main(int argc, char** argv) try {
  if (argc != 6) {
    return 2;
  }
  const auto result = star_catalog::import_catalog(
      argv[1], std::cin, std::stoull(argv[2]), std::stoull(argv[3]),
      std::stoull(argv[4]), argv[5]);
  std::cout << result.manifest_sha256 << " " << result.peak_run_bytes << " "
            << result.peak_merge_inputs << " " << result.sorting_seconds << ' '
            << result.merge_seconds << ' ' << result.verification_seconds
            << '\n';
  return 0;
} catch (const std::exception& e) {
  std::cerr << e.what() << '\n';
  return 1;
}
