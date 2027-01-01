// Distributed under the MIT License.
// See LICENSE.txt for details.
#include <iostream>
#include <set>
#include <yaml-cpp/yaml.h>
#include "IO/StarCatalog/Resident.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarFrame.hpp"

using namespace screen_tiles;
int main(int argc, char** argv) try {
  if (argc != 3)
    throw std::invalid_argument("TestStellarCatalog --check|--open DECK");
  auto root = YAML::LoadAllFromFile(argv[2]).at(1)["ScreenTiles"];
  auto r = stars::parse(root);
  if (r.inventory.empty()) {
    if (std::string_view(argv[1]) != "--check")
      throw std::invalid_argument("Use TestStellarReplay for synthetic skies");
    std::cout << r.tree_format << " " << r.catalog_storage << " " << r.storage
              << "\n";
    return 0;
  }
  auto bytes = star_catalog::Resident::inspect(r.file, r.inventory);
  std::cout << r.file << " managed " << bytes << "\n";
  auto rejects = [](auto f) {
    try {
      f();
    } catch (const std::exception&) {
      return;
    }
    throw std::runtime_error("Invalid Gaia request accepted");
  };
  rejects(
      [&] { star_catalog::Resident::open(r.file, r.inventory, bytes - 1); });
  for (auto key : {"File", "Storage", "TreeFormat", "InventorySHA256"}) {
    auto bad = YAML::Clone(root);
    auto entry = bad["Rendering"]["Backgrounds"][0]["StarCatalog"];
    entry[key] = "bad";
    rejects([&] { stars::parse(bad); });
    entry.remove(key);
    rejects([&] { stars::parse(bad); });
  }
  root["Task"] = "Render";
  rejects([&] { stars::parse(root); });
  if (std::string_view(argv[1]) == "--check")
    return 0;
  if (std::string_view(argv[1]) != "--open")
    throw std::invalid_argument("Unknown operation");
  auto view = star_catalog::Resident::open(r.file, r.inventory, bytes);
  std::set<int64_t> ids;
  size_t hits[2]{}, unresolved = 0;
  star_catalog::Cone cone{{81.28, -57.78}, .15};
  view.visit(cone, 4096, [&](size_t i, const star_catalog::Star& s) {
    if (!ids.insert(s.observation.source_id).second)
      throw std::runtime_error("Duplicate ID");
    ++hits[i];
    unresolved += s.membership == star_catalog::Membership::Unresolved;
    return true;
  });
  std::cout << "Original " << hits[0] << " Exterior " << hits[1]
            << " unresolved " << unresolved << "\n";
  return hits[0] != 200 ||
         hits[1] != (std::filesystem::path(r.file).filename() == "AllSky.yaml"
                         ? 8
                         : 0) ||
         unresolved != 0;
} catch (const std::exception& e) {
  std::cerr << e.what() << "\n";
  return 1;
}
