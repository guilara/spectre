// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarFrame.hpp"
#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"

#include <algorithm>
#include <bit>
#include <filesystem>
#include <source_location>
#include <stdexcept>
#include <unistd.h>
#include <yaml-cpp/yaml.h>

namespace {
void check(bool ok,
           std::source_location line = std::source_location::current()) {
  if (!ok)
    throw std::runtime_error("Stellar frame regression at " +
                             std::to_string(line.line()));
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
struct ModeArchive {
  std::vector<bool> flags;
  void operator|(bool& flag) { flags.push_back(flag); }
  template <class T>
  void operator|(T&) {}
};
}  // namespace
int main(int argc, char** argv) {
  using namespace screen_tiles;
  check(argc == 2);
  const auto deck = YAML::LoadAllFromFile(argv[1]).at(1)["ScreenTiles"];
  auto request = stars::parse(deck);
  check(request.storage == "Retain" && !request.validate);
  auto experiment = YAML::Clone(deck);
  auto sky = experiment["Rendering"]["Backgrounds"][0]["StarCatalog"];
  for (auto name :
       {"ProjectedTriangles", "triangulated", "EllipticalBeam", "HybridBeam"}) {
    sky["Reconstruction"] = name;
    rejects([&] { stars::parse(experiment); });
  }
  sky["PSF"] = YAML::Load(
      "{GaussianSigma: 0.6, Radius: 2, Boundary: Closed, Normalization: "
      "UnitPhaseMean}");
  check(stars::parse(experiment).hybrid);
  sky["Reconstruction"] = "EllipticalBeam";
  auto ellipse_request = stars::parse(experiment);
  check(ellipse_request.elliptical && !ellipse_request.hybrid &&
        stars::plan(ellipse_request).image.stellar->reconstruction ==
            "EllipticalBeam");
  ModeArchive archive;
  ellipse_request.pup(archive);
  check(archive.flags == std::vector<bool>{false, false, true, false});
  sky["PSF"].remove("Normalization");
  rejects([&] { stars::parse(experiment); });
  for (auto key : {"TreeFormat", "Storage", "Reconstruction", "PSF"}) {
    auto bad = YAML::Clone(deck);
    bad["Rendering"]["Backgrounds"][0]["StarCatalog"].remove(key);
    rejects([&] { stars::parse(bad); });
  }
  for (auto value : {"Buffered", "resident", "Unknown"}) {
    auto bad = YAML::Clone(deck);
    bad["Rendering"]["Backgrounds"][0]["StarCatalog"]["Storage"] = value;
    rejects([&] { stars::parse(bad); });
  }
  auto wrong = YAML::Clone(deck);
  wrong["Rendering"]["Backgrounds"][0]["StarCatalog"]["TreeFormat"] =
      "PersistentKDTree";
  rejects([&] { stars::parse(wrong); });
  auto indexed = wrong["Rendering"]["Backgrounds"][0]["StarCatalog"];
  indexed["File"] = "/example/SyntheticSky.yaml";
  indexed["DescriptorSHA256"] = std::string(64, 'a');
  check(stars::parse(wrong).descriptor.size() == 64);
  auto low = YAML::Clone(deck);
  low["Parallelization"]["RendererMemoryLimitMiB"] = 512;
  rejects([&] { stars::parse(low); });
  auto changed = YAML::Clone(deck);
  changed["Rendering"]["PredictedLightStorage"] = "Regenerate";
  check(stars::parse(changed).storage == "Regenerate");
  for (const auto* field :
       {"File", "ManifestSHA256", "Preset", "FrequencyRatio", "ContextPixels",
        "NativeWindow", "PSF"}) {
    auto bad = YAML::Clone(deck);
    bad["Rendering"]["Backgrounds"][0]["StarCatalog"][field] = "invalid";
    rejects([&] { stars::parse(bad); });
  }
  changed["Camera"]["Resolution"][0] = 32;
  rejects([&] { stars::parse(changed); });
  auto bytes = stars::memory_required(2);
  stars::admit(bytes, 2, 1);
  rejects([=] { stars::admit(bytes - 1, 2, 1); });
  rejects([] { stars::admit(512UL << 20, 2, 1); });
  rejects([] { stars::memory_bytes(size_t(-1)); });
  rejects([=] { stars::admit(bytes, 3, 1); });
  rejects([=] { stars::admit(bytes, 2, 2); });
  ray_tracing::screen::C8 grid{3840, 2160, false, 1};
  auto w = stellar::make_window([&](auto q) { return grid.position(q); });
  check(w.eligible.size() == 9753 && w.eligible.front() == 63067306 &&
        w.sites.size() == 15488 && w.cells.size() > 30000);
  // A native tile corner. All owners must see the same incident triangles.
  for (auto& s : w.sites)
    s.prediction = {stellar::State::valid,
                    {(s.x - 3744.) / 3000., (s.y - 2080.) / 3000., 1}};
  stellar::Settings settings{3840, 2160, 3325., stellar::crop, stellar::stamps};
  auto query = [](const auto&, double, const stellar::Sink& sink) {
    sink({1ULL << 63, {0, 0, 1}, {1, 2, 3}});
    return true;
  };
  auto whole = stellar::render(settings, w.sites, w.cells, query);
  check(whole.images == 1);
  for (int left : {3734, 3744})
    for (int top : {2054, 2080}) {
      const int right = left == 3734 ? 3744 : 3766,
                bottom = top == 2054 ? 2080 : 2086;
      settings.tile = {left, top, right, bottom};
      auto part = stellar::render(settings, w.sites, w.cells, query);
      double light_sum = 0;
      for (int y = top; y < bottom; ++y)
        for (int x = left; x < right; ++x) {
          size_t i = (y - 2054) * 32 + x - 3734,
                 j = (y - top) * (right - left) + x - left;
          check(whole.mask[i] == part.mask[j] &&
                !(whole.mask[i] & stellar::halo));
          for (size_t k = 0; k < 3; ++k)
            check(std::bit_cast<uint64_t>(whole.pixels[i][k]) ==
                  std::bit_cast<uint64_t>(part.pixels[j][k]));
          light_sum += part.pixels[j][1];
        }
      check(light_sum > 0);
    }
  std::vector<stellar::Reply> predictions, direct;
  std::vector<stellar::Id> mask(w.eligible.begin(), w.eligible.begin() + 975);
  for (auto p : w.sites)
    predictions.push_back({p.id, {stellar::State::valid, {1, 0, 0}}});
  for (auto key : mask)
    direct.push_back({key, {stellar::State::captured, {}}});
  stellar::install_answers(w, predictions, mask, direct);
  const auto captured = [](auto& p) {
    return p.correction && p.correction->state == stellar::State::captured;
  };
  check(std::count_if(w.sites.begin(), w.sites.end(), captured) == 975);
  std::swap(direct[1], direct[2]);
  rejects([&] { stellar::install_answers(w, predictions, mask, direct); });
  std::swap(direct[1], direct[2]);
  direct[0].answer = {};
  stellar::install_answers(w, predictions, mask, direct);
  check(std::count_if(w.sites.begin(), w.sites.end(), captured) == 974);
  auto root = std::filesystem::temp_directory_path() /
              ("stellar-test-" + std::to_string(getpid()));
  check(std::filesystem::create_directory(root));
  request.directory = root.string();
  request.attempt = 7;
  stellar::Result light;
  light.pixels.resize(1024);
  light.mask.resize(1024);
  light.pixels[31] = {1., 2., 3.};
  light.mask[31] = stellar::capture;
  light.mask[0] = stellar::query_failure;
  rejects([&] { stars::publish(request, light, 0, 0, w.sites); });
  light.mask[0] = 0;
  light.images = 1;
  stars::publish(request, light, 0, 1, w.sites);
  auto path = image::manifest_path(root, stars::plan(request).image);
  int count = 0;
  auto read = image::read(path, [&](auto, auto, const image::Tile& t) {
    check(t.support[31] == stellar::capture && t.integrated_xyz[95] == 3. &&
          t.integrated_xyz[0] == 0 && t.means.empty() && t.unknown.empty());
    ++count;
  });
  check(read.image.stellar->tree_format == "InMemoryKDTree" &&
        read.image.stellar->catalog_storage == "Resident");
  check(count == 1 && read.attempt == 7 && read.image.stellar->spill == 1);
  rejects([&] { stars::publish(request, light, 0, 1, w.sites); });
  std::filesystem::remove_all(root);
}
