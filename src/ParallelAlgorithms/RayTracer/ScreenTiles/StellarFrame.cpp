// Distributed under the MIT License.
// See LICENSE.txt for details.
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarFrame.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <set>
#include <stdexcept>
#include <yaml-cpp/yaml.h>
#include "IO/StarCatalog/Resident.hpp"
#include "SyntheticIndex.hpp"

namespace screen_tiles::stars {
namespace {
void check(bool ok, const char* message) {
  if (!ok)
    throw std::invalid_argument(message);
}
void fields(const YAML::Node& node, std::initializer_list<std::string> names) {
  std::set<std::string> allowed(names);
  check(node.IsMap(), "Expected Camera A options");
  for (const auto& kv : node)
    check(kv.first.IsScalar() && allowed.erase(kv.first.Scalar()) == 1,
          "Unexpected or duplicate Camera A option");
  check(allowed.empty(), "Missing Camera A option");
}
void fixed(const YAML::Node& node,
           std::initializer_list<std::pair<std::string, std::string>> pairs) {
  check(node.IsMap() && node.size() == pairs.size(),
        "Missing or extra Camera A settings");
  for (const auto& [key, value] : pairs) {
    check(node[key].IsScalar() && node[key].Scalar() == value,
          "Unsupported Camera A setting");
  }
}
}  // namespace
void check_environment() {
  for (auto key :
       {"SPECTRE_SCREEN_INSPECT", "SPECTRE_SCREEN_PRIOR",
        "SPECTRE_SCREEN_DEADLINE", "SPECTRE_SCREEN_CHECKPOINT",
        "SPECTRE_SCREEN_STOP_AFTER_CENTERS", "SPECTRE_SCREEN_RESTART_CENTERS",
        "SPECTRE_SCREEN_STOP_AFTER_RAYS", "SPECTRE_SCREEN_RESTART_RAYS",
        "SPECTRE_SCREEN_STENCIL"})
    check(std::getenv(key) == nullptr,
          "Stellar window does not support checkpoint, deadline or overrides");
}
size_t memory_bytes(size_t mib) {
  check(mib <= std::numeric_limits<size_t>::max() / (1UL << 20),
        "Stellar budget overflow");
  return mib * (1UL << 20);
}
size_t memory_required(size_t workers) {
  check(workers >= 1 && workers <= 2, "Expected one or two local workers");
  // Exclusive startup and frame phases. Frame reserves include both storage
  // modes.
  constexpr size_t persistent =
      stellar::Spatial::rows * sizeof(stellar::Source);
  constexpr size_t mesh = 96UL << 20, controller = 96UL << 20,
                   output = 128UL << 20, transport = 32UL << 20,
                   margin = 128UL << 20;
  // Two independent visitors and one controller reduction. Include merge
  // blocks, stdio buffers, sort stacks and all three raster planes + mask.
  constexpr size_t scratch = 100000 * sizeof(uint32_t);
  constexpr size_t merge = 1UL << 20;
  constexpr size_t raster =
      1024 * (3 * sizeof(stellar::Vector) + sizeof(unsigned));
  static_assert(256 * sizeof(stellar::Deposit) < merge / 2);
  static_assert(mesh + controller + output + transport + margin + 2 * scratch +
                    3 * merge + raster +
                    stellar::pair_limit * sizeof(stellar::Deposit) +
                    stellar::context_centers * sizeof(stellar::Primary) <=
                frame_budget);
  return std::max(stellar::Spatial::startup_budget, persistent + frame_budget);
}
void admit(size_t bytes, size_t workers, size_t nodes) {
  check(nodes == 1 && bytes >= memory_required(workers),
        "Insufficient stellar memory or unsupported node count");
}
stellar::Spatial::Handle open_sky(const Request& r) {
  check(!r.detector.full, "Full-sensor reconstruction unavailable");
  admit(r.budget, 2, 1);
  check(r.catalog_storage == "Resident", "Expected resident catalogue");
  if (r.tree_format == "PersistentKDTree")
    return stellar::SyntheticIndex::open(r.file, r.descriptor, r.manifest,
                                         r.payload, r.budget);
  check(r.tree_format == "InMemoryKDTree" && r.descriptor.empty(),
        "Wrong synthetic implementation");
  return stellar::Spatial::open(r.file, r.budget, r.manifest, r.payload);
}
Request parse(const YAML::Node& root) {
  check_environment();
  fields(root, {"Task", "Rendering", "Camera", "Integration", "Background",
                "Output", "Parallelization", "Refinement"});
  const auto task = root["Task"].as<std::string>();
  check(task == "Render" || task == "Validate", "Expected Render or Validate");
  const auto rendering = root["Rendering"];
  fields(rendering, {"PredictedLightStorage", "Backgrounds"});
  const auto list = rendering["Backgrounds"];
  check(list.IsSequence() && list.size() == 1,
        "StarCatalog requires a stellar-only still");
  fields(list[0], {"StarCatalog"});
  const auto sky = list[0]["StarCatalog"];
  const bool persistent = sky["TreeFormat"].Scalar() == "PersistentKDTree";
  check(persistent || sky["TreeFormat"].Scalar() == "InMemoryKDTree",
        "Unknown synthetic TreeFormat");
  check(sky["Storage"].Scalar() == "Resident",
        "StarCatalog.Storage must be Resident. Buffered is unsupported");
  const bool gaia = sky["InventorySHA256"].IsDefined();
  const bool full = !gaia && sky["NativeWindow"].IsScalar() &&
                    sky["NativeWindow"].Scalar() == "FullSensor";
  if (gaia) {
    fields(sky, {"File", "TreeFormat", "Storage", "InventorySHA256"});
    check(task == "Validate" && persistent,
          "Gaia D1 supports Validate with PersistentKDTree only. Gaia "
          "rendering is unavailable");
  } else {
    std::set<std::string> keys{"File",
                               "TreeFormat",
                               "Storage",
                               "Preset",
                               "Seed",
                               "ManifestSHA256",
                               "PayloadSHA256",
                               "Orientation",
                               "FrequencyRatio",
                               "Reconstruction",
                               "MaxEdgeRadians",
                               "IncompleteSupport",
                               "PSF",
                               "NativeWindow",
                               "ContextPixels"};
    if (persistent)
      keys.insert("DescriptorSHA256");
    for (auto it : sky)
      check(keys.erase(it.first.Scalar()) == 1,
            "Duplicate or unknown StarCatalog option");
    check(keys.empty(), "Missing StarCatalog option");
    check(sky["Preset"].Scalar() == "v2.1" &&
              sky["Seed"].as<unsigned>() == 728435921 &&
              stellar::supported(sky["ManifestSHA256"].Scalar(),
                                 sky["PayloadSHA256"].Scalar()) &&
              sky["Orientation"].Scalar() == "SyntheticInertialCameraA" &&
              sky["FrequencyRatio"].as<double>() == 1 &&

              sky["MaxEdgeRadians"].as<double>() == .045 &&
              sky["IncompleteSupport"].Scalar() == "Flag" &&
              (full || sky["NativeWindow"].as<std::vector<int>>() ==
                           std::vector<int>{3734, 2054, 3766, 2086}) &&
              sky["ContextPixels"].as<int>() == (full ? 2 : 8),
          "Unsupported stellar recipe, orientation or window");
    const auto mode = sky["Reconstruction"].Scalar();
    check(mode == "Triangulated" || mode == "HybridBeam" ||
              mode == "EllipticalBeam",
          "Expected Triangulated, HybridBeam or EllipticalBeam");
    if (mode != "Triangulated")
      fixed(sky["PSF"], {{"GaussianSigma", "0.6"},
                         {"Radius", "2"},
                         {"Boundary", "Closed"},
                         {"Normalization", "UnitPhaseMean"}});
    else
      fixed(sky["PSF"], {{"GaussianFwhm", "1.5"},
                         {"Radius", "4"},
                         {"Center", "Floor"},
                         {"Renormalize", "false"}});
  }
  fields(root["Background"], {"KerrSchild"});
  fixed(root["Background"]["KerrSchild"], {{"Mass", "1"}, {"SpinZ", "0"}});
  const auto camera = root["Camera"];
  fields(camera, {"Resolution", "Projection", "Observer"});
  fields(camera["Projection"], {"Perspective"});
  fixed(camera["Projection"]["Perspective"],
        {{"HorizontalDegrees", "60"}, {"Boundary", "Margin"}});
  const auto dimensions = camera["Resolution"].as<std::array<size_t, 2>>();
  const Detector detector{dimensions[0], dimensions[1], full};
  check(!full || task == "Validate",
        "Full-sensor reconstruction and publication unavailable. Use Task "
        "Validate");
  static constexpr size_t limit = (1UL << 21) - 2;
  check(detector.width > 0 && detector.height > 0 && detector.width <= limit &&
            detector.height <= limit &&
            (detector.width + 4) * (detector.height + 4) <= (1UL << 26) &&
            (full || (detector.width == 3840 && detector.height == 2160)),
        "Invalid Camera A detector extent");
  const auto o = camera["Observer"];
  fields(o, {"Frame", "Epoch", "Position", "FourVelocity", "Forward", "Top",
             "Right"});
  check(
      o["Frame"].as<size_t>() == 0 && o["Epoch"].as<double>() == 0 &&
          o["Position"].as<std::array<double, 3>>() ==
              std::array<double, 3>{30, 0, 0} &&
          o["FourVelocity"].as<std::array<double, 4>>() ==
              std::array<double, 4>{1.0350983390135313, 0, 0, 0} &&
          o["Forward"].as<std::array<double, 4>>() ==
              std::array<double, 4>{-0.06873217490352687, -0.9622504486493763,
                                    0.0890870806374748, 0} &&
          o["Top"].as<std::array<double, 4>>() ==
              std::array<double, 4>{0, 0, 0, 1} &&
          o["Right"].as<std::array<double, 4>>() ==
              std::array<double, 4>{0.0061475926130276455, 0.08606629658238704,
                                    0.9960238411119947, 0},
      "Expected native static Camera A");
  fields(root["Refinement"], {"SharedSamples"});
  const auto samples = root["Refinement"]["SharedSamples"];
  fields(samples, {"Fraction"});
  check(samples["Fraction"].as<std::vector<int>>() == std::vector<int>{1, 10},
        "Expected 10 percent C8");
  fixed(root["Integration"], {{"SourceRadius", "100"},
                              {"Lookback", "220"},
                              {"EnergyLimit", "5"},
                              {"EscapeRadius", "None"},
                              {"Numerics", "Standard"}});
  const auto output = root["Output"];
  fixed(output, {{"Directory", "images"},
                 {"Logging", "Quiet"},
                 {"Camera", "CameraA"},
                 {"Run", "experimental"},
                 {"Sequence", "still"}});
  const auto p = root["Parallelization"];
  fixed(p, {{"TileSide", "32"},
            {"WriterSlots", "1"},
            {"StencilPolicy", "Regenerate"},
            {"Placement", "Cyclic"},
            {"MaxRecordsPerMessage", "512"},
            {"MaxTrajectoriesPerAction", "16"},
            {"Seed", "113"},
            {"Generation", "1"},
            {"Attempt", "1"},
            {"PlanningWorkers", "Auto"},
            {"RendererMemoryLimitMiB",
             p["RendererMemoryLimitMiB"].as<std::string>()}});
  if (gaia) {
    Request g{};
    g.validate = true;
    g.file = sky["File"].as<std::string>();
    g.inventory = sky["InventorySHA256"].as<std::string>();
    g.tree_format = "PersistentKDTree";
    g.catalog_storage = "Resident";
    g.storage = rendering["PredictedLightStorage"].as<std::string>();
    g.budget = memory_bytes(p["RendererMemoryLimitMiB"].as<size_t>());
    check((g.storage == "Retain" || g.storage == "Regenerate") &&
              g.file.size() < 4096 &&
              g.file.find(char(0)) == std::string::npos &&
              g.budget >= star_catalog::Resident::inspect(g.file, g.inventory),
          "Invalid resident Gaia settings or memory limit");
    return g;
  }
  Request request{sky["File"].as<std::string>(),
                  "images",
                  rendering["PredictedLightStorage"].as<std::string>(),
                  1,
                  task == "Validate",
                  sky["ManifestSHA256"].Scalar(),
                  sky["PayloadSHA256"].Scalar(),
                  memory_bytes(p["RendererMemoryLimitMiB"].as<size_t>()),
                  sky["TreeFormat"].Scalar(),
                  sky["Storage"].Scalar(),
                  persistent ? sky["DescriptorSHA256"].Scalar() : ""};
  request.detector = detector;
  request.elliptical = sky["Reconstruction"].Scalar() == "EllipticalBeam";
  request.hybrid = sky["Reconstruction"].Scalar() == "HybridBeam";
  if (persistent)
    check(request.descriptor.size() == 64 &&
              request.descriptor.find_first_not_of("0123456789abcdef") ==
                  std::string::npos,
          "Invalid descriptor pin");
  if (full && persistent)
    check(request.manifest == stellar::manifest_pin &&
              request.descriptor ==
                  "c274efc1c91f37f016ed7f5fd8f4265e6d546053cc8dbd0754345b348e13"
                  "9f38",
          "Expected the pinned Camera A persistent tree for full-sensor "
          "planning");
  admit(request.budget, 2, 1);
  const std::filesystem::path path(request.file);
  check(path.is_absolute() &&
            path.filename() ==
                (persistent ? "SyntheticSky.yaml" : "manifest.json") &&
            path == path.lexically_normal() && request.file.size() < 4096 &&
            request.file.find('\0') == std::string::npos &&
            (request.storage == "Retain" || request.storage == "Regenerate"),
        "Expected absolute synthetic manifest path and explicit storage mode");
  return request;
}
WindowResult render_window(
    const stellar::Spatial& sky, const std::vector<stellar::Site>& sites,
    const std::vector<stellar::Cell>& cells,
    const std::function<void(const stellar::Image&)>& observe,
    const std::optional<stellar::HybridBeam>& hybrid,
    const std::function<void(const stellar::Discovery&)>& discover) {
  check(
      sites.size() == stellar::window_sites && cells.size() <= 2 * sites.size(),
      "Invalid P1 geometry");
  stellar::Settings settings{3840, 2160, 1920 * std::sqrt(3.), stellar::crop,
                             stellar::stamps};
  settings.max_sites = stellar::window_sites;
  settings.max_cells = 2 * stellar::window_sites;
  settings.max_pixels = 1024;
  settings.split_exterior = true;
  WindowResult result{};
  settings.hybrid = hybrid;
  settings.discover = [&](const stellar::Discovery& im) {
    if (discover)
      discover(im);
    if (im.x >= 3730 && im.x < 3770 && im.y >= 2050 && im.y < 2090) {
      if (im.x >= 3734 && im.x < 3766 && im.y >= 2054 && im.y < 2086)
        ++result.inside;
      else
        ++result.spill;
    }
  };
  result.frame =
      stellar::render_synthetic(sky, settings, sites, cells, 100000, observe);
  return result;
}
void route(const stellar::Result& light, bool reverse,
           const std::function<void(size_t, size_t, size_t)>& pixel) {
  check(light.mask.size() == 1024 && light.pixels.size() == 1024,
        "Invalid P1 raster");
  for (size_t n = 0; n < tiles.size(); ++n) {
    const size_t i = reverse ? tiles.size() - 1 - n : n;
    const auto b = tiles[i];
    size_t local = 0;
    for (int y = b.top; y < b.bottom; ++y)
      for (int x = b.left; x < b.right; ++x)
        pixel(i, local++,
              size_t(y - stellar::crop.top) * 32 + x - stellar::crop.left);
  }
}
image::Plan plan(const Request& request) {
  check(!request.detector.full, "Full-sensor publication unavailable");
  image::Plan p{};
  p.side = 32;
  p.nodes = 1;
  p.generation = 1;
  p.attempt = request.attempt;
  p.owners = {0};
  auto& a = p.image;
  a.run = "experimental";
  a.camera = "CameraA";
  a.sequence = "still";
  a.exposure = "instant";
  a.pass = "corrected";
  a.config = "P1-3840x2160-Margin-R100-220-5";
  a.observer = "StaticSchwarzschild30M-A";
  a.model = "Synthetic-v2.1-g1";
  a.projection = "Perspective60";
  a.selection = "AmSigma-C8-975-of-9753-native-q";
  a.length_unit = "M";
  a.width = a.height = 32;
  a.visible_keys = 8 * 3840 * 2160;
  a.choices.resize(a.visible_keys / 8);
  for (auto key : {"X", "Y", "Z"})
    a.channels.push_back({key, "relative-Y", "CIE-XYZ", "integrated"});
  a.stellar =
      image::StellarMetadata{request.manifest,
                             request.payload,
                             "SyntheticInertialCameraA",
                             request.elliptical ? "EllipticalBeam"
                             : request.hybrid   ? "HybridBeam045"
                                                : "Triangulated045",
                             (request.hybrid || request.elliptical)
                                 ? "ClosedGaussianSigma0.6Radius2UnitPhaseMean"
                                 : "FloorGaussian1.5Radius4",
                             request.storage,
                             3734,
                             2054,
                             3840,
                             2160};
  a.stellar->descriptor = request.descriptor;
  a.stellar->tree_format = request.tree_format;
  a.stellar->catalog_storage = request.catalog_storage;
  return p;
}
void publish(const Request& request, const stellar::Result& light,
             size_t interior, size_t spill,
             const std::vector<stellar::Site>& sites) {
  check(light.elliptical == request.elliptical &&
            !(request.hybrid && request.elliptical) &&
            light.hybrid == request.hybrid && !request.validate &&
            sites.size() == stellar::window_sites &&
            light.pixels.size() == 1024 && light.mask.size() == 1024 &&
            interior <= light.images && spill <= light.images - interior,
        "Invalid stellar frame");
  if (light.hybrid || light.elliptical) {
    std::printf("%s", light.hybrid ? "HYBRID_COUNTS" : "ELLIPTICAL_COUNTS");
    for (auto n : light.beam_counts)
      std::printf(",%zu", n);
    std::puts("");
  }
  auto p = plan(request);
  auto& m = *p.image.stellar;
  m.images = interior + spill;
  m.spill = spill;
  std::copy(light.rejected.begin(), light.rejected.end(), m.rejected.begin());
  size_t purchases = 0;
  for (const auto& s : sites)
    if (s.correction) {
      auto& bits = p.image.choices.at(s.id / 8);
      check(!(bits & (1u << (s.id % 8))), "Duplicate purchase");
      bits |= 1u << (s.id % 8);
      ++purchases;
    }
  check(purchases == 975, "Incomplete stellar mask");
  image::Tile tile;
  tile.support.resize(1024);
  tile.integrated_xyz.resize(3072);
  route(light, false, [&](size_t, size_t, size_t j) {
    check((light.mask[j] & ~unsigned(159)) == 0,
          "Incomplete topology or stellar query");
    tile.support[j] = light.mask[j];
    std::copy_n(light.pixels[j].begin(), 3,
                tile.integrated_xyz.begin() + 3 * j);
  });
  image::validate(p.image, tile, 1024);
  const auto path = image::manifest_path(request.directory, p.image);
  image::check_destination(request.directory, p.image, p.attempt);
  image::begin(path.parent_path(), p);
  image::PackWriter writer(path.parent_path(), p, 0);
  writer.submit(p.generation, p.attempt, 0, tile);
  image::publish(path.parent_path(), p, {writer.finish()});
  auto verified = image::read(path);
  check(image::same_plan(p, verified), "Winner identity mismatch");
  std::printf(
      "WARNING Experimental stellar coverage may omit folds or "
      "windings.\nSTELLAR_MANIFEST,%s,%zu,%zu\n",
      path.c_str(), interior, spill);
}
}  // namespace screen_tiles::stars
