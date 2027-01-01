// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace screen_tiles::image {
using Id = uint64_t;
inline constexpr Id max_visible_keys = 1ULL << 27;
inline constexpr Id max_exterior_keys = 1ULL << 26;
/// Bit union on a common support. Legacy imports only use the final two.
enum Cause : uint16_t {
  Light = 1,
  Absent = 2,
  Miss = 4,
  Incomplete = 8,
  Unavailable = 16,
  Failed = 32,
  InvalidPrediction = 64,
  Ambiguous = 128,
  Unclassified = 256,
  Legacy = 512
};
struct Channel {
  std::string name, unit, space, role;
};
/// References resolve immutable scientific definitions, including the
/// observer tetrad, raster axes, filter and arithmetic conventions.
struct StellarMetadata {
  std::string manifest, payload, orientation, reconstruction, psf, storage;
  Id x{}, y{}, native_width{}, native_height{}, images{}, spill{};
  std::array<Id, 8> rejected{};
  std::string tree_format{}, catalog_storage{}, descriptor{};
};
struct Image {
  std::string run, camera, sequence, exposure, pass, config, observer,
      projection, model, selection, length_unit;
  Id frame{}, width{}, height{};
  double epoch{};
  std::optional<double> proper_time;
  std::string clock_origin;
  std::vector<Channel> channels;
  // Diffuse images carry a descriptor reference and four assessments.
  std::string legacy;
  // LSB first, visible keys then exterior. Empty for none or unavailable.
  Id visible_keys{}, exterior_keys{};
  std::vector<uint8_t> choices;
  std::optional<StellarMetadata> stellar{};
};
struct Plan {
  Image image;
  Id generation{}, attempt{}, side{}, nodes{};
  std::vector<Id> owners;
};
struct Rectangle {
  Id x{}, y{}, width{}, height{};
};
/// Row-major parallel columns. Components vary fastest within each pixel.
struct Tile {
  std::vector<double> omega, unknown, means, assessment;
  std::vector<uint16_t> causes;
  // Image 3.0. Integrated over each pixel, independent of diffuse means.
  std::vector<double> integrated_xyz{};
  std::vector<uint16_t> support{};
};
struct Receipt {
  Id node{}, tiles{}, pixels{}, checksum{};
  bool operator==(const Receipt&) const = default;
};
/// Validate channel groups and identify the equivalent flat Image 1.x minor.
Id flat_minor_version(const Image& image);
void validate(const Plan& plan);
Rectangle rectangle(const Plan& plan, Id tile);
void validate(const Image& image, const Tile& data, Id pixels);
double strict_mean(double preview, double unknown);
double flux(double omega, double preview, double unknown);

/// Resolve an image destination below the configured output directory.
std::filesystem::path manifest_path(const std::filesystem::path& root,
                                    const Image& image);
/// Check both layouts before starting work. Exclusive creation still arbitrates
/// races.
void check_destination(const std::filesystem::path& root, const Image& image,
                       Id attempt);
/// Return the single published path or nullopt. Never open staging files.
std::optional<std::filesystem::path> published_path(
    const std::filesystem::path& root, const Image& image);
/// Compare complete canonical manifest identities, including Choices.
bool same_plan(Plan& expected, Plan& actual);
/// Fully verify the unique current or legacy winner and its six identity
/// fields.
std::filesystem::path find_manifest(const std::filesystem::path& root,
                                    const Image& image);

/// Use a private directory per observation. Serialize ALL process HDF5
/// users externally, including construction, callbacks and destruction.
void begin(const std::filesystem::path& root, const Plan& plan);
class PackWriter {
 public:
  PackWriter(const std::filesystem::path& root, Plan plan, Id node);
  ~PackWriter();
  PackWriter(const PackWriter&) = delete;
  PackWriter& operator=(const PackWriter&) = delete;
  /// Release input capacity on return. Abandon the attempt on any failure.
  void submit(Id generation, Id attempt, Id tile, const Tile& data);
  /// After full readback, optionally transfer the immutable snapshot out.
  Receipt finish(Plan* sealed_plan = nullptr);

 private:
  struct State;
  std::unique_ptr<State> state_;
};
/// One receipt per active node. Empty nodes are inferred from the full plan.
void publish(const std::filesystem::path& root, Plan plan,
             const std::vector<Receipt>& receipts);
enum class Integrity { Quick, Full };
/// Read a published frame.h5 or its containing directory in either layout.
/// Data is provisional until read returns. Visitor receives a whole
/// intersecting tile and its clipped global window, borrowed for this call.
using Visitor =
    std::function<void(const Rectangle&, const Rectangle&, const Tile&)>;
Plan read(const std::filesystem::path& root, const Visitor& visit = {},
          std::optional<Rectangle> crop = {},
          Integrity integrity = Integrity::Full);
}  // namespace screen_tiles::image
