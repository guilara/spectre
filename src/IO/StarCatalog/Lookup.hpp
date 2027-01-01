// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <optional>
#include <string>

#include "IO/StarCatalog/ConeIndex.hpp"
#include "IO/StarCatalog/Photometry.hpp"

namespace star_catalog {
struct PinnedDirectory {
  std::filesystem::path directory;
  std::string sha256;
};

enum class FitModel { D1, Synthetic };
enum class Selection { Original, Conservative, HighContrast };
enum class GState { Measured, Recovered, Missing, Invalid };
enum class ColorMode { Strict, Preview };

struct FitProduct {
  PinnedDirectory product;
  FitModel model;
};
struct MaskProduct {
  PinnedDirectory product;
  Selection selection;
};

/// Owned fields. A missing mask means Original without an assessment.
struct Star {
  size_t original_row;
  Observation observation;
  Membership membership;
  double g;
  GState g_state;
  std::optional<Fit> fit;
  std::optional<uint8_t> mask;
  bool selected;

  /// Parameter eligibility only. No XYZ or shifted response is implied.
  bool unity_available(ColorMode mode = ColorMode::Strict) const;
  /// A status-zero fit with usable G failed independently of G.
  bool fit_failed() const;
};

enum class ProductAccess {
  None,
  Sequential,
  Mapped,
  UnknownCapacity,
  MapLimit,
  ByteLimit,
  Resident
};

struct ProductStorage {
  ProductAccess access = ProductAccess::None;
  size_t mappings = 0;
  /// Page-rounded virtual length, excluding the base and KD tree.
  size_t mapped_bytes = 0;
};

struct LookupStats {
  Coverage coverage = Coverage::Unknown;
  size_t inside = 0;
  size_t unresolved = 0;
  size_t selected_inside = 0;
  size_t selected_unresolved = 0;
  /// Requested chunk bytes, including headers and repeated reads.
  size_t product_bytes = 0;
  bool cancelled = false;
  size_t product_reads = 0;
  size_t logical_bytes = 0;  // Product record bytes delivered to the visitor.
};

/// Verified read-only snapshot. Keep all files immutable for its lifetime.
/// Supply an index for KD order, otherwise visits use base ID order.
class Lookup {
 public:
  explicit Lookup(const PinnedDirectory& base,
                  const std::optional<PinnedDirectory>& index = std::nullopt,
                  const std::optional<FitProduct>& fits = std::nullopt,
                  const std::optional<MaskProduct>& mask = std::nullopt);

  ProductStorage storage() const;
  static Lookup resident(const PinnedDirectory& base,
                         const PinnedDirectory& index, const FitProduct& fits,
                         size_t expected);
  Star at(size_t ordinal) const;
  size_t size() const;
  size_t candidates(Cone cone, const std::function<bool(size_t)>& emit) const;

  /// Includes excluded stars and unresolved rims. Copy to retain a star.
  /// False cancels. Exceptions propagate. Concurrent visits are independent.
  LookupStats visit(Cone cone,
                    const std::function<bool(const Star&)>& emit) const;

 private:
  friend struct LookupTest;
  struct Limits {
    size_t page = 0;
    size_t maps = 0;
    size_t bytes = 0;
    std::shared_ptr<const char> (*mapper)(const std::filesystem::path&,
                                          size_t) = nullptr;
    size_t expected = 0;
  };
  Lookup(const PinnedDirectory& base,
         const std::optional<PinnedDirectory>& index,
         const std::optional<FitProduct>& fits,
         const std::optional<MaskProduct>& mask, const Limits* limits);
  struct State;
  std::shared_ptr<const State> state_;
};
}  // namespace star_catalog
