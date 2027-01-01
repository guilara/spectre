// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>

#include "IO/StarCatalog/Lookup.hpp"

namespace star_catalog {
enum class ResponseStatus {
  Available,
  NoFit,
  FailedFit,
  PreviewRequired,
  MissingColour,
  WrongModel,
  InvalidFit,
  InvalidShift,
  UnsupportedShift,
  InvalidMagnification,
  UnsupportedShape,
  UnsupportedStencil,
  NumericalRange
};

struct ImageResponse {
  ResponseStatus status;
  /// Linear CIE 1931 tristimulus contribution. Y is in lux.
  std::optional<std::array<double, 3>> xyz{};
};

/// GSCXYZ1 absolute log XYZ. Keep the pinned file immutable while in use.
/// Copies share the verified read-only mapping.
class Response {
 public:
  Response(FitModel model, const std::filesystem::path& file,
           const std::string& sha256, bool resident = false);

  /// Pass the checked fit and its original FitProduct model. Selection,
  /// parity and stationary G remain with the caller. frequency_ratio is
  /// observed/source frequency. magnification is image/source solid angle.
  /// An explicit zero area returns zero only for a supported spectrum.
  ImageResponse evaluate(const std::optional<Fit>& fit, FitModel model,
                         double frequency_ratio, double magnification,
                         ColorMode mode = ColorMode::Strict) const;

 private:
  struct Table;
  std::shared_ptr<const Table> table_;
};
}  // namespace star_catalog
