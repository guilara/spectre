// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Response.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string_view>

#include "IO/StarCatalog/CatalogIo.hpp"

namespace star_catalog {
namespace {
// This pin fixes the complete D1-CK04-F19-v1.3 response order, CIE
// normalization and uniform linear-g axis. The fitting LUT is separate.
constexpr std::string_view d1_digest =
    "21e8d7dd679933b595165bbf82de9557f9ef90b1777c11dab2ef8c1fc6039d8d";
constexpr std::string_view test_header = "GSCXYZ1S";
constexpr double minimum = 0.72;
constexpr double maximum = 1.38;
constexpr int nodes = 133;
constexpr int intervals_per_unit = 200;
static_assert(minimum + (nodes - 1.) / intervals_per_unit == maximum);
constexpr size_t stride = 24;

void require(bool condition, const char* message) {
  if (not condition) {
    throw std::runtime_error(message);
  }
}
}  // namespace

struct Response::Table {
  FitModel model;
  size_t shapes;
  std::shared_ptr<const char> file;
  std::string_view valid;
  std::string_view logs;

  Table(FitModel expected, const std::filesystem::path& path,
        const std::string& pin, bool resident)
      : model(expected), shapes(model == FitModel::D1 ? 59024 : 62) {
    const bool synthetic = model == FitModel::Synthetic;
    require(synthetic or (model == FitModel::D1 and pin == d1_digest),
            "Unknown stellar response calibration");
    const size_t cells = nodes * shapes;
    const size_t prefix = synthetic ? test_header.size() + cells : 0;
    const size_t length = prefix + stride * cells;
    file = resident ? detail::resident_copy(path, length)
                    : detail::mapping(path, length);
    const std::string_view bytes(file.get(), length);
    require(detail::hash(bytes) == pin, "Stellar response digest");
    // D1 has complete support. The generated test profile also exercises
    // gaps, with canonical zero log slots for an absent triple.
    if (synthetic) {
      require(bytes.starts_with(test_header), "Stellar response version");
      valid = bytes.substr(test_header.size(), cells);
    }
    logs = bytes.substr(prefix);
    for (size_t i = 0; i < cells; ++i) {
      require(not synthetic or valid[i] == 0 or valid[i] == 1,
              "Invalid stellar response mask");
      for (size_t c = 0; c < 3; ++c) {
        const double value = channel(i, c);
        require(
            std::isfinite(value) and (not synthetic or valid[i] or value == 0.),
            "Invalid stellar response coefficient");
      }
    }
  }

  double channel(size_t cell, size_t component) const {
    return detail::little<double>(logs, stride * cell + 8 * component);
  }
};

Response::Response(FitModel model, const std::filesystem::path& file,
                   const std::string& sha256, bool resident)
    : table_(std::make_shared<Table>(model, file, sha256, resident)) {}

ImageResponse Response::evaluate(const std::optional<Fit>& fit, FitModel model,
                                 double frequency_ratio, double magnification,
                                 ColorMode mode) const {
  using Status = ResponseStatus;
  if (model != table_->model) {
    return {Status::WrongModel};
  }
  if (not fit) {
    return {Status::NoFit};
  }
  switch (fit->status) {
    case 0:
      return {Status::FailedFit};
    case 1:
      break;
    case 2:
      if (mode != ColorMode::Preview) {
        return {Status::PreviewRequired};
      }
      break;
    case 3:
    case 4:
      return {Status::MissingColour};
    default:
      return {Status::InvalidFit};
  }
  if (not std::isfinite(fit->log_amplitude)) {
    return {Status::InvalidFit};
  }
  if (fit->shape >= table_->shapes) {
    return {Status::UnsupportedShape};
  }
  if (not std::isfinite(frequency_ratio) or frequency_ratio <= 0.) {
    return {Status::InvalidShift};
  }
  if (frequency_ratio < minimum or frequency_ratio > maximum) {
    return {Status::UnsupportedShift};
  }
  if (not std::isfinite(magnification) or magnification < 0.) {
    return {Status::InvalidMagnification};
  }

  // Four-point Lagrange interpolation in g, including one-sided endpoint
  // stencils. Only the stencil start is clamped.
  const double position = (frequency_ratio - minimum) * intervals_per_unit;
  const int first = std::clamp(static_cast<int>(position) - 1, 0, nodes - 4);
  const double t = position - first;
  const std::array<double, 4> weights{
      -(t - 1.) * (t - 2.) * (t - 3.) / 6., t * (t - 2.) * (t - 3.) / 2.,
      -t * (t - 1.) * (t - 3.) / 2., t * (t - 1.) * (t - 2.) / 6.};
  std::array<double, 3> xyz{};
  for (size_t j = 0; j < weights.size(); ++j) {
    const size_t cell =
        (static_cast<size_t>(first) + j) * table_->shapes + fit->shape;
    if (not table_->valid.empty() and not table_->valid[cell]) {
      return {Status::UnsupportedStencil};
    }
    for (size_t c = 0; c < xyz.size(); ++c) {
      xyz[c] += weights[j] * table_->channel(cell, c);
    }
  }
  // The table already contains the wavelength shift and energy factor.
  // Combine logs before exponentiating to avoid intermediate overflow.
  if (magnification == 0.) {
    return {Status::Available, std::array<double, 3>{}};
  }
  const double scale = fit->log_amplitude + std::log(magnification);
  for (double& value : xyz) {
    value = std::exp(value + scale);
    if (not std::isfinite(value) or value == 0.) {
      return {Status::NumericalRange};
    }
  }
  return {Status::Available, xyz};
}
}  // namespace star_catalog
