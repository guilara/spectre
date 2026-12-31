// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Response.hpp"

#include <cmath>
#include <cstdio>
#include <future>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace star_catalog;
using Status = ResponseStatus;
constexpr auto model = FitModel::Synthetic;

void check(bool ok) {
  if (not ok) {
    throw std::runtime_error("Stellar response regression");
  }
}

void exercise(const Response& response) {
  Fit fit{0.f, 0, 1};
  const auto expect = [&](Status status, double g = 1., double mu = 1.) {
    const auto value = response.evaluate(fit, model, g, mu);
    check(value.status == status and
          value.xyz.has_value() == (status == Status::Available));
  };
  check(response.evaluate(std::nullopt, model, 1., 1.).status == Status::NoFit);
  check(response.evaluate(fit, FitModel::D1, 1., 1.).status ==
        Status::WrongModel);
  fit.status = 0;
  expect(Status::FailedFit);
  fit.status = 2;
  expect(Status::PreviewRequired, 1., 0.);
  expect(Status::PreviewRequired);
  check(response.evaluate(fit, model, 1., 1., ColorMode::Preview)
            .xyz.has_value());
  fit.status = 3;
  expect(Status::MissingColour, 1., 0.);
  expect(Status::MissingColour);
  fit.status = 4;
  expect(Status::MissingColour);
  fit.status = 5;
  expect(Status::InvalidFit);
  fit.status = 1;
  const auto infinity = std::numeric_limits<double>::infinity();
  for (const auto bad : {-1., -infinity, infinity, std::nan("")}) {
    expect(Status::InvalidShift, bad);
    expect(Status::InvalidMagnification, 1., bad);
  }
  expect(Status::InvalidShift, 0.);
  for (const auto g : {std::nextafter(.72, 0.), std::nextafter(1.38, 2.)}) {
    expect(Status::UnsupportedShift, g);
  }
  for (const auto g :
       {.72, std::nextafter(.72, 1.), std::nextafter(1.38, 1.), 1.38}) {
    expect(Status::Available, g);
  }
  check(response.evaluate(fit, model, 1., 0.).xyz.value() ==
        std::array<double, 3>{});
  expect(Status::UnsupportedShift, 1.5, 0.);
  fit.shape = 62;
  expect(Status::UnsupportedShape, 1., 0.);
  expect(Status::UnsupportedShape);
  fit.shape = 61;
  expect(Status::UnsupportedStencil, 1., 0.);
  expect(Status::UnsupportedStencil, 1.001);
  expect(Status::Available, .72);
  fit.shape = 0;
  fit.log_amplitude = std::numeric_limits<float>::quiet_NaN();
  expect(Status::InvalidFit);
  fit.log_amplitude = -1000;
  expect(Status::NumericalRange);
  fit.log_amplitude = 1000;
  expect(Status::NumericalRange);
  expect(Status::Available, 1., 1.e-200);
  fit.log_amplitude = -600;
  expect(Status::Available);
  fit.log_amplitude = 600;
  expect(Status::Available);
  expect(Status::NumericalRange, 1., 1.e200);
}

void lookup(const Response& response, char** argv) {
  const PinnedDirectory base{argv[3], argv[4]}, kd{argv[5], argv[6]};
  const FitProduct fits{{argv[7], argv[8]}, model};
  const MaskProduct mask{{argv[9], argv[10]}, Selection::HighContrast};
  const Lookup reader(base, kd, fits, mask);
  const Cone all{{0., 0.}, 180.};
  const auto visit = [&]() {
    std::vector<std::array<double, 3>> values;
    const auto stats = reader.visit(all, [&](const Star& star) {
      const auto strict = response.evaluate(star.fit, fits.model, 1., 1.);
      check(bool(strict.xyz) == star.unity_available());
      const auto preview =
          response.evaluate(star.fit, fits.model, 1., 1., ColorMode::Preview);
      check(bool(preview.xyz) == star.unity_available(ColorMode::Preview));
      if (star.selected and preview.xyz) {
        check(std::isfinite(star.g));
        values.push_back(*preview.xyz);
      }
      return true;
    });
    check(stats.selected_inside > values.size() and not values.empty());
    return values;
  };
  auto parallel = std::async(std::launch::async, visit);
  check(visit() == parallel.get());
  const Lookup bare(base, kd);
  const auto result = bare.visit(all, [&](const Star& star) {
    check(response.evaluate(star.fit, model, 1., 1.).status == Status::NoFit);
    return true;
  });
  check(result.inside > 0);
}
}  // namespace

int main(int argc, char** argv) try {
  using namespace star_catalog;
  check(argc == 3 or argc == 11);
  const Response response(model, argv[1], argv[2]);
  try {
    const Response mismatch(FitModel::D1, argv[1], argv[2]);
    check(false);
  } catch (const std::runtime_error& e) {
    check(std::string(e.what()) == "Unknown stellar response calibration");
  }
  exercise(response);
  if (argc == 11) {
    lookup(response, argv);
  }
  unsigned shape;
  double g, mu;
  while (std::scanf("%u %lf %lf", &shape, &g, &mu) == 3) {
    const auto value =
        response
            .evaluate(Fit{0.f, static_cast<uint16_t>(shape), 1}, model, g, mu)
            .xyz.value();
    std::printf("%.17g %.17g %.17g\n", value[0], value[1], value[2]);
  }
  return 0;
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
