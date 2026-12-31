// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>

#include "IO/StarCatalog/Lookup.hpp"
#include "IO/StarCatalog/Response.hpp"

// Open only the supplied files. No model search path or fit-time grid.
int main(int argc, char** argv) try {
  using namespace star_catalog;
  if (argc != 7 and argc != 9) {
    std::cerr << "StarCheckD1 BASE SHA FITS SHA XYZ SHA [INDEX SHA]\n"
              << "Optional stdin lines: label ra_deg dec_deg radius_deg\n";
    return argc == 2 and std::string(argv[1]) == "--help" ? 0 : 1;
  }
  std::optional<PinnedDirectory> index;
  if (argc == 9) {
    index = PinnedDirectory{argv[7], argv[8]};
  }
  const FitProduct fits{{argv[3], argv[4]}, FitModel::D1};
  const Lookup lookup({argv[1], argv[2]}, index, fits);
  const Response response(fits.model, argv[5], argv[6]);
  std::cerr << "Opened D1. ProductAccess "
            << static_cast<int>(lookup.storage().access) << '\n';
  std::string label;
  std::cout << std::setprecision(17);
  while (std::cin >> label) {
    Cone field{};
    if (not(std::cin >> field.center.ra >> field.center.dec >> field.radius)) {
      throw std::runtime_error("Invalid D1 query");
    }
    const auto stats = lookup.visit(field, [&](const Star& star) {
      const Fit& fit = star.fit.value();
      const auto strict = response.evaluate(fit, fits.model, 1., 1.);
      const auto preview =
          response.evaluate(fit, fits.model, 1., 1., ColorMode::Preview);
      if (strict.xyz.has_value() != star.unity_available() or
          preview.xyz.has_value() != star.unity_available(ColorMode::Preview)) {
        throw std::runtime_error("Unexpected D1 unity support");
      }
      std::cout << label << ' ' << star.observation.source_id << ' '
                << star.original_row << ' ' << static_cast<int>(star.membership)
                << ' ' << +fit.status << ' ' << +fit.flags << ' ' << fit.shape
                << ' ' << fit.log_amplitude << ' ' << fit.residual << ' '
                << fit.excess << ' ' << fit.id_check << ' '
                << static_cast<int>(strict.status) << ' '
                << static_cast<int>(preview.status);
      if (strict.xyz) {
        for (double value : *strict.xyz) {
          std::cout << ' ' << value;
        }
      }
      std::cout << '\n';
      return true;
    });
    std::cerr << label << " inside " << stats.inside << " unresolved "
              << stats.unresolved << '\n';
  }
  return std::cout.flush() and std::cin.eof() ? 0 : 1;
} catch (const std::exception& error) {
  std::cerr << error.what() << '\n';
  return 1;
}
