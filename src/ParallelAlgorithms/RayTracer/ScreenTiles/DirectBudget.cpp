// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/DirectBudget.hpp"

#include <boost/multiprecision/cpp_int.hpp>
#include <charconv>
#include <sstream>
#include <stdexcept>

namespace screen_tiles {
DirectBudget DirectBudget::parse(const std::string& text) {
  if (text == "Legacy")
    return {};
  std::istringstream input(text);
  std::string version, mode, token;
  auto number = [&]() {
    size_t result{};
    if (input >> token) {
      const auto end = token.data() + token.size();
      const auto parsed = std::from_chars(token.data(), end, result);
      if (parsed.ec == std::errc{} && parsed.ptr == end)
        return result;
    }
    throw std::invalid_argument(
        "Expected unsigned decimal DirectBudget integer");
  };
  if (!(input >> version >> mode) || version != "CountV1" ||
      (mode != "Absolute" && mode != "Fraction"))
    throw std::invalid_argument(
        "Expected CountV1 Absolute K or CountV1 Fraction A B");
  const auto numerator = number();
  const bool fraction = mode == "Fraction";
  const auto denominator = fraction ? number() : 1;
  if (input >> token || (fraction && (!denominator || numerator > denominator)))
    throw std::invalid_argument("Invalid DirectBudget declaration");
  return {fraction ? Kind::Fraction : Kind::Absolute, numerator, denominator};
}
size_t DirectBudget::limit(size_t population) const {
  if (kind == Kind::Legacy && !value && denominator == 1)
    return population;
  if (kind == Kind::Absolute && value <= population && denominator == 1)
    return value;
  if (kind == Kind::Fraction && denominator && value <= denominator) {
    // Both factors have at most 64 bits. The quotient fits population.
    static_assert(sizeof(size_t) <= 8);
    return static_cast<size_t>(boost::multiprecision::uint128_t{value} *
                               population / denominator);
  }
  throw std::invalid_argument("Invalid DirectBudget for C8 population");
}
void DirectBudget::check_request(size_t population, size_t requested) const {
  const size_t cap = limit(population);
  if (requested > cap)
    throw std::invalid_argument("Requested " + std::to_string(requested) +
                                " direct attempts exceed DirectBudget " +
                                std::to_string(cap));
}
}  // namespace screen_tiles
