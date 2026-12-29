// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/SphericalGeometry.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace star_catalog {
namespace {
using Wide = boost::multiprecision::cpp_bin_float_100;
using Integer = boost::multiprecision::cpp_int;
static_assert(std::numeric_limits<double>::is_iec559 and
              std::numeric_limits<double>::digits == 53);

// Convert degrees to integer multiples of the smallest binary64 subnormal.
Integer exact(const double value) {
  int exponent = 0;
  const double fraction = std::frexp(value, &exponent);
  return (Integer(std::ldexp(fraction, 53)) << (exponent + 1074)) >> 53;
}

template <class Real>
Real cosine(const Real& degrees, const Real& pi, const int terms) {
  const Real angle = degrees * pi / 180;
  const Real factor = -angle * angle;
  Real term = 1;
  Real result = 1;
  for (int k = 1; k <= terms; ++k) {
    term *= factor / ((2 * k - 1) * (2 * k));
    result += term;
  }
  return result;
}

template <class Real>
Real margin(const Direction p, const Cone c, const Real& pi, const int terms) {
  const auto cos_deg = [&](const Real& x) { return cosine(x, pi, terms); };
  // Avoid subtracting the RA values in double before a wide recomputation.
  return cos_deg(Real(p.dec) - c.center.dec) - cos_deg(c.radius) +
         cos_deg(p.dec) * cos_deg(c.center.dec) *
             (cos_deg(Real(p.ra) - c.center.ra) - 1);
}

Membership sign(const bool inside) {
  return inside ? Membership::Inside : Membership::Outside;
}
}  // namespace

void validate(const Cone c) {
  if (not(c.center.ra >= 0 and c.center.ra < 360 and
          std::abs(c.center.dec) <= 90 and c.radius >= 0 and c.radius <= 180)) {
    throw std::invalid_argument("Invalid ICRS cone");
  }
}

std::pair<double, double> declination_bounds(const Cone c) {
  validate(c);
  return {std::nextafter(c.center.dec - c.radius, -1000.),
          std::nextafter(c.center.dec + c.radius, 1000.)};
}

Decision classify(const Direction p, const Cone c, const bool force_fallback) {
  validate({p, 0});
  const auto [low, high] = declination_bounds(c);
  if (c.radius == 180) {
    return {Membership::Inside, false};
  }
  if (p.dec < low or p.dec > high) {
    return {Membership::Outside, false};
  }
  // On |x| <= 2 pi, the absolute term sum is below 269. The
  // degree-48 tail is below 4e-24. The 1e-9 guard covers conversion,
  // recurrence and final products even at zero and the antipode.
  if (not force_fallback) {
    const double m = margin(p, c, 3.141592653589793, 24);
    if (std::abs(m) > 1.e-9) {
      return {sign(m > 0), false};
    }
  }
  const auto q = c.center;
  if (p.ra == q.ra or std::abs(p.dec) == 90 or std::abs(q.dec) == 90) {
    return {sign(abs(exact(p.dec) - exact(q.dec)) <= exact(c.radius)), true};
  }
  const Integer delta = abs(exact(p.ra) - exact(q.ra));
  if (p.dec == 0 and q.dec == 0) {
    return {
        sign(delta <= exact(c.radius) or exact(360) - delta <= exact(c.radius)),
        true};
  }
  if (delta == exact(180)) {
    return {
        sign(exact(180) - abs(exact(p.dec) + exact(q.dec)) <= exact(c.radius)),
        true};
  }
  if (c.radius == 0) {
    return {Membership::Outside, true};
  }
  const Wide pi(
      "3.141592653589793238462643383279502884197169399375105820974944"
      "59230781640628620899862803482534211706798214808651");
  const Wide m = margin(p, c, pi, 80);
  return {abs(m) <= Wide("1e-80") ? Membership::Unresolved : sign(m > 0), true};
}
namespace detail {
std::array<double, 3> project_direction(Direction p) {
  validate({p, 0});
  constexpr double pi = 3.141592653589793;
  const double c = cosine(p.dec, pi, 24);
  return {c * cosine(p.ra, pi, 24), c * cosine(90. - p.ra, pi, 24),
          cosine(90. - p.dec, pi, 24)};
}

double cover_chord(double degrees) {
  // The binary64 degree-48 cosine bound is 4e-12. Allow both
  // projected endpoints, chord error and box-distance rounding.
  return 2 * cosine(90. - degrees / 2, 3.141592653589793, 24) + 1.e-9;
}
}  // namespace detail
}  // namespace star_catalog
