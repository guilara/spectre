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
namespace {
constexpr double radians = 3.141592653589793 / 180.;

// 2(1-cos(x)) in squared degrees, evaluated without cancellation.
// For |x| <= 1 degree the relative tail is below 2e-15.
double chord_squared(const double degrees_squared) {
  const double z = degrees_squared * (radians * radians);
  return degrees_squared * (1. + z * (-1. / 12. + z / 360.));
}
}  // namespace

PreparedCone::PreparedCone(const Cone cone)
    : cone_(cone), bounds_(declination_bounds(cone)) {
  if (cone.radius <= 1.) {
    constexpr double pi = 3.141592653589793;
    const double c = cosine(cone.center.dec, pi, 24);
    cos_squared_ = c * c;
    cos_sin_ = c * cosine(90. - cone.center.dec, pi, 24);
    radius_squared_ = cone.radius * cone.radius;
    threshold_ = chord_squared(radius_squared_);
    longitude_error_ = cone.radius * radians + 1.e-10;
  }
}

std::optional<Membership> PreparedCone::filter(const Direction p,
                                               const bool refine) const {
  if (cone_.radius > 1.) {
    return std::nullopt;
  }
  if (p.dec < bounds_.first or p.dec > bounds_.second) {
    return Membership::Outside;
  }
  // Leave seam crossings and large longitude differences to classify.
  const double a = p.ra - cone_.center.ra;
  if (std::abs(a) > 1.) {
    return std::nullopt;
  }
  const double d = p.dec - cone_.center.dec;
  const double x = a * a;
  const double y = d * d;
  const double flat = y + cos_squared_ * x;
  // Each squared chord differs from its tangent approximation by
  // <= x_rad^2/12 < 2.54e-5 relatively. Cosine is 1-Lipschitz and
  // |d| is bounded by the query radius plus latitude rounding.
  const double error =
      3.e-5 * (flat + radius_squared_) + longitude_error_ * x + 1.e-24;
  const double gap = flat - radius_squared_;
  if (std::abs(gap) > error) {
    return sign(gap < 0.);
  }
  if (not refine) {
    return std::nullopt;
  }

  // Refine cos(dec0)*cos(dec0+d) using the angle addition formula.
  // The omitted terms cost < 5e-14. Two degree-48 cosines each
  // contribute < 4e-12. Scale the guard by the squared differences,
  // with an absolute floor for underflow and the wide ambiguity band.
  const double t = d * radians;
  const double z = t * t;
  const double product = cos_squared_ * (1. + z * (-0.5 + z / 24.)) -
                         cos_sin_ * t * (1. + z * (-1. / 6. + z / 120.));
  const double margin =
      chord_squared(y) + product * chord_squared(x) - threshold_;
  if (std::abs(margin) > 1.e-10 * (x + y + radius_squared_) + 1.e-24) {
    return sign(margin < 0.);
  }
  return std::nullopt;
}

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
