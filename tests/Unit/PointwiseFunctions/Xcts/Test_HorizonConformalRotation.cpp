// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <string>
#include <tuple>
#include <vector>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/EagerMath/DeterminantAndInverse.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "Framework/CheckWithRandomValues.hpp"
#include "Framework/SetupLocalPythonEnvironment.hpp"
#include "Framework/TestHelpers.hpp"
#include "NumericalAlgorithms/LinearOperators/PartialDerivatives.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/LogicalCoordinates.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "NumericalAlgorithms/Strahlkorper/Strahlkorper.hpp"
#include "NumericalAlgorithms/Strahlkorper/StrahlkorperFunctions.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/SphericalKerrSchild.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "PointwiseFunctions/SpecialRelativity/LorentzContractionMatrix.hpp"
#include "PointwiseFunctions/Xcts/HorizonConformalRotation.hpp"
#include "Utilities/ConstantExpressions.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/GetOutput.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/TMPL.hpp"

namespace {

using Xcts::HorizonCoordinates;

std::array<double, 3> cross(const std::array<double, 3>& a,
                            const std::array<double, 3>& b) {
  return {{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
           a[0] * b[1] - a[1] * b[0]}};
}

// Parameters of a black hole for the tests
struct BlackHole {
  double mass;
  std::array<double, 3> dimensionless_spin;
  std::array<double, 3> velocity;
  HorizonCoordinates coordinates;

  double a() const { return mass * magnitude(dimensionless_spin); }
  double r_plus() const { return mass + sqrt(square(mass) - square(a())); }
  double omega_h() const { return a() / (square(r_plus()) + square(a())); }
  std::array<double, 3> spin_direction() const {
    const double chi = magnitude(dimensionless_spin);
    return chi > 0. ? dimensionless_spin / chi
                    : std::array<double, 3>{{0., 0., 1.}};
  }
  double lorentz_factor() const {
    return 1. / sqrt(1. - dot(velocity, velocity));
  }
  tnsr::Ij<DataVector, 3> generators(const tnsr::I<DataVector, 3>& x) const {
    return Xcts::horizon_rotation_generators(x, mass, dimensionless_spin,
                                             velocity, coordinates);
  }
};

// Member-function wrappers for `pypp::check_with_random_values`
struct GeneratorsWrapper {
  BlackHole black_hole;
  template <typename DataType>
  tnsr::Ij<DataType, 3> evaluate(const tnsr::I<DataType, 3>& x) const {
    return Xcts::horizon_rotation_generators(
        x, black_hole.mass, black_hole.dimensionless_spin, black_hole.velocity,
        black_hole.coordinates);
  }
};

struct ConformalRotationWrapper {
  BlackHole black_hole;
  std::array<double, 3> rotation;
  template <typename DataType>
  tnsr::I<DataType, 3> evaluate(const tnsr::I<DataType, 3>& x) const {
    return Xcts::horizon_conformal_rotation(
        x, rotation, black_hole.mass, black_hole.dimensionless_spin,
        black_hole.velocity, black_hole.coordinates);
  }
};

std::array<double, 3> random_direction(const gsl::not_null<std::mt19937*> gen) {
  std::normal_distribution<double> dist(0., 1.);
  std::array<double, 3> result{{dist(*gen), dist(*gen), dist(*gen)}};
  return result / magnitude(result);
}

// A rotation matrix from three random Euler-like angles
std::array<std::array<double, 3>, 3> random_rotation(
    const gsl::not_null<std::mt19937*> gen) {
  const auto e0 = random_direction(gen);
  auto e1 = random_direction(gen);
  e1 = e1 - dot(e0, e1) * e0;
  e1 = e1 / magnitude(e1);
  const auto e2 = cross(e0, e1);
  return {{e0, e1, e2}};
}

std::array<double, 3> apply(const std::array<std::array<double, 3>, 3>& q,
                            const std::array<double, 3>& w) {
  return {{dot(q[0], w), dot(q[1], w), dot(q[2], w)}};
}

tnsr::I<DataVector, 3> apply(const std::array<std::array<double, 3>, 3>& q,
                             const tnsr::I<DataVector, 3>& w) {
  tnsr::I<DataVector, 3> result{get<0>(w).size()};
  for (size_t i = 0; i < 3; ++i) {
    result.get(i) = gsl::at(q, i)[0] * get<0>(w) +
                    gsl::at(q, i)[1] * get<1>(w) + gsl::at(q, i)[2] * get<2>(w);
  }
  return result;
}

// Lab coordinates of points near the horizon, in a shell around the
// contracted horizon (|X| within [0.8, 1.2] r_+ of the rest-frame position)
tnsr::I<DataVector, 3> points_near_horizon(
    const gsl::not_null<std::mt19937*> gen, const BlackHole& bh,
    const size_t num_points) {
  std::uniform_real_distribution<double> radius_dist(0.8 * bh.r_plus(),
                                                     1.2 * bh.r_plus());
  const auto inverse_contraction =
      sr::inverse_lorentz_contraction_matrix(bh.velocity);
  tnsr::I<DataVector, 3> x{num_points};
  for (size_t p = 0; p < num_points; ++p) {
    const auto rest_frame_x = radius_dist(*gen) * random_direction(gen);
    for (size_t i = 0; i < 3; ++i) {
      x.get(i)[p] = 0.;
      for (size_t j = 0; j < 3; ++j) {
        x.get(i)[p] += inverse_contraction.get(i, j) * gsl::at(rest_frame_x, j);
      }
    }
  }
  return x;
}

std::vector<BlackHole> black_holes(const gsl::not_null<std::mt19937*> gen) {
  std::vector<BlackHole> result{};
  for (const double chi : {0., 0.5, 0.99}) {
    for (const double speed : {0., 0.3, 0.8}) {
      result.push_back({1.3, chi * random_direction(gen),
                        speed * random_direction(gen),
                        HorizonCoordinates::KerrSchild});
    }
    result.push_back({0.7,
                      chi * random_direction(gen),
                      {{0., 0., 0.}},
                      HorizonCoordinates::SphericalKerrSchild});
  }
  return result;
}

// Comparison with the Python implementation
void test_python_reference(const gsl::not_null<std::mt19937*> gen) {
  pypp::SetupLocalPythonEnvironment local_python_env{"PointwiseFunctions/Xcts"};
  const DataVector used_for_size{5};
  for (const double chi : {0., 0.5, 0.99}) {
    for (const double speed : {0., 0.5}) {
      for (const auto coordinates : {HorizonCoordinates::KerrSchild,
                                     HorizonCoordinates::SphericalKerrSchild}) {
        if (coordinates == HorizonCoordinates::SphericalKerrSchild and
            speed > 0.) {
          continue;
        }
        const BlackHole bh{1., chi * random_direction(gen),
                           speed * random_direction(gen), coordinates};
        const std::string suffix =
            coordinates == HorizonCoordinates::KerrSchild ? "ks" : "sks";
        CAPTURE(chi);
        CAPTURE(bh.velocity);
        CAPTURE(coordinates);
        // The random range [-1.5 M, 1.5 M] with |v| <= 0.5 ensures d > 0
        pypp::check_with_random_values<1>(
            &GeneratorsWrapper::evaluate<DataVector>, GeneratorsWrapper{bh},
            "HorizonConformalRotation", "horizon_rotation_generators_" + suffix,
            {{{-1.5, 1.5}}},
            std::make_tuple(bh.mass, bh.dimensionless_spin, bh.velocity),
            used_for_size);
        pypp::check_with_random_values<1>(
            &GeneratorsWrapper::evaluate<double>, GeneratorsWrapper{bh},
            "HorizonConformalRotation", "horizon_rotation_generators_" + suffix,
            {{{-1.5, 1.5}}},
            std::make_tuple(bh.mass, bh.dimensionless_spin, bh.velocity), 0.);
        const auto rotation = 0.3 * random_direction(gen);
        pypp::check_with_random_values<1>(
            &ConformalRotationWrapper::evaluate<DataVector>,
            ConformalRotationWrapper{bh, rotation}, "HorizonConformalRotation",
            "horizon_conformal_rotation_" + suffix, {{{-1.5, 1.5}}},
            std::make_tuple(rotation, bh.mass, bh.dimensionless_spin,
                            bh.velocity),
            used_for_size);
      }
    }
  }
}

// Identities that need no derivatives
void test_identities(const gsl::not_null<std::mt19937*> gen) {
  Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.);
  for (const auto& bh : black_holes(gen)) {
    CAPTURE(bh.dimensionless_spin);
    CAPTURE(bh.velocity);
    CAPTURE(bh.coordinates);
    const auto x = points_near_horizon(gen, bh, 50);
    const auto generators = bh.generators(x);
    const auto s = bh.spin_direction();
    const auto contraction = sr::lorentz_contraction_matrix(bh.velocity);
    const auto inverse_contraction =
        sr::inverse_lorentz_contraction_matrix(bh.velocity);
    const double a = bh.a();
    for (size_t p = 0; p < get<0>(x).size(); ++p) {
      std::array<double, 3> lab_x{};
      std::array<double, 3> rest_frame_x{};
      for (size_t i = 0; i < 3; ++i) {
        gsl::at(lab_x, i) = x.get(i)[p];
      }
      for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
          gsl::at(rest_frame_x, i) += contraction.get(i, j) * gsl::at(lab_x, j);
        }
      }
      const auto column = [&generators, &p](const size_t j) {
        return std::array<double, 3>{{generators.get(0, j)[p],
                                      generators.get(1, j)[p],
                                      generators.get(2, j)[p]}};
      };
      const auto contract = [&column](const std::array<double, 3>& omega) {
        return omega[0] * column(0) + omega[1] * column(1) +
               omega[2] * column(2);
      };
      const auto apply_inverse_contraction =
          [&inverse_contraction](const std::array<double, 3>& w) {
            std::array<double, 3> result{};
            for (size_t i = 0; i < 3; ++i) {
              for (size_t j = 0; j < 3; ++j) {
                gsl::at(result, i) +=
                    inverse_contraction.get(i, j) * gsl::at(w, j);
              }
            }
            return result;
          };
      // Killing combination: L s = Lambda^-1 (s x X) / (1 + Omega_H v.(s x X))
      const auto y = cross(s, rest_frame_x);
      const auto killing = apply_inverse_contraction(y) /
                           (1. + bh.omega_h() * dot(bh.velocity, y));
      CHECK_ITERABLE_CUSTOM_APPROX(contract(s), killing, custom_approx);
      // Tangency to the contracted surfaces of constant Kerr-Schild radius,
      // whose normal one-form is Lambda (r^2 X + a^2 (s.X) s)
      double r_squared = dot(rest_frame_x, rest_frame_x);
      if (bh.coordinates == HorizonCoordinates::KerrSchild) {
        const double q = r_squared - square(a);
        r_squared =
            0.5 * (q + sqrt(square(q) +
                            4. * square(a) * square(dot(s, rest_frame_x))));
      }
      const std::array<double, 3> normal =
          r_squared * rest_frame_x +
          (bh.coordinates == HorizonCoordinates::KerrSchild
               ? square(a) * dot(s, rest_frame_x)
               : 0.) *
              s;
      std::array<double, 3> lab_normal{};
      for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
          gsl::at(lab_normal, i) += contraction.get(j, i) * gsl::at(normal, j);
        }
      }
      for (size_t j = 0; j < 3; ++j) {
        const double column_magnitude = magnitude(column(j));
        if (column_magnitude > 0.) {
          CHECK(dot(lab_normal, column(j)) /
                    (magnitude(lab_normal) * column_magnitude) ==
                custom_approx(0.));
        }
      }
      // Limits for a = 0: Lambda^-1 (Omega x Lambda r), and Omega x r at rest
      if (a == 0.) {
        const auto omega = random_direction(gen);
        CHECK_ITERABLE_CUSTOM_APPROX(
            contract(omega),
            apply_inverse_contraction(cross(omega, rest_frame_x)),
            custom_approx);
        if (dot(bh.velocity, bh.velocity) == 0.) {
          CHECK_ITERABLE_CUSTOM_APPROX(contract(omega), cross(omega, lab_x),
                                       custom_approx);
        }
      }
      // Rotation term for the Kerr value of the rotation parameters equals the
      // boosted rotation of the generators, Lambda^-1 [Omega x Lambda r]
      // / (gamma (1 - v.(Omega x r))), with Omega = -Omega_H s
      if (bh.coordinates == HorizonCoordinates::KerrSchild) {
        const auto omega_kerr = -bh.omega_h() * s;
        const auto rotation_term = Xcts::horizon_conformal_rotation(
            tnsr::I<double, 3>{lab_x}, omega_kerr, bh.mass,
            bh.dimensionless_spin, bh.velocity, bh.coordinates);
        const auto expected =
            apply_inverse_contraction(cross(omega_kerr, rest_frame_x)) /
            (bh.lorentz_factor() *
             (1. - dot(bh.velocity, cross(omega_kerr, lab_x))));
        CHECK_ITERABLE_CUSTOM_APPROX(
            (std::array<double, 3>{{get<0>(rotation_term),
                                    get<1>(rotation_term),
                                    get<2>(rotation_term)}}),
            expected, custom_approx);
      }
    }
    // Rotation term is gamma^-1 L Omega
    const auto omega = random_direction(gen);
    const auto rotation_term = Xcts::horizon_conformal_rotation(
        x, omega, bh.mass, bh.dimensionless_spin, bh.velocity, bh.coordinates);
    for (size_t i = 0; i < 3; ++i) {
      const DataVector expected =
          (generators.get(i, 0) * omega[0] + generators.get(i, 1) * omega[1] +
           generators.get(i, 2) * omega[2]) /
          bh.lorentz_factor();
      CHECK_ITERABLE_CUSTOM_APPROX(rotation_term.get(i), expected,
                                   custom_approx);
    }
  }
}

// L(Q r; Q chi, Q v) = Q L(r; chi, v) Q^T
void test_rotation_covariance(const gsl::not_null<std::mt19937*> gen) {
  Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.);
  const auto q = random_rotation(gen);
  for (const auto& bh : black_holes(gen)) {
    CAPTURE(bh.dimensionless_spin);
    CAPTURE(bh.velocity);
    const auto x = points_near_horizon(gen, bh, 20);
    const auto generators = bh.generators(x);
    const BlackHole rotated_bh{bh.mass, apply(q, bh.dimensionless_spin),
                               apply(q, bh.velocity), bh.coordinates};
    const auto rotated_generators = rotated_bh.generators(apply(q, x));
    for (size_t i = 0; i < 3; ++i) {
      for (size_t j = 0; j < 3; ++j) {
        DataVector expected{get<0>(x).size(), 0.};
        for (size_t k = 0; k < 3; ++k) {
          for (size_t l = 0; l < 3; ++l) {
            expected += gsl::at(gsl::at(q, i), k) * generators.get(k, l) *
                        gsl::at(gsl::at(q, j), l);
          }
        }
        CHECK_ITERABLE_CUSTOM_APPROX(rotated_generators.get(i, j), expected,
                                     custom_approx);
      }
    }
  }
}

// Points exactly on the spin axis give finite values, equal to the limit
void test_axis(const gsl::not_null<std::mt19937*> gen) {
  Approx custom_approx = Approx::custom().epsilon(1.e-6).scale(1.);
  for (const auto& bh : black_holes(gen)) {
    CAPTURE(bh.dimensionless_spin);
    CAPTURE(bh.velocity);
    const auto inverse_contraction =
        sr::inverse_lorentz_contraction_matrix(bh.velocity);
    for (const double sign : {1., -1.}) {
      // On the axis the Kerr-Schild radius is |X|
      const auto rest_frame_x = sign * bh.r_plus() * bh.spin_direction();
      tnsr::I<DataVector, 3> x{2};
      for (size_t i = 0; i < 3; ++i) {
        x.get(i) = 0.;
        for (size_t j = 0; j < 3; ++j) {
          x.get(i) += inverse_contraction.get(i, j) * gsl::at(rest_frame_x, j);
        }
      }
      // The second point is displaced from the axis by 1e-8
      const auto offset = 1.e-8 * random_direction(gen);
      for (size_t i = 0; i < 3; ++i) {
        x.get(i)[1] += gsl::at(offset, i);
      }
      const auto generators = bh.generators(x);
      for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
          CHECK(std::isfinite(generators.get(i, j)[0]));
          CHECK(generators.get(i, j)[0] ==
                custom_approx(generators.get(i, j)[1]));
        }
      }
    }
  }
}

// [L_i, L_j] = -eps_ijk L_k, with spectral derivatives on a cube near the
// horizon. This tests the derivatives of every term.
void test_algebra(const gsl::not_null<std::mt19937*> gen) {
  const Mesh<3> mesh{14, Spectral::Basis::Legendre,
                     Spectral::Quadrature::GaussLobatto};
  const auto logical_coords = logical_coordinates(mesh);
  const double half_width = 0.15;
  InverseJacobian<DataVector, 3, Frame::ElementLogical, Frame::Inertial>
      inv_jacobian{mesh.number_of_grid_points(), 0.};
  for (size_t d = 0; d < 3; ++d) {
    inv_jacobian.get(d, d) = 1. / half_width;
  }
  for (const auto& bh : black_holes(gen)) {
    CAPTURE(bh.dimensionless_spin);
    CAPTURE(bh.velocity);
    CAPTURE(bh.coordinates);
    // Cubes centered on the contracted horizon: one near the equator of the
    // rest frame and one on the spin axis
    const auto inverse_contraction =
        sr::inverse_lorentz_contraction_matrix(bh.velocity);
    const auto s = bh.spin_direction();
    auto equatorial = cross(s, random_direction(gen));
    equatorial = equatorial / magnitude(equatorial);
    for (const auto& direction : {equatorial, s}) {
      // Rest-frame radius sqrt(r_+^2 + a^2) at the equator and r_+ on the axis
      const double radius = direction == s
                                ? bh.r_plus()
                                : sqrt(square(bh.r_plus()) + square(bh.a()));
      std::array<double, 3> center{};
      for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
          gsl::at(center, i) +=
              inverse_contraction.get(i, j) * radius * gsl::at(direction, j);
        }
      }
      tnsr::I<DataVector, 3> x{mesh.number_of_grid_points()};
      for (size_t i = 0; i < 3; ++i) {
        x.get(i) = gsl::at(center, i) + half_width * logical_coords.get(i);
      }
      const auto generators = bh.generators(x);
      const auto deriv_generators =
          partial_derivative(generators, mesh, inv_jacobian);
      // [L_i, L_j]^k = L_i^l d_l L_j^k - L_j^l d_l L_i^k
      double max_residual = 0.;
      double max_generator = 0.;
      for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
          for (size_t k = 0; k < 3; ++k) {
            max_generator =
                std::max(max_generator, max(abs(generators.get(k, i))));
            DataVector residual{mesh.number_of_grid_points(), 0.};
            for (size_t l = 0; l < 3; ++l) {
              residual += generators.get(l, i) * deriv_generators.get(l, k, j) -
                          generators.get(l, j) * deriv_generators.get(l, k, i);
            }
            // + eps_ijm L_m^k
            for (size_t m = 0; m < 3; ++m) {
              const double eps =
                  0.5 * (static_cast<double>(i) - static_cast<double>(j)) *
                  (static_cast<double>(j) - static_cast<double>(m)) *
                  (static_cast<double>(m) - static_cast<double>(i));
              if (eps != 0.) {
                residual += eps * generators.get(k, m);
              }
            }
            max_residual = std::max(max_residual, max(abs(residual)));
          }
        }
      }
      CAPTURE(max_residual);
      CHECK(max_residual < 1.e-8 * max_generator);
    }
  }
}

// The contracted horizon of a boosted Kerr-Schild black hole as a
// Strahlkorper: the rest-frame horizon X^T A X = 1 with
// A = (1 - s s^T) / rho_0^2 + s s^T / r_+^2 and X = Lambda r, so the radius in
// the direction n is (n^T Lambda A Lambda n)^(-1/2). In SphericalKerrSchild
// coordinates the horizon is the sphere of radius r_+.
ylm::Strahlkorper<Frame::Inertial> horizon_strahlkorper(const BlackHole& bh,
                                                        const size_t l_max) {
  const std::array<double, 3> center{{0., 0., 0.}};
  if (bh.coordinates == HorizonCoordinates::SphericalKerrSchild) {
    return {l_max, l_max, bh.r_plus(), center};
  }
  const ylm::Strahlkorper<Frame::Inertial> sphere{l_max, l_max, 1., center};
  const auto theta_phi = ylm::theta_phi(sphere);
  const auto r_hat = ylm::rhat(theta_phi);
  const auto contraction = sr::lorentz_contraction_matrix(bh.velocity);
  const auto s = bh.spin_direction();
  const double rho0_squared = square(bh.r_plus()) + square(bh.a());
  // Lambda n
  tnsr::I<DataVector, 3> stretched{get<0>(r_hat).size(), 0.};
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      stretched.get(i) += contraction.get(i, j) * r_hat.get(j);
    }
  }
  const DataVector s_dot = s[0] * get<0>(stretched) + s[1] * get<1>(stretched) +
                           s[2] * get<2>(stretched);
  const DataVector quadratic_form =
      (square(get<0>(stretched)) + square(get<1>(stretched)) +
       square(get<2>(stretched)) - square(s_dot)) /
          rho0_squared +
      square(s_dot) / square(bh.r_plus());
  return ylm::Strahlkorper<Frame::Inertial>{l_max, l_max,
                                            1. / sqrt(quadratic_form), center};
}

// Trace-free part of the change of the induced metric along V, relative to
// |h| max|V|, and the relative normal component of V. Returns
// {trace-free residual, full residual, normal component}.
template <typename Solution>
std::array<double, 3> conformal_killing_residuals(
    const Solution& solution, const ylm::Strahlkorper<Frame::Inertial>& surface,
    const tnsr::I<DataVector, 3>& vector) {
  const auto radius = ylm::radius(surface);
  const auto theta_phi = ylm::theta_phi(surface);
  const auto r_hat = ylm::rhat(theta_phi);
  const auto jacobian = ylm::jacobian(theta_phi);
  const auto inv_jacobian = ylm::inv_jacobian(theta_phi);
  const auto tangents = ylm::tangents(surface, radius, r_hat, jacobian);
  const auto normal_one_form = ylm::normal_one_form(
      ylm::cartesian_derivs_of_scalar(radius, surface, radius, inv_jacobian),
      r_hat);
  const auto coords = ylm::cartesian_coords(surface, radius, r_hat);
  const auto vars = solution.variables(
      coords, 0.,
      tmpl::list<gr::Tags::SpatialMetric<DataVector, 3>,
                 typename Solution::template DerivSpatialMetric<DataVector>>{});
  const auto& spatial_metric =
      get<gr::Tags::SpatialMetric<DataVector, 3>>(vars);
  const auto& deriv_spatial_metric =
      get<typename Solution::template DerivSpatialMetric<DataVector>>(vars);
  const size_t num_points = get(radius).size();
  // Tangential derivatives e_A^i d_i V^k
  std::array<std::array<DataVector, 3>, 2> tangential_deriv{};
  for (size_t k = 0; k < 3; ++k) {
    const auto deriv = ylm::cartesian_derivs_of_scalar(
        Scalar<DataVector>{vector.get(k)}, surface, radius, inv_jacobian);
    for (size_t a = 0; a < 2; ++a) {
      gsl::at(gsl::at(tangential_deriv, a), k) = DataVector{num_points, 0.};
      for (size_t i = 0; i < 3; ++i) {
        gsl::at(gsl::at(tangential_deriv, a), k) +=
            tangents.get(i, a) * deriv.get(i);
      }
    }
  }
  // h_AB and K_AB = e_A^i e_B^j V^k d_k g_ij + g_kj e_B^j (e_A.d) V^k
  //                + g_ik e_A^i (e_B.d) V^k
  std::array<std::array<DataVector, 2>, 2> h{};
  std::array<std::array<DataVector, 2>, 2> k_ab{};
  for (size_t a = 0; a < 2; ++a) {
    for (size_t b = 0; b < 2; ++b) {
      gsl::at(gsl::at(h, a), b) = DataVector{num_points, 0.};
      gsl::at(gsl::at(k_ab, a), b) = DataVector{num_points, 0.};
      for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
          gsl::at(gsl::at(h, a), b) += spatial_metric.get(i, j) *
                                       tangents.get(i, a) * tangents.get(j, b);
          for (size_t k = 0; k < 3; ++k) {
            gsl::at(gsl::at(k_ab, a), b) += tangents.get(i, a) *
                                            tangents.get(j, b) * vector.get(k) *
                                            deriv_spatial_metric.get(k, i, j);
          }
        }
      }
      for (size_t k = 0; k < 3; ++k) {
        for (size_t j = 0; j < 3; ++j) {
          gsl::at(gsl::at(k_ab, a), b) +=
              spatial_metric.get(k, j) *
              (tangents.get(j, b) * gsl::at(gsl::at(tangential_deriv, a), k) +
               tangents.get(j, a) * gsl::at(gsl::at(tangential_deriv, b), k));
        }
      }
    }
  }
  // Trace with the inverse of h_AB
  const DataVector det_h = h[0][0] * h[1][1] - square(h[0][1]);
  const DataVector trace = (h[1][1] * k_ab[0][0] - 2. * h[0][1] * k_ab[0][1] +
                            h[0][0] * k_ab[1][1]) /
                           det_h;
  const DataVector scale =
      sqrt(square(h[0][0]) + 2. * square(h[0][1]) + square(h[1][1]));
  double max_vector = 0.;
  for (size_t k = 0; k < 3; ++k) {
    max_vector = std::max(max_vector, max(abs(vector.get(k))));
  }
  double trace_free_residual = 0.;
  double full_residual = 0.;
  for (size_t a = 0; a < 2; ++a) {
    for (size_t b = 0; b < 2; ++b) {
      trace_free_residual =
          std::max(trace_free_residual,
                   max(abs(gsl::at(gsl::at(k_ab, a), b) -
                           0.5 * trace * gsl::at(gsl::at(h, a), b)) /
                       scale));
      full_residual = std::max(full_residual,
                               max(abs(gsl::at(gsl::at(k_ab, a), b)) / scale));
    }
  }
  // Normal component, relative to |s| |V|
  DataVector normal_component{num_points, 0.};
  DataVector normal_magnitude{num_points, 0.};
  for (size_t i = 0; i < 3; ++i) {
    normal_component += normal_one_form.get(i) * vector.get(i);
    normal_magnitude += square(normal_one_form.get(i));
  }
  return {{trace_free_residual / max_vector, full_residual / max_vector,
           max(abs(normal_component) / sqrt(normal_magnitude)) / max_vector}};
}

// Substitute the generators into the conformal Killing equation on the
// horizon, represented by a Strahlkorper
void test_conformal_killing_equation(const gsl::not_null<std::mt19937*> gen) {
  // The residuals converge spectrally with l_max. The strongly contracted
  // horizons (v = 0.8) need more resolution: with l_max = 40 their residuals
  // reach a few 1e-6 for chi = 0.99, depending on the spin and boost
  // directions, and with l_max = 64 they are below the tolerance. All other
  // cases are below 1e-9 with l_max = 40. Vector fields that are not CKVs
  // have residuals of order 0.1-1.
  const double tolerance = 1.e-7;
  for (const auto& bh : black_holes(gen)) {
    const size_t l_max = dot(bh.velocity, bh.velocity) > 0.25 ? 64 : 40;
    CAPTURE(bh.dimensionless_spin);
    CAPTURE(bh.velocity);
    CAPTURE(bh.coordinates);
    const auto surface = horizon_strahlkorper(bh, l_max);
    const auto coords = ylm::cartesian_coords(surface);
    const auto generators = bh.generators(coords);
    const auto check_vector = [&bh,
                               &surface](const tnsr::I<DataVector, 3>& vector) {
      if (bh.coordinates == HorizonCoordinates::KerrSchild) {
        return conformal_killing_residuals(
            gr::Solutions::KerrSchild{
                bh.mass, bh.dimensionless_spin, {{0., 0., 0.}}, bh.velocity},
            surface, vector);
      }
      return conformal_killing_residuals(
          gr::Solutions::SphericalKerrSchild{
              bh.mass, bh.dimensionless_spin, {{0., 0., 0.}}},
          surface, vector);
    };
    const auto column = [&generators](const std::array<double, 3>& omega) {
      tnsr::I<DataVector, 3> result{get<0, 0>(generators).size(), 0.};
      for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
          result.get(i) += generators.get(i, j) * gsl::at(omega, j);
        }
      }
      return result;
    };
    // Each generator and a random combination are CKVs and tangent
    for (const auto& omega :
         {std::array<double, 3>{{1., 0., 0.}},
          std::array<double, 3>{{0., 1., 0.}},
          std::array<double, 3>{{0., 0., 1.}}, random_direction(gen)}) {
      CAPTURE(omega);
      const auto residuals = check_vector(column(omega));
      CAPTURE(residuals);
      CHECK(residuals[0] < tolerance);
      CHECK(residuals[2] < tolerance);
    }
    // The rotation about the spin is a Killing vector
    {
      const auto residuals = check_vector(column(bh.spin_direction()));
      CAPTURE(residuals);
      CHECK(residuals[1] < tolerance);
    }
    // Control: the rigid rotation of the lab coordinates is not a CKV of the
    // boosted horizon or of the spinning horizon, unless it is about the spin
    // and the black hole is at rest
    if (bh.a() > 0. or dot(bh.velocity, bh.velocity) > 0.) {
      const auto omega = cross(bh.spin_direction(), random_direction(gen));
      tnsr::I<DataVector, 3> rigid{get<0>(coords).size()};
      get<0>(rigid) = omega[1] * get<2>(coords) - omega[2] * get<1>(coords);
      get<1>(rigid) = omega[2] * get<0>(coords) - omega[0] * get<2>(coords);
      get<2>(rigid) = omega[0] * get<1>(coords) - omega[1] * get<0>(coords);
      const auto residuals = check_vector(rigid);
      CAPTURE(residuals);
      CHECK(std::max(residuals[0], residuals[2]) > 1.e-3);
    }
  }
}

void test_errors() {
  CHECK_THROWS_WITH(
      Xcts::horizon_rotation_generators(
          tnsr::I<double, 3>{{{1., 0., 0.}}}, 1., {{0., 0., 0.5}},
          {{0.1, 0., 0.}}, HorizonCoordinates::SphericalKerrSchild),
      Catch::Matchers::ContainsSubstring(
          "require a vanishing velocity, because there is no boosted "
          "SphericalKerrSchild solution"));
#ifdef SPECTRE_DEBUG
  CHECK_THROWS_WITH(Xcts::horizon_rotation_generators(
                        tnsr::I<double, 3>{{{1., 0., 0.}}}, 1., {{0., 0., 1.}},
                        {{0., 0., 0.}}, HorizonCoordinates::KerrSchild),
                    Catch::Matchers::ContainsSubstring(
                        "The dimensionless spin must have magnitude below 1"));
  CHECK_THROWS_WITH(Xcts::horizon_rotation_generators(
                        tnsr::I<double, 3>{{{1., 0., 0.}}}, 1., {{0., 0., 0.5}},
                        {{1., 0., 0.}}, HorizonCoordinates::KerrSchild),
                    Catch::Matchers::ContainsSubstring(
                        "The velocity must be slower than light"));
  CHECK_THROWS_WITH(
      Xcts::horizon_rotation_generators(tnsr::I<double, 3>{{{1., 0., 0.}}}, -1.,
                                        {{0., 0., 0.5}}, {{0., 0., 0.}},
                                        HorizonCoordinates::KerrSchild),
      Catch::Matchers::ContainsSubstring("The mass must be positive"));
#endif
}

}  // namespace

// [[TimeOut, 10]]
SPECTRE_TEST_CASE("Unit.PointwiseFunctions.Xcts.HorizonConformalRotation",
                  "[Unit][PointwiseFunctions]") {
  MAKE_GENERATOR(generator);
  CHECK(get_output(HorizonCoordinates::KerrSchild) == "KerrSchild");
  CHECK(get_output(HorizonCoordinates::SphericalKerrSchild) ==
        "SphericalKerrSchild");
  test_python_reference(make_not_null(&generator));
  test_identities(make_not_null(&generator));
  test_rotation_covariance(make_not_null(&generator));
  test_axis(make_not_null(&generator));
  test_algebra(make_not_null(&generator));
  test_conformal_killing_equation(make_not_null(&generator));
  test_errors();
}
