// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "PointwiseFunctions/Xcts/HorizonConformalRotation.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <ostream>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tags/TempTensor.hpp"
#include "DataStructures/TempBuffer.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "PointwiseFunctions/SpecialRelativity/LorentzContractionMatrix.hpp"
#include "Utilities/ConstantExpressions.hpp"
#include "Utilities/ContainerHelpers.hpp"
#include "Utilities/ErrorHandling/Assert.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/GenerateInstantiations.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/SetNumberOfGridPoints.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/StdHelpers.hpp"
#include "Utilities/TMPL.hpp"

namespace Xcts {

std::ostream& operator<<(std::ostream& os,
                         const HorizonCoordinates coordinates) {
  switch (coordinates) {
    case HorizonCoordinates::KerrSchild:
      return os << "KerrSchild";
    case HorizonCoordinates::SphericalKerrSchild:
      return os << "SphericalKerrSchild";
    default:
      ERROR("Missing case for operator<<(HorizonCoordinates).");
  }
}

// The operator<< above hides the one for std::array in this namespace
using ::operator<<;

namespace {
double min_value(const double value) { return value; }
double min_value(const DataVector& value) { return min(value); }

// The matrix [s]_x of the map w -> s x w
std::array<std::array<double, 3>, 3> cross_product_matrix(
    const std::array<double, 3>& s) {
  return {{{{0., -s[2], s[1]}}, {{s[2], 0., -s[0]}}, {{-s[1], s[0], 0.}}}};
}
}  // namespace

template <typename DataType>
void horizon_rotation_generators(
    const gsl::not_null<tnsr::Ij<DataType, 3>*> generators,
    const tnsr::I<DataType, 3>& centered_coords, const double mass,
    const std::array<double, 3>& dimensionless_spin,
    const std::array<double, 3>& velocity,
    const HorizonCoordinates coordinates) {
  const double chi = magnitude(dimensionless_spin);
  const double velocity_squared =
      square(velocity[0]) + square(velocity[1]) + square(velocity[2]);
  ASSERT(mass > 0., "The mass must be positive, but it is " << mass << ".");
  ASSERT(chi < 1.,
         "The dimensionless spin must have magnitude below 1, but it "
         "is "
             << dimensionless_spin << " with magnitude " << chi << ".");
  ASSERT(velocity_squared < 1.,
         "The velocity must be slower than light, but it is "
             << velocity << " with magnitude " << sqrt(velocity_squared)
             << ".");
  const bool is_boosted = velocity_squared > 0.;
  if (coordinates == HorizonCoordinates::SphericalKerrSchild and is_boosted) {
    ERROR(
        "The horizon rotation generators in SphericalKerrSchild coordinates "
        "require a vanishing velocity, because there is no boosted "
        "SphericalKerrSchild solution, but the velocity is "
        << velocity << ". Use KerrSchild coordinates for a moving black hole.");
  }

  // Constants of the horizon
  const double a = chi * mass;
  const std::array<double, 3> s =
      chi > 0. ? dimensionless_spin / chi : std::array<double, 3>{{0., 0., 1.}};
  const double r_plus = mass + sqrt(square(mass) - square(a));
  const double rho0_squared = square(r_plus) + square(a);
  const double c = square(a) / rho0_squared;
  const double omega_h = a / rho0_squared;
  const auto s_cross = cross_product_matrix(s);

  const size_t num_points = get_size(get<0>(centered_coords));
  set_number_of_grid_points(generators, num_points);
  TempBuffer<tmpl::list<
      ::Tags::TempI<0, 3, Frame::Inertial, DataType>,
      ::Tags::TempI<1, 3, Frame::Inertial, DataType>,
      ::Tags::TempI<2, 3, Frame::Inertial, DataType>,
      ::Tags::TempScalar<3, DataType>, ::Tags::TempScalar<4, DataType>,
      ::Tags::TempScalar<5, DataType>, ::Tags::TempScalar<6, DataType>,
      ::Tags::TempScalar<7, DataType>, ::Tags::TempScalar<8, DataType>,
      ::Tags::TempScalar<9, DataType>, ::Tags::TempScalar<10, DataType>,
      ::Tags::TempIj<11, 3, Frame::Inertial, DataType>>>
      buffer{num_points};
  auto& rest_frame_x =
      get<::Tags::TempI<0, 3, Frame::Inertial, DataType>>(buffer);
  auto& y = get<::Tags::TempI<1, 3, Frame::Inertial, DataType>>(buffer);
  auto& x_perp = get<::Tags::TempI<2, 3, Frame::Inertial, DataType>>(buffer);
  auto& s_dot_x = get(get<::Tags::TempScalar<3, DataType>>(buffer));
  auto& radius = get(get<::Tags::TempScalar<4, DataType>>(buffer));
  auto& embedding_radius = get(get<::Tags::TempScalar<5, DataType>>(buffer));
  auto& u = get(get<::Tags::TempScalar<6, DataType>>(buffer));
  auto& cosh_cu = get(get<::Tags::TempScalar<7, DataType>>(buffer));
  auto& sinh_cu = get(get<::Tags::TempScalar<8, DataType>>(buffer));
  auto& sigma = get(get<::Tags::TempScalar<9, DataType>>(buffer));
  auto& scratch = get(get<::Tags::TempScalar<10, DataType>>(buffer));
  auto& matrix = get<::Tags::TempIj<11, 3, Frame::Inertial, DataType>>(buffer);

  // Rest-frame position X = Lambda r
  if (is_boosted) {
    const auto contraction_matrix = sr::lorentz_contraction_matrix(velocity);
    for (size_t i = 0; i < 3; ++i) {
      rest_frame_x.get(i) =
          contraction_matrix.get(i, 0) * get<0>(centered_coords) +
          contraction_matrix.get(i, 1) * get<1>(centered_coords) +
          contraction_matrix.get(i, 2) * get<2>(centered_coords);
    }
  } else {
    for (size_t i = 0; i < 3; ++i) {
      rest_frame_x.get(i) = centered_coords.get(i);
    }
  }
  // s . X, Y = s x X and X_perp = X - (s . X) s
  s_dot_x = s[0] * get<0>(rest_frame_x) + s[1] * get<1>(rest_frame_x) +
            s[2] * get<2>(rest_frame_x);
  get<0>(y) = s[1] * get<2>(rest_frame_x) - s[2] * get<1>(rest_frame_x);
  get<1>(y) = s[2] * get<0>(rest_frame_x) - s[0] * get<2>(rest_frame_x);
  get<2>(y) = s[0] * get<1>(rest_frame_x) - s[1] * get<0>(rest_frame_x);
  for (size_t i = 0; i < 3; ++i) {
    x_perp.get(i) = rest_frame_x.get(i) - gsl::at(s, i) * s_dot_x;
  }

  // Kerr-Schild radius r and embedding radius R
  scratch = square(get<0>(rest_frame_x)) + square(get<1>(rest_frame_x)) +
            square(get<2>(rest_frame_x));
  if (coordinates == HorizonCoordinates::KerrSchild) {
    scratch -= square(a);
    radius = sqrt(0.5 * (scratch + sqrt(square(scratch) +
                                        4. * square(a) * square(s_dot_x))));
    embedding_radius = sqrt(square(radius) + square(a));
  } else {
    radius = sqrt(scratch);
    embedding_radius = radius;
  }
  ASSERT(min_value(radius) > 0.,
         "The horizon rotation generators are singular at the center of the "
         "black hole, but a point has Kerr-Schild radius "
             << min_value(radius) << ".");

  // Functions of u = cos(theta)
  u = s_dot_x / radius;
  cosh_cu = cosh(c * u);
  sinh_cu = sinh(c * u);
  sigma = square(r_plus) + square(a) * square(u);
  // Reuse the buffers: cosh_cu -> k_1 = R (u F + C) / 2,
  // sinh_cu -> k_2 = G_0 / (2 R), sigma -> k_3 = F r / R, where
  // F = rho_0^2 D / Sigma, D = cosh(cu) - u sinh(cu), C = u cosh(cu) - sinh(cu)
  // and G_0 = (a^2 u cosh(cu) + r_+^2 sinh(cu)) / Sigma.
  scratch = rho0_squared * (cosh_cu - u * sinh_cu) / sigma;  // F
  sigma = 0.5 * (square(a) * u * cosh_cu + square(r_plus) * sinh_cu) /
          (sigma * embedding_radius);  // k_2
  cosh_cu =
      0.5 * embedding_radius * (u * scratch + u * cosh_cu - sinh_cu);  // k_1
  sinh_cu = scratch * radius / embedding_radius;                       // k_3
  const auto& k1 = cosh_cu;
  const auto& k2 = sigma;
  const auto& k3 = sinh_cu;

  // Static generators
  // L0 = Y s^T - k_1 [s]_x + k_2 (X_perp Y^T + Y X_perp^T) - k_3 s Y^T
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      generators->get(i, j) =
          gsl::at(s, j) * y.get(i) +
          k2 * (x_perp.get(i) * y.get(j) + y.get(i) * x_perp.get(j)) -
          gsl::at(s, i) * k3 * y.get(j);
      if (gsl::at(gsl::at(s_cross, i), j) != 0.) {
        generators->get(i, j) -= gsl::at(gsl::at(s_cross, i), j) * k1;
      }
    }
  }
  if (not is_boosted) {
    return;
  }

  // Generator relabeling: M = L0 R_{-alpha} with alpha = Omega_H v . X, where
  // R_{-alpha} = s s^T + cos(alpha) (1 - s s^T) - sin(alpha) [s]_x, so
  // M = (1 - cos(alpha)) (L0 s) s^T + cos(alpha) L0 - sin(alpha) L0 [s]_x.
  // Use the buffers: x_perp -> L0 s, u -> cos(alpha), scratch -> sin(alpha)
  for (size_t i = 0; i < 3; ++i) {
    x_perp.get(i) = generators->get(i, 0) * s[0] +
                    generators->get(i, 1) * s[1] + generators->get(i, 2) * s[2];
  }
  scratch = omega_h * (velocity[0] * get<0>(rest_frame_x) +
                       velocity[1] * get<1>(rest_frame_x) +
                       velocity[2] * get<2>(rest_frame_x));
  u = cos(scratch);
  scratch = sin(scratch);
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      matrix.get(i, j) =
          (1. - u) * x_perp.get(i) * gsl::at(s, j) + u * generators->get(i, j);
      for (size_t k = 0; k < 3; ++k) {
        if (gsl::at(gsl::at(s_cross, k), j) != 0.) {
          matrix.get(i, j) -=
              scratch * generators->get(i, k) * gsl::at(gsl::at(s_cross, k), j);
        }
      }
    }
  }

  // Relativity of simultaneity: M -> (1 - Omega_H Y v^T / d) M with
  // d = 1 + Omega_H v . Y. Use the buffers: u -> Omega_H / d, scratch -> v^T M
  u = 1. + omega_h * (velocity[0] * get<0>(y) + velocity[1] * get<1>(y) +
                      velocity[2] * get<2>(y));
  ASSERT(min_value(u) > 0.,
         "The horizon rotation generators require d = 1 + Omega_H v . (s x X) "
         "> 0, but it is "
             << min_value(u) << " at a point. This holds near the horizon.");
  u = omega_h / u;
  for (size_t j = 0; j < 3; ++j) {
    scratch = velocity[0] * matrix.get(0, j) + velocity[1] * matrix.get(1, j) +
              velocity[2] * matrix.get(2, j);
    for (size_t i = 0; i < 3; ++i) {
      matrix.get(i, j) -= u * y.get(i) * scratch;
    }
  }

  // Lorentz contraction: L = Lambda^{-1} M
  const auto inverse_contraction_matrix =
      sr::inverse_lorentz_contraction_matrix(velocity);
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      generators->get(i, j) =
          inverse_contraction_matrix.get(i, 0) * matrix.get(0, j) +
          inverse_contraction_matrix.get(i, 1) * matrix.get(1, j) +
          inverse_contraction_matrix.get(i, 2) * matrix.get(2, j);
    }
  }
}

template <typename DataType>
tnsr::Ij<DataType, 3> horizon_rotation_generators(
    const tnsr::I<DataType, 3>& centered_coords, const double mass,
    const std::array<double, 3>& dimensionless_spin,
    const std::array<double, 3>& velocity,
    const HorizonCoordinates coordinates) {
  tnsr::Ij<DataType, 3> generators{get_size(get<0>(centered_coords))};
  horizon_rotation_generators(make_not_null(&generators), centered_coords, mass,
                              dimensionless_spin, velocity, coordinates);
  return generators;
}

template <typename DataType>
void horizon_conformal_rotation(
    const gsl::not_null<tnsr::I<DataType, 3>*> rotation_term,
    const tnsr::I<DataType, 3>& centered_coords,
    const std::array<double, 3>& rotation, const double mass,
    const std::array<double, 3>& dimensionless_spin,
    const std::array<double, 3>& velocity,
    const HorizonCoordinates coordinates) {
  const size_t num_points = get_size(get<0>(centered_coords));
  set_number_of_grid_points(rotation_term, num_points);
  TempBuffer<tmpl::list<::Tags::TempIj<0, 3, Frame::Inertial, DataType>>>
      buffer{num_points};
  auto& generators =
      get<::Tags::TempIj<0, 3, Frame::Inertial, DataType>>(buffer);
  horizon_rotation_generators(make_not_null(&generators), centered_coords, mass,
                              dimensionless_spin, velocity, coordinates);
  // Rates per coordinate time: divide by the Lorentz factor
  const double inverse_lorentz_factor = sqrt(
      1. - square(velocity[0]) - square(velocity[1]) - square(velocity[2]));
  for (size_t i = 0; i < 3; ++i) {
    rotation_term->get(i) =
        inverse_lorentz_factor * (generators.get(i, 0) * rotation[0] +
                                  generators.get(i, 1) * rotation[1] +
                                  generators.get(i, 2) * rotation[2]);
  }
}

template <typename DataType>
tnsr::I<DataType, 3> horizon_conformal_rotation(
    const tnsr::I<DataType, 3>& centered_coords,
    const std::array<double, 3>& rotation, const double mass,
    const std::array<double, 3>& dimensionless_spin,
    const std::array<double, 3>& velocity,
    const HorizonCoordinates coordinates) {
  tnsr::I<DataType, 3> rotation_term{get_size(get<0>(centered_coords))};
  horizon_conformal_rotation(make_not_null(&rotation_term), centered_coords,
                             rotation, mass, dimensionless_spin, velocity,
                             coordinates);
  return rotation_term;
}

#define DTYPE(data) BOOST_PP_TUPLE_ELEM(0, data)

#define INSTANTIATE(_, data)                                             \
  template void horizon_rotation_generators(                             \
      const gsl::not_null<tnsr::Ij<DTYPE(data), 3>*> generators,         \
      const tnsr::I<DTYPE(data), 3>& centered_coords, const double mass, \
      const std::array<double, 3>& dimensionless_spin,                   \
      const std::array<double, 3>& velocity,                             \
      const HorizonCoordinates coordinates);                             \
  template tnsr::Ij<DTYPE(data), 3> horizon_rotation_generators(         \
      const tnsr::I<DTYPE(data), 3>& centered_coords, const double mass, \
      const std::array<double, 3>& dimensionless_spin,                   \
      const std::array<double, 3>& velocity,                             \
      const HorizonCoordinates coordinates);                             \
  template void horizon_conformal_rotation(                              \
      const gsl::not_null<tnsr::I<DTYPE(data), 3>*> rotation_term,       \
      const tnsr::I<DTYPE(data), 3>& centered_coords,                    \
      const std::array<double, 3>& rotation, const double mass,          \
      const std::array<double, 3>& dimensionless_spin,                   \
      const std::array<double, 3>& velocity,                             \
      const HorizonCoordinates coordinates);                             \
  template tnsr::I<DTYPE(data), 3> horizon_conformal_rotation(           \
      const tnsr::I<DTYPE(data), 3>& centered_coords,                    \
      const std::array<double, 3>& rotation, const double mass,          \
      const std::array<double, 3>& dimensionless_spin,                   \
      const std::array<double, 3>& velocity,                             \
      const HorizonCoordinates coordinates);

GENERATE_INSTANTIATIONS(INSTANTIATE, (double, DataVector))

#undef DTYPE
#undef INSTANTIATE

}  // namespace Xcts
