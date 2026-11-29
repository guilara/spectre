// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "DataStructures/DataBox/DataBox.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Tensor/EagerMath/Magnitude.hpp"
#include "DataStructures/Tensor/Slice.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "Domain/CoordinateMaps/CoordinateMap.hpp"
#include "Domain/CoordinateMaps/CoordinateMap.tpp"
#include "Domain/CoordinateMaps/KerrHorizonConforming.hpp"
#include "Domain/CoordinateMaps/Wedge.hpp"
#include "Domain/FaceNormal.hpp"
#include "Domain/Structure/Direction.hpp"
#include "Domain/Structure/DirectionMap.hpp"
#include "Domain/Structure/IndexToSliceAt.hpp"
#include "Domain/Tags.hpp"
#include "Domain/Tags/Faces.hpp"
#include "Elliptic/BoundaryConditions/ApplyBoundaryCondition.hpp"
#include "Elliptic/BoundaryConditions/BoundaryCondition.hpp"
#include "Elliptic/BoundaryConditions/BoundaryConditionType.hpp"
#include "Elliptic/Systems/Xcts/BoundaryConditions/ApparentHorizon.hpp"
#include "Framework/CheckWithRandomValues.hpp"
#include "Framework/SetupLocalPythonEnvironment.hpp"
#include "Framework/TestCreation.hpp"
#include "Framework/TestHelpers.hpp"
#include "NumericalAlgorithms/DiscontinuousGalerkin/NormalDotFlux.hpp"
#include "NumericalAlgorithms/LinearOperators/PartialDerivatives.hpp"
#include "NumericalAlgorithms/Spectral/LogicalCoordinates.hpp"
#include "Options/Protocols/FactoryCreation.hpp"
#include "PointwiseFunctions/AnalyticData/Xcts/Binary.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/SphericalKerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/Xcts/Factory.hpp"
#include "PointwiseFunctions/AnalyticSolutions/Xcts/Flatness.hpp"
#include "PointwiseFunctions/AnalyticSolutions/Xcts/WrappedGr.hpp"
#include "PointwiseFunctions/GeneralRelativity/KerrHorizon.hpp"
#include "PointwiseFunctions/InitialDataUtilities/InitialGuess.hpp"
#include "PointwiseFunctions/SpecialRelativity/LorentzContractionMatrix.hpp"
#include "PointwiseFunctions/Xcts/HorizonConformalRotation.hpp"
#include "Utilities/GetOutput.hpp"
#include "Utilities/ProtocolHelpers.hpp"
#include "Utilities/Serialization/RegisterDerivedClassesWithCharm.hpp"
#include "Utilities/Serialization/Serialize.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/TMPL.hpp"

namespace Xcts::BoundaryConditions {

namespace {

using KerrSchild = Xcts::Solutions::WrappedGr<gr::Solutions::KerrSchild>;

// Make a metric approximately Riemannian
void make_metric_riemannian(
    const gsl::not_null<tnsr::II<DataVector, 3>*> inv_conformal_metric) {
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < i; ++j) {
      inv_conformal_metric->get(i, j) *= 1.e-2;
    }
    inv_conformal_metric->get(i, i) = abs(inv_conformal_metric->get(i, i));
  }
}

// Generate a face normal pretending the surface is a coordinate sphere
std::tuple<tnsr::i<DataVector, 3>, tnsr::ij<DataVector, 3>, Scalar<DataVector>>
make_spherical_face_normal(
    tnsr::I<DataVector, 3> x, const std::array<double, 3>& center,
    const tnsr::II<DataVector, 3>& inv_conformal_metric) {
  for (size_t d = 0; d < 3; ++d) {
    x.get(d) -= gsl::at(center, d);
  }
  Scalar<DataVector> proper_radius{x.begin()->size(), 0.};
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      get(proper_radius) +=
          inv_conformal_metric.get(i, j) * x.get(i) * x.get(j);
    }
  }
  get(proper_radius) = sqrt(get(proper_radius));
  tnsr::i<DataVector, 3> face_normal{x.begin()->size()};
  get<0>(face_normal) = -get<0>(x) / get(proper_radius);
  get<1>(face_normal) = -get<1>(x) / get(proper_radius);
  get<2>(face_normal) = -get<2>(x) / get(proper_radius);
  tnsr::ij<DataVector, 3> deriv_unnormalized_face_normal{x.begin()->size(), 0.};
  get<0, 0>(deriv_unnormalized_face_normal) = -1.;
  get<1, 1>(deriv_unnormalized_face_normal) = -1.;
  get<2, 2>(deriv_unnormalized_face_normal) = -1.;
  return {std::move(face_normal), std::move(deriv_unnormalized_face_normal),
          std::move(proper_radius)};
}
std::tuple<tnsr::i<DataVector, 3>, tnsr::ij<DataVector, 3>, Scalar<DataVector>>
make_spherical_face_normal_flat_cartesian(tnsr::I<DataVector, 3> x,
                                          const std::array<double, 3>& center) {
  for (size_t d = 0; d < 3; ++d) {
    x.get(d) -= gsl::at(center, d);
  }
  Scalar<DataVector> euclidean_radius = magnitude(x);
  tnsr::i<DataVector, 3> face_normal{x.begin()->size()};
  get<0>(face_normal) = -get<0>(x) / get(euclidean_radius);
  get<1>(face_normal) = -get<1>(x) / get(euclidean_radius);
  get<2>(face_normal) = -get<2>(x) / get(euclidean_radius);
  tnsr::ij<DataVector, 3> deriv_unnormalized_face_normal{x.begin()->size(), 0.};
  get<0, 0>(deriv_unnormalized_face_normal) = -1.;
  get<1, 1>(deriv_unnormalized_face_normal) = -1.;
  get<2, 2>(deriv_unnormalized_face_normal) = -1.;
  return {std::move(face_normal), std::move(deriv_unnormalized_face_normal),
          std::move(euclidean_radius)};
}

template <Xcts::Geometry ConformalGeometry, bool Linearized, typename... Args>
void apply_boundary_condition_impl(
    const gsl::not_null<Scalar<DataVector>*> n_dot_conformal_factor_gradient,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess,
    Scalar<DataVector> conformal_factor,
    Scalar<DataVector> lapse_times_conformal_factor,
    tnsr::I<DataVector, 3> n_dot_longitudinal_shift_excess,
    const std::array<double, 3>& center, const std::array<double, 3>& rotation,
    Args&&... args) {
  const ApparentHorizon<ConformalGeometry> boundary_condition{
      center, rotation, std::nullopt, std::nullopt};
  const auto direction = Direction<3>::lower_xi();
  const auto box = db::create<domain::make_faces_tags<
      3,
      tmpl::conditional_t<
          Linearized,
          typename ApparentHorizon<ConformalGeometry>::argument_tags_linearized,
          typename ApparentHorizon<ConformalGeometry>::argument_tags>,
      tmpl::conditional_t<
          Linearized,
          typename ApparentHorizon<ConformalGeometry>::volume_tags_linearized,
          typename ApparentHorizon<ConformalGeometry>::volume_tags>>>(
      DirectionMap<3, std::decay_t<decltype(args)>>{
          {direction, std::move(args)}}...);
  const size_t num_points = conformal_factor.begin()->size();
  tnsr::i<DataVector, 3> deriv_conformal_factor{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  tnsr::i<DataVector, 3> deriv_lapse_times_conformal_factor{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  tnsr::iJ<DataVector, 3> deriv_shift_excess{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  elliptic::apply_boundary_condition<
      Linearized, void, tmpl::list<ApparentHorizon<ConformalGeometry>>>(
      boundary_condition, box, direction, make_not_null(&conformal_factor),
      make_not_null(&lapse_times_conformal_factor), shift_excess,
      n_dot_conformal_factor_gradient,
      n_dot_lapse_times_conformal_factor_gradient,
      make_not_null(&n_dot_longitudinal_shift_excess), deriv_conformal_factor,
      deriv_lapse_times_conformal_factor, deriv_shift_excess);
}

void apply_boundary_condition(
    const gsl::not_null<Scalar<DataVector>*> n_dot_conformal_factor_gradient,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess,
    const Scalar<DataVector>& conformal_factor_minus_one,
    const Scalar<DataVector>& lapse_times_conformal_factor_minus_one,
    const tnsr::I<DataVector, 3>& n_dot_longitudinal_shift_excess,
    const std::array<double, 3>& center, const std::array<double, 3>& rotation,
    const tnsr::I<DataVector, 3>& x,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::I<DataVector, 3>& shift_background,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background,
    tnsr::II<DataVector, 3> inv_conformal_metric,
    const tnsr::Ijj<DataVector, 3>& conformal_christoffel_second_kind) {
  make_metric_riemannian(make_not_null(&inv_conformal_metric));
  auto [face_normal, deriv_unnormalized_face_normal, face_normal_magnitude] =
      make_spherical_face_normal(x, center, inv_conformal_metric);
  apply_boundary_condition_impl<Xcts::Geometry::Curved, false>(
      n_dot_conformal_factor_gradient,
      n_dot_lapse_times_conformal_factor_gradient, shift_excess,
      conformal_factor_minus_one, lapse_times_conformal_factor_minus_one,
      n_dot_longitudinal_shift_excess, center, rotation, std::move(face_normal),
      std::move(deriv_unnormalized_face_normal),
      std::move(face_normal_magnitude), x, extrinsic_curvature_trace,
      shift_background, longitudinal_shift_background,
      std::move(inv_conformal_metric), conformal_christoffel_second_kind);
}

void apply_boundary_condition_flat_cartesian(
    const gsl::not_null<Scalar<DataVector>*> n_dot_conformal_factor_gradient,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess,
    const Scalar<DataVector>& conformal_factor_minus_one,
    const Scalar<DataVector>& lapse_times_conformal_factor_minus_one,
    const tnsr::I<DataVector, 3>& n_dot_longitudinal_shift_excess,
    const std::array<double, 3>& center, const std::array<double, 3>& rotation,
    const tnsr::I<DataVector, 3>& x,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::I<DataVector, 3>& shift_background,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background) {
  auto [face_normal, deriv_unnormalized_face_normal, face_normal_magnitude] =
      make_spherical_face_normal_flat_cartesian(x, center);
  apply_boundary_condition_impl<Xcts::Geometry::FlatCartesian, false>(
      n_dot_conformal_factor_gradient,
      n_dot_lapse_times_conformal_factor_gradient, shift_excess,
      conformal_factor_minus_one, lapse_times_conformal_factor_minus_one,
      n_dot_longitudinal_shift_excess, center, rotation, std::move(face_normal),
      std::move(deriv_unnormalized_face_normal),
      std::move(face_normal_magnitude), x, extrinsic_curvature_trace,
      shift_background, longitudinal_shift_background);
}

void apply_boundary_condition_linearized(
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_conformal_factor_gradient_correction,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient_correction,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess_correction,
    const Scalar<DataVector>& conformal_factor_correction,
    const Scalar<DataVector>& lapse_times_conformal_factor_correction,
    const tnsr::I<DataVector, 3>& n_dot_longitudinal_shift_excess_correction,
    const std::array<double, 3>& center, const std::array<double, 3>& rotation,
    const tnsr::I<DataVector, 3>& x,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background,
    const Scalar<DataVector>& conformal_factor_minus_one,
    const Scalar<DataVector>& lapse_times_conformal_factor_minus_one,
    const tnsr::I<DataVector, 3>& n_dot_longitudinal_shift_excess,
    tnsr::II<DataVector, 3> inv_conformal_metric,
    const tnsr::Ijj<DataVector, 3>& conformal_christoffel_second_kind) {
  make_metric_riemannian(make_not_null(&inv_conformal_metric));
  auto [face_normal, deriv_unnormalized_face_normal, face_normal_magnitude] =
      make_spherical_face_normal(x, center, inv_conformal_metric);
  apply_boundary_condition_impl<Xcts::Geometry::Curved, true>(
      n_dot_conformal_factor_gradient_correction,
      n_dot_lapse_times_conformal_factor_gradient_correction,
      shift_excess_correction, conformal_factor_correction,
      lapse_times_conformal_factor_correction,
      n_dot_longitudinal_shift_excess_correction, center, rotation,
      std::move(face_normal), std::move(deriv_unnormalized_face_normal),
      std::move(face_normal_magnitude), x, extrinsic_curvature_trace,
      longitudinal_shift_background, conformal_factor_minus_one,
      lapse_times_conformal_factor_minus_one, n_dot_longitudinal_shift_excess,
      std::move(inv_conformal_metric), conformal_christoffel_second_kind);
}

void apply_boundary_condition_linearized_flat_cartesian(
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_conformal_factor_gradient_correction,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient_correction,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess_correction,
    const Scalar<DataVector>& conformal_factor_correction,
    const Scalar<DataVector>& lapse_times_conformal_factor_correction,
    const tnsr::I<DataVector, 3>& n_dot_longitudinal_shift_excess_correction,
    const std::array<double, 3>& center, const std::array<double, 3>& rotation,
    const tnsr::I<DataVector, 3>& x,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background,
    const Scalar<DataVector>& conformal_factor_minus_one,
    const Scalar<DataVector>& lapse_times_conformal_factor_minus_one,
    const tnsr::I<DataVector, 3>& n_dot_longitudinal_shift_excess) {
  auto [face_normal, deriv_unnormalized_face_normal, face_normal_magnitude] =
      make_spherical_face_normal_flat_cartesian(x, center);
  apply_boundary_condition_impl<Xcts::Geometry::FlatCartesian, true>(
      n_dot_conformal_factor_gradient_correction,
      n_dot_lapse_times_conformal_factor_gradient_correction,
      shift_excess_correction, conformal_factor_correction,
      lapse_times_conformal_factor_correction,
      n_dot_longitudinal_shift_excess_correction, center, rotation,
      std::move(face_normal), std::move(deriv_unnormalized_face_normal),
      std::move(face_normal_magnitude), x, extrinsic_curvature_trace,
      longitudinal_shift_background, conformal_factor_minus_one,
      lapse_times_conformal_factor_minus_one, n_dot_longitudinal_shift_excess);
}

struct FactoryMetavars {
  struct factory_creation
      : tt::ConformsTo<Options::protocols::FactoryCreation> {
    using factory_classes = tmpl::map<
        tmpl::pair<elliptic::BoundaryConditions::BoundaryCondition<3>,
                   tmpl::list<ApparentHorizon<Xcts::Geometry::Curved>>>,
        tmpl::pair<elliptic::analytic_data::InitialGuess,
                   tmpl::list<KerrSchild>>>;
  };
};

void test_creation(
    const std::array<double, 3>& center, const std::array<double, 3>& rotation,
    const std::optional<KerrSchild>& solution_for_lapse,
    const std::optional<KerrSchild>& solution_for_negative_expansion,
    const NegativeExpansionShift negative_expansion_shift,
    const std::string& option_string) {
  INFO("Test factory-creation");
  register_factory_classes_with_charm<FactoryMetavars>();
  const auto created = TestHelpers::test_creation<
      std::unique_ptr<elliptic::BoundaryConditions::BoundaryCondition<3>>,
      FactoryMetavars>(option_string);
  const auto serialized = serialize_and_deserialize(created);
  REQUIRE(dynamic_cast<const ApparentHorizon<Xcts::Geometry::Curved>*>(
              serialized.get()) != nullptr);
  const auto& boundary_condition =
      dynamic_cast<const ApparentHorizon<Xcts::Geometry::Curved>&>(*serialized);
  {
    INFO("Properties");
    CHECK(boundary_condition.center() == center);
    CHECK(boundary_condition.rotation() == rotation);
    CHECK(boundary_condition.solution_for_lapse().has_value() ==
          solution_for_lapse.has_value());
    if (solution_for_lapse.has_value()) {
      const auto kerrschild = dynamic_cast<const KerrSchild*>(
          boundary_condition.solution_for_lapse().value().get());
      REQUIRE(kerrschild != nullptr);
      CHECK(*kerrschild == *solution_for_lapse);
    }
    CHECK(boundary_condition.solution_for_negative_expansion().has_value() ==
          solution_for_negative_expansion.has_value());
    if (solution_for_negative_expansion.has_value()) {
      const auto kerrschild = dynamic_cast<const KerrSchild*>(
          boundary_condition.solution_for_negative_expansion().value().get());
      REQUIRE(kerrschild != nullptr);
      CHECK(*kerrschild == *solution_for_negative_expansion);
    }
    CHECK(boundary_condition.negative_expansion_shift() ==
          negative_expansion_shift);
    CHECK(boundary_condition.boundary_condition_types() ==
          std::vector<elliptic::BoundaryConditionType>{
              elliptic::BoundaryConditionType::Neumann,
              solution_for_lapse.has_value()
                  ? elliptic::BoundaryConditionType::Dirichlet
                  : elliptic::BoundaryConditionType::Neumann,
              elliptic::BoundaryConditionType::Dirichlet,
              elliptic::BoundaryConditionType::Dirichlet,
              elliptic::BoundaryConditionType::Dirichlet});
  }
}

void test_with_random_values() {
  INFO("Random-value tests");
  pypp::SetupLocalPythonEnvironment local_python_env(
      "Elliptic/Systems/Xcts/BoundaryConditions/");
  pypp::check_with_random_values<11>(
      &apply_boundary_condition, "ApparentHorizon",
      {"normal_dot_conformal_factor_gradient",
       "normal_dot_lapse_times_conformal_factor_gradient", "shift_excess"},
      {{{-0.5, 0.5},
        {-0.5, 0.5},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.}}},
      DataVector{3});
  pypp::check_with_random_values<9>(
      &apply_boundary_condition_flat_cartesian, "ApparentHorizon",
      {"normal_dot_conformal_factor_gradient_flat_cartesian",
       "normal_dot_lapse_times_conformal_factor_gradient",
       "shift_excess_flat_cartesian"},
      {{{-0.5, 0.5},
        {-0.5, 0.5},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.}}},
      DataVector{3});
  pypp::check_with_random_values<13>(
      &apply_boundary_condition_linearized, "ApparentHorizon",
      {"normal_dot_conformal_factor_gradient_correction",
       "normal_dot_lapse_times_conformal_factor_gradient",
       "shift_excess_correction"},
      {{{-0.5, 0.5},
        {-0.5, 0.5},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-0.5, 0.5},
        {-0.5, 0.5},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.}}},
      DataVector{3});
  pypp::check_with_random_values<11>(
      &apply_boundary_condition_linearized_flat_cartesian, "ApparentHorizon",
      {"normal_dot_conformal_factor_gradient_correction_flat_cartesian",
       "normal_dot_lapse_times_conformal_factor_gradient",
       "shift_excess_correction_flat_cartesian"},
      {{{-0.5, 0.5},
        {-0.5, 0.5},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-1., 1.},
        {-0.5, 0.5},
        {-0.5, 0.5},
        {-1., 1.}}},
      DataVector{3});
}

void test_consistency_with_kerr(
    const bool compute_expansion, const bool superposed_lapse_bc_condition,
    const NegativeExpansionShift negative_expansion_shift) {
  INFO("Consistency with Kerr solution");
  CAPTURE(compute_expansion);
  CAPTURE(superposed_lapse_bc_condition);
  CAPTURE(negative_expansion_shift);
  const bool tangential_shift = negative_expansion_shift ==
                                NegativeExpansionShift::ComovingWithTangential;
  const double mass = 0.45;
  const std::array<double, 3> center{{8., 0., 0.}};
  const std::array<double, 3> dimensionless_spin{{0., 0., 0.8}};
  const double horizon_kerrschild_radius =
      mass * (1. + sqrt(1. - dot(dimensionless_spin, dimensionless_spin)));
  CAPTURE(horizon_kerrschild_radius);
  // Eq. (8) in https://arxiv.org/abs/1506.01689. With the tangential shift, the
  // frame dragging of the Kerr solution is imposed through the comoving shift
  // of the solution, so the rotation must be zero to avoid counting it twice.
  std::array<double, 3> rotation =
      tangential_shift ? std::array<double, 3>{{0., 0., 0.}}
                       : -0.5 * dimensionless_spin / horizon_kerrschild_radius;
  CAPTURE(rotation);
  const KerrSchild solution{mass, dimensionless_spin,
                            std::array<double, 3>{{0., 0., 0.}}};

  // Set up the lapse boundary condition
  using Binary =
      Xcts::AnalyticData::Binary<elliptic::analytic_data::AnalyticSolution,
                                 Xcts::Solutions::all_analytic_solutions>;
  auto lapse_bc_condition =
      [&]() -> std::unique_ptr<elliptic::analytic_data::InitialGuess> {
    if (superposed_lapse_bc_condition) {
      return std::make_unique<Binary>(
          std::array<double, 2>{{-8., 8.}}, std::array<double, 2>{{0., 0.}},
          std::make_unique<KerrSchild>(solution),
          std::make_unique<KerrSchild>(solution), 0.015, 0.,
          std::array<double, 3>{{0., 0., 0.}}, std::array<double, 2>{{4., 4.}});
    } else {
      return std::make_unique<KerrSchild>(solution);
    }
  }();

  const ApparentHorizon<Xcts::Geometry::Curved> kerr_horizon{
      center, rotation, std::move(lapse_bc_condition),
      // Check with and without the negative-expansion condition. Either the
      // expansion is _computed_ to be zero from the Kerr solution at the
      // horizon, or it is just set to zero.
      compute_expansion
          ? std::make_optional(
                ApparentHorizon<
                    Xcts::Geometry::Curved>::NegativeExpansionOptions{
                    std::make_unique<KerrSchild>(solution),
                    negative_expansion_shift})
          : std::nullopt};

  // Set up a wedge with a Kerr-horizon-conforming inner surface
  const Mesh<3> mesh{6, Spectral::Basis::Legendre,
                     Spectral::Quadrature::GaussLobatto};
  const size_t num_points = mesh.number_of_grid_points();
  const domain::CoordinateMaps::Wedge<3> wedge_map{
      horizon_kerrschild_radius,
      2. * horizon_kerrschild_radius,
      1.,
      1.,
      OrientationMap<3>::create_aligned(),
      false};
  const domain::CoordinateMaps::KerrHorizonConforming horizon_map{
      mass, dimensionless_spin};
  const auto coord_map =
      domain::make_coordinate_map_base<Frame::ElementLogical, Frame::Inertial>(
          wedge_map, horizon_map);
  // Set up a mesh so we can numerically differentiate the Jacobian
  const auto logical_coords = logical_coordinates(mesh);
  tnsr::I<DataVector, 3> inertial_coords = (*coord_map)(logical_coords);
  get<0>(inertial_coords) += center[0];
  const auto inv_jacobian = coord_map->inv_jacobian(logical_coords);
  const auto deriv_inv_jac =
      partial_derivative(inv_jacobian, mesh, inv_jacobian);
  // Coords on the face
  const auto direction = Direction<3>::lower_zeta();
  const size_t slice_index = index_to_slice_at(mesh.extents(), direction);
  const auto x = data_on_slice(inertial_coords, mesh.extents(),
                               direction.dimension(), slice_index);
  auto x_centered = x;
  get<0>(x_centered) -= center[0];

  // Make sure the face is indeed horizon conforming
  const std::array<DataVector, 2> theta_phi{
      {atan2(sqrt(square(get<0>(x_centered)) + square(get<1>(x_centered))),
             get<2>(x_centered)),
       atan2(get<1>(x_centered), get<0>(x_centered))}};
  const DataVector expected_horizon_radii = get(
      gr::Solutions::kerr_horizon_radius(theta_phi, mass, dimensionless_spin));
  CHECK_ITERABLE_APPROX(get(magnitude(x_centered)), expected_horizon_radii);

  // Get background fields from the solution
  const auto background_fields = solution.variables(
      x_centered,
      tmpl::list<
          Tags::InverseConformalMetric<DataVector, 3, Frame::Inertial>,
          Tags::ConformalChristoffelSecondKind<DataVector, 3, Frame::Inertial>,
          gr::Tags::TraceExtrinsicCurvature<DataVector>,
          Tags::ShiftBackground<DataVector, 3, Frame::Inertial>,
          Tags::LongitudinalShiftBackgroundMinusDtConformalMetric<
              DataVector, 3, Frame::Inertial>>{});
  const auto& inv_conformal_metric =
      get<Tags::InverseConformalMetric<DataVector, 3, Frame::Inertial>>(
          background_fields);
  // The solution is at rest, so its comoving shift is its shift. The comoving
  // frame of a moving black hole, with a background shift that is not uniform,
  // is tested in `test_conformal_tangential`.
  const auto& shift_background =
      get<Tags::ShiftBackground<DataVector, 3, Frame::Inertial>>(
          background_fields);
  // Set up the face normal on the horizon surface. It points _into_ the
  // horizon because the computational domain fills the space outside of it
  // and the normal always points away from the computational domain.
  const Mesh<2> face_mesh = mesh.slice_away(direction.dimension());
  const size_t face_num_points = face_mesh.number_of_grid_points();
  auto face_normal = unnormalized_face_normal(face_mesh, *coord_map, direction);
  const auto face_normal_magnitude =
      magnitude(face_normal, inv_conformal_metric);
  for (size_t d = 0; d < 3; ++d) {
    face_normal.get(d) /= get(face_normal_magnitude);
  }
  tnsr::ij<DataVector, 3> deriv_unnormalized_face_normal{face_num_points};
  const auto deriv_inv_jac_on_face = data_on_slice(
      deriv_inv_jac, mesh.extents(), direction.dimension(), slice_index);
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      deriv_unnormalized_face_normal.get(i, j) =
          direction.sign() *
          deriv_inv_jac_on_face.get(i, direction.dimension(), j);
    }
  }

  // Retrieve the expected surface vars and fluxes from the solution
  auto surface_vars_expected = variables_from_tagged_tuple(solution.variables(
      x_centered,
      tmpl::list<Tags::ConformalFactorMinusOne<DataVector>,
                 Tags::LapseTimesConformalFactorMinusOne<DataVector>,
                 Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>{}));
  const auto surface_fluxes_expected =
      variables_from_tagged_tuple(solution.variables(
          x_centered,
          tmpl::list<
              ::Tags::Flux<Tags::ConformalFactorMinusOne<DataVector>,
                           tmpl::size_t<3>, Frame::Inertial>,
              ::Tags::Flux<Tags::LapseTimesConformalFactorMinusOne<DataVector>,
                           tmpl::size_t<3>, Frame::Inertial>,
              Tags::LongitudinalShiftExcess<DataVector, 3,
                                            Frame::Inertial>>{}));
  Variables<tmpl::list<
      ::Tags::NormalDotFlux<Tags::ConformalFactorMinusOne<DataVector>>,
      ::Tags::NormalDotFlux<
          Tags::LapseTimesConformalFactorMinusOne<DataVector>>,
      ::Tags::NormalDotFlux<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>>>
      n_dot_surface_fluxes_expected{num_points};
  normal_dot_flux(make_not_null(&n_dot_surface_fluxes_expected), face_normal,
                  surface_fluxes_expected);
  tnsr::i<DataVector, 3> deriv_conformal_factor{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  tnsr::i<DataVector, 3> deriv_lapse_times_conformal_factor{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  tnsr::iJ<DataVector, 3> deriv_shift_excess{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  // Apply the boundary conditions, passing garbage for the data that the
  // boundary conditions are expected to fill
  auto surface_vars = surface_vars_expected;
  auto n_dot_surface_fluxes = n_dot_surface_fluxes_expected;
  get(get<::Tags::NormalDotFlux<Tags::ConformalFactorMinusOne<DataVector>>>(
      n_dot_surface_fluxes)) = std::numeric_limits<double>::signaling_NaN();
  get<0>(get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(surface_vars)) =
      std::numeric_limits<double>::signaling_NaN();
  get<1>(get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(surface_vars)) =
      std::numeric_limits<double>::signaling_NaN();
  get<2>(get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(surface_vars)) =
      std::numeric_limits<double>::signaling_NaN();
  const auto apply_horizon = [&](const ApparentHorizon<Xcts::Geometry::Curved>&
                                     horizon,
                                 const auto local_surface_vars,
                                 const auto local_n_dot_surface_fluxes,
                                 const tnsr::I<DataVector, 3>&
                                     local_shift_background) {
    horizon.apply(
        make_not_null(&get<Tags::ConformalFactorMinusOne<DataVector>>(
            *local_surface_vars)),
        make_not_null(&get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(
            *local_surface_vars)),
        make_not_null(&get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(
            *local_surface_vars)),
        make_not_null(&get<::Tags::NormalDotFlux<
                          Tags::ConformalFactorMinusOne<DataVector>>>(
            *local_n_dot_surface_fluxes)),
        make_not_null(&get<::Tags::NormalDotFlux<
                          Tags::LapseTimesConformalFactorMinusOne<DataVector>>>(
            *local_n_dot_surface_fluxes)),
        make_not_null(&get<::Tags::NormalDotFlux<
                          Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>>(
            *local_n_dot_surface_fluxes)),
        deriv_conformal_factor, deriv_lapse_times_conformal_factor,
        deriv_shift_excess, face_normal, deriv_unnormalized_face_normal,
        face_normal_magnitude, x,
        get<gr::Tags::TraceExtrinsicCurvature<DataVector>>(background_fields),
        local_shift_background,
        get<Tags::LongitudinalShiftBackgroundMinusDtConformalMetric<
            DataVector, 3, Frame::Inertial>>(background_fields),
        get<Tags::InverseConformalMetric<DataVector, 3, Frame::Inertial>>(
            background_fields),
        get<Tags::ConformalChristoffelSecondKind<DataVector, 3,
                                                 Frame::Inertial>>(
            background_fields));
  };
  apply_horizon(kerr_horizon, make_not_null(&surface_vars),
                make_not_null(&n_dot_surface_fluxes), shift_background);
  // Check the result.
  if (superposed_lapse_bc_condition) {
    const auto& binary =
        dynamic_cast<const Binary&>(*kerr_horizon.solution_for_lapse().value());
    get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(
        surface_vars_expected) =
        get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(
            binary.variables(
                x, tmpl::list<
                       Tags::LapseTimesConformalFactorMinusOne<DataVector>>{}));
  }
  CHECK_VARIABLES_APPROX(surface_vars, surface_vars_expected);
  CHECK_VARIABLES_APPROX(n_dot_surface_fluxes, n_dot_surface_fluxes_expected);

  if (tangential_shift) {
    INFO("Shift with a conformal factor different from Kerr");
    // With `ComovingWithTangential`, the orthogonal and tangential parts of the
    // shift of the solution are projected with the same normal of the current
    // spatial metric, so the imposed shift is the comoving shift of the
    // solution whenever the lapse matches the lapse of the solution, even if
    // the spatial metric differs from the solution (here psi != 1).
    const double conformal_factor = 1.3;
    const auto kerr_lapse = get<gr::Tags::Lapse<DataVector>>(solution.variables(
        x_centered, tmpl::list<gr::Tags::Lapse<DataVector>>{}));
    auto rescaled_surface_vars = surface_vars_expected;
    get(get<Tags::ConformalFactorMinusOne<DataVector>>(rescaled_surface_vars)) =
        conformal_factor - 1.;
    get(get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(
        rescaled_surface_vars)) = get(kerr_lapse) * conformal_factor - 1.;
    for (size_t i = 0; i < 3; ++i) {
      get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(
          rescaled_surface_vars)
          .get(i) = std::numeric_limits<double>::signaling_NaN();
    }
    auto rescaled_n_dot_surface_fluxes = n_dot_surface_fluxes_expected;
    apply_horizon(kerr_horizon, make_not_null(&rescaled_surface_vars),
                  make_not_null(&rescaled_n_dot_surface_fluxes),
                  shift_background);
    const auto& rescaled_shift_excess =
        get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(
            rescaled_surface_vars);
    const auto& expected_shift_excess =
        get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(
            surface_vars_expected);
    CHECK_ITERABLE_APPROX(rescaled_shift_excess, expected_shift_excess);
  }
}

// Points, unnormalized face normal and its derivative on the Lorentz-contracted
// surface of constant Kerr-Schild radius r = radius_factor * r_+ of a Kerr
// black hole that moves with `velocity`. In the rest frame (spin along z) the
// surface is the spheroid
//   X = (R sin(theta) cos(phi), R sin(theta) sin(phi), r cos(theta))
// with R = sqrt(r^2 + a^2), and in the lab frame x = Lambda^-1 X. The
// unnormalized face normal points into the excised region:
//   N_i = -Lambda^j_i G_j with G = r^2 X + a^2 Z e_z,
// which is proportional to the gradient of the Kerr-Schild radius r(Lambda x).
// Its derivative follows from dr/dX_l = G_l / (r (2 r^2 - |X|^2 + a^2)) and
//   dG_j/dX_l = 2 r (dr/dX_l) X_j + r^2 delta_jl + a^2 delta_jz delta_lz.
std::tuple<tnsr::I<DataVector, 3>, tnsr::i<DataVector, 3>,
           tnsr::ij<DataVector, 3>>
contracted_kerr_surface(const double mass,
                        const std::array<double, 3>& dimensionless_spin,
                        const std::array<double, 3>& velocity,
                        const double radius_factor, const size_t num_points) {
  REQUIRE(dimensionless_spin[0] == 0.);
  REQUIRE(dimensionless_spin[1] == 0.);
  const double spin_parameter = mass * magnitude(dimensionless_spin);
  const double r_plus = mass + sqrt(square(mass) - square(spin_parameter));
  const double ks_radius = radius_factor * r_plus;
  const double embedding_radius =
      sqrt(square(ks_radius) + square(spin_parameter));
  const auto contraction = sr::lorentz_contraction_matrix(velocity);
  const auto inverse_contraction =
      sr::inverse_lorentz_contraction_matrix(velocity);
  tnsr::I<DataVector, 3> rest_frame_surface{num_points};
  for (size_t p = 0; p < num_points; ++p) {
    // Fibonacci points in the spheroidal angles
    const double cos_theta = 1. - 2. * (static_cast<double>(p) + 0.5) /
                                      static_cast<double>(num_points);
    const double sin_theta = sqrt(1. - square(cos_theta));
    const double phi = M_PI * (3. - sqrt(5.)) * static_cast<double>(p);
    get<0>(rest_frame_surface)[p] = embedding_radius * sin_theta * cos(phi);
    get<1>(rest_frame_surface)[p] = embedding_radius * sin_theta * sin(phi);
    get<2>(rest_frame_surface)[p] = ks_radius * cos_theta;
  }
  tnsr::I<DataVector, 3> x_centered{num_points, 0.};
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      x_centered.get(i) +=
          inverse_contraction.get(i, j) * rest_frame_surface.get(j);
    }
  }
  tnsr::I<DataVector, 3> gradient_direction = rest_frame_surface;
  for (size_t i = 0; i < 3; ++i) {
    gradient_direction.get(i) *= square(ks_radius);
  }
  get<2>(gradient_direction) +=
      square(spin_parameter) * get<2>(rest_frame_surface);
  const DataVector radial_derivative_denominator =
      ks_radius *
      (2. * square(ks_radius) + square(spin_parameter) -
       square(get<0>(rest_frame_surface)) - square(get<1>(rest_frame_surface)) -
       square(get<2>(rest_frame_surface)));
  std::array<std::array<DataVector, 3>, 3> deriv_gradient_direction{};
  for (size_t j = 0; j < 3; ++j) {
    for (size_t l = 0; l < 3; ++l) {
      gsl::at(gsl::at(deriv_gradient_direction, j), l) =
          2. * ks_radius * gradient_direction.get(l) /
          radial_derivative_denominator * rest_frame_surface.get(j);
      if (j == l) {
        gsl::at(gsl::at(deriv_gradient_direction, j), l) += square(ks_radius);
      }
      if (j == 2 and l == 2) {
        gsl::at(gsl::at(deriv_gradient_direction, j), l) +=
            square(spin_parameter);
      }
    }
  }
  tnsr::i<DataVector, 3> unnormalized_face_normal{num_points, 0.};
  tnsr::ij<DataVector, 3> deriv_unnormalized_face_normal{num_points, 0.};
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      unnormalized_face_normal.get(i) -=
          contraction.get(j, i) * gradient_direction.get(j);
      for (size_t k = 0; k < 3; ++k) {
        for (size_t l = 0; l < 3; ++l) {
          // d_k N_i = -Lambda^j_i (dG_j/dX_l) Lambda^l_k
          deriv_unnormalized_face_normal.get(k, i) -=
              contraction.get(j, i) *
              gsl::at(gsl::at(deriv_gradient_direction, j), l) *
              contraction.get(l, k);
        }
      }
    }
  }
  return {std::move(x_centered), std::move(unnormalized_face_normal),
          std::move(deriv_unnormalized_face_normal)};
}

// With `ComovingWithBoostedTangential` the rigid rotation Omega x r is replaced
// by the rotation of the horizon generators of a black hole that moves with
// the boost velocity v of the negative-expansion solution,
//   R = [zeta - (1 - 1/gamma) (n.zeta) n] / (gamma (1 - v.(Omega x r)))
// with zeta = Omega x [r + (gamma - 1) (n.r) n], gamma = 1 / sqrt(1 - v^2) and
// n = v/|v|. Everything else is the same as with `Comoving`.
void test_boosted_rotation() {
  INFO("Boosted rotation of the horizon generators");
  const double mass = 0.45;
  const std::array<double, 3> center{{8., 0., 0.}};
  const std::array<double, 3> dimensionless_spin{{0., 0., 0.8}};
  const double r_plus =
      mass * (1. + sqrt(1. - dot(dimensionless_spin, dimensionless_spin)));
  const std::array<double, 3> rotation = -0.5 * dimensionless_spin / r_plus;
  // An affine background shift beta = A x + b, as for a binary with orbital
  // angular velocity, expansion and linear velocity. The black hole moves with
  // the background shift at its center, v = A center + b.
  const double orbital_angular_velocity = 0.05;
  const double expansion = 0.01;
  const std::array<double, 3> linear_velocity{{0.1, -0.3, 0.2}};
  std::array<std::array<double, 3>, 3> affine_matrix{};
  affine_matrix[0] = {{expansion, -orbital_angular_velocity, 0.}};
  affine_matrix[1] = {{orbital_angular_velocity, expansion, 0.}};
  affine_matrix[2] = {{0., 0., expansion}};
  std::array<double, 3> velocity = linear_velocity;
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      gsl::at(velocity, i) +=
          gsl::at(gsl::at(affine_matrix, i), j) * gsl::at(center, j);
    }
  }
  const double speed = magnitude(velocity);
  const double lorentz_factor = 1. / sqrt(1. - square(speed));
  const std::array<double, 3> direction_of_motion = velocity / speed;
  CAPTURE(velocity);
  // The negative-expansion solution is boosted with the velocity of the black
  // hole. The conformal background is the unboosted solution.
  const KerrSchild boosted_solution{
      mass, dimensionless_spin, std::array<double, 3>{{0., 0., 0.}}, velocity};
  const KerrSchild solution{mass, dimensionless_spin,
                            std::array<double, 3>{{0., 0., 0.}}};

  const size_t num_points = 30;
  // The contracted surface r = 0.9 r_+ of the boosted solution, inside its
  // horizon
  const auto surface = contracted_kerr_surface(mass, dimensionless_spin,
                                               velocity, 0.9, num_points);
  const auto& x_centered = std::get<0>(surface);
  const auto& unnormalized_face_normal = std::get<1>(surface);
  const auto& deriv_unnormalized_face_normal = std::get<2>(surface);
  auto x = x_centered;
  for (size_t i = 0; i < 3; ++i) {
    x.get(i) += gsl::at(center, i);
  }
  const auto background_fields = solution.variables(
      x_centered,
      tmpl::list<
          Tags::InverseConformalMetric<DataVector, 3, Frame::Inertial>,
          Tags::ConformalChristoffelSecondKind<DataVector, 3, Frame::Inertial>,
          gr::Tags::TraceExtrinsicCurvature<DataVector>,
          Tags::LongitudinalShiftBackgroundMinusDtConformalMetric<
              DataVector, 3, Frame::Inertial>,
          Tags::ConformalFactorMinusOne<DataVector>,
          Tags::LapseTimesConformalFactorMinusOne<DataVector>>{});
  const auto& inv_conformal_metric =
      get<Tags::InverseConformalMetric<DataVector, 3, Frame::Inertial>>(
          background_fields);
  const auto face_normal_magnitude =
      magnitude(unnormalized_face_normal, inv_conformal_metric);
  auto face_normal = unnormalized_face_normal;
  for (size_t i = 0; i < 3; ++i) {
    face_normal.get(i) /= get(face_normal_magnitude);
  }

  // Expected difference R - Omega x r
  const DataVector n_dot_r = direction_of_motion[0] * get<0>(x_centered) +
                             direction_of_motion[1] * get<1>(x_centered) +
                             direction_of_motion[2] * get<2>(x_centered);
  tnsr::I<DataVector, 3> rest_frame_x = x_centered;
  for (size_t i = 0; i < 3; ++i) {
    rest_frame_x.get(i) +=
        (lorentz_factor - 1.) * n_dot_r * gsl::at(direction_of_motion, i);
  }
  const auto cross = [](const std::array<double, 3>& a,
                        const tnsr::I<DataVector, 3>& b) {
    tnsr::I<DataVector, 3> result{b.begin()->size()};
    get<0>(result) = a[1] * get<2>(b) - a[2] * get<1>(b);
    get<1>(result) = a[2] * get<0>(b) - a[0] * get<2>(b);
    get<2>(result) = a[0] * get<1>(b) - a[1] * get<0>(b);
    return result;
  };
  const auto zeta = cross(rotation, rest_frame_x);
  const auto rigid_rotation = cross(rotation, x_centered);
  const DataVector n_dot_zeta = direction_of_motion[0] * get<0>(zeta) +
                                direction_of_motion[1] * get<1>(zeta) +
                                direction_of_motion[2] * get<2>(zeta);
  const DataVector denominator =
      lorentz_factor * (1. - (velocity[0] * get<0>(rigid_rotation) +
                              velocity[1] * get<1>(rigid_rotation) +
                              velocity[2] * get<2>(rigid_rotation)));
  tnsr::I<DataVector, 3> expected_difference{num_points};
  for (size_t i = 0; i < 3; ++i) {
    expected_difference.get(i) =
        (zeta.get(i) - (1. - 1. / lorentz_factor) * n_dot_zeta *
                           gsl::at(direction_of_motion, i)) /
            denominator -
        rigid_rotation.get(i);
  }
  // The boosted rotation must differ from the rigid one, or the test is void
  CHECK(max(abs(get<0>(expected_difference))) > 1.e-4);

  const auto make_horizon = [&](const NegativeExpansionShift shift) {
    return ApparentHorizon<Xcts::Geometry::Curved>{
        center, rotation, std::nullopt,
        std::make_optional(
            ApparentHorizon<Xcts::Geometry::Curved>::NegativeExpansionOptions{
                std::make_unique<KerrSchild>(boosted_solution), shift})};
  };
  const auto comoving_horizon = make_horizon(NegativeExpansionShift::Comoving);
  const auto boosted_horizon =
      make_horizon(NegativeExpansionShift::ComovingWithBoostedTangential);
  using SurfaceVars = Variables<tmpl::list<
      Tags::ConformalFactorMinusOne<DataVector>,
      Tags::LapseTimesConformalFactorMinusOne<DataVector>,
      Tags::ShiftExcess<DataVector, 3, Frame::Inertial>,
      ::Tags::NormalDotFlux<Tags::ConformalFactorMinusOne<DataVector>>,
      ::Tags::NormalDotFlux<
          Tags::LapseTimesConformalFactorMinusOne<DataVector>>,
      ::Tags::NormalDotFlux<
          Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>>>;
  const tnsr::i<DataVector, 3> deriv_conformal_factor{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  const tnsr::i<DataVector, 3> deriv_lapse_times_conformal_factor{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  const tnsr::iJ<DataVector, 3> deriv_shift_excess{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  const auto apply_horizon = [&](const ApparentHorizon<Xcts::Geometry::Curved>&
                                     horizon,
                                 const tnsr::I<DataVector, 3>&
                                     shift_background) {
    // The condition on the conformal factor reads the normal flux of the
    // shift excess, which is set to zero here
    SurfaceVars vars{num_points, 0.};
    get<Tags::ConformalFactorMinusOne<DataVector>>(vars) =
        get<Tags::ConformalFactorMinusOne<DataVector>>(background_fields);
    get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(vars) =
        get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(
            background_fields);
    horizon.apply(
        make_not_null(&get<Tags::ConformalFactorMinusOne<DataVector>>(vars)),
        make_not_null(
            &get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(vars)),
        make_not_null(
            &get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(vars)),
        make_not_null(&get<::Tags::NormalDotFlux<
                          Tags::ConformalFactorMinusOne<DataVector>>>(vars)),
        make_not_null(
            &get<::Tags::NormalDotFlux<
                Tags::LapseTimesConformalFactorMinusOne<DataVector>>>(vars)),
        make_not_null(
            &get<::Tags::NormalDotFlux<
                Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>>(vars)),
        deriv_conformal_factor, deriv_lapse_times_conformal_factor,
        deriv_shift_excess, face_normal, deriv_unnormalized_face_normal,
        face_normal_magnitude, x,
        get<gr::Tags::TraceExtrinsicCurvature<DataVector>>(background_fields),
        shift_background,
        get<Tags::LongitudinalShiftBackgroundMinusDtConformalMetric<
            DataVector, 3, Frame::Inertial>>(background_fields),
        inv_conformal_metric,
        get<Tags::ConformalChristoffelSecondKind<DataVector, 3,
                                                 Frame::Inertial>>(
            background_fields));
    return vars;
  };

  // The rotation term depends only on the velocity of the solution, not on the
  // background shift. Check with the affine background shift, which is
  // consistent with the velocity at the center, and with a vanishing one.
  tnsr::I<DataVector, 3> affine_shift_background{num_points, 0.};
  for (size_t i = 0; i < 3; ++i) {
    affine_shift_background.get(i) = gsl::at(linear_velocity, i);
    for (size_t j = 0; j < 3; ++j) {
      affine_shift_background.get(i) +=
          gsl::at(gsl::at(affine_matrix, i), j) * x.get(j);
    }
  }
  const tnsr::I<DataVector, 3> zero_shift_background{num_points, 0.};
  for (const auto* shift_background :
       std::array<const tnsr::I<DataVector, 3>*, 2>{
           {&affine_shift_background, &zero_shift_background}}) {
    const auto comoving_vars =
        apply_horizon(comoving_horizon, *shift_background);
    const auto boosted_vars = apply_horizon(boosted_horizon, *shift_background);
    const auto& comoving_shift_excess =
        get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(comoving_vars);
    const auto& boosted_shift_excess =
        get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(boosted_vars);
    tnsr::I<DataVector, 3> difference{num_points};
    for (size_t i = 0; i < 3; ++i) {
      difference.get(i) =
          boosted_shift_excess.get(i) - comoving_shift_excess.get(i);
    }
    CHECK_ITERABLE_APPROX(difference, expected_difference);
    // The other boundary conditions are the same as with `Comoving`
    CHECK_ITERABLE_APPROX(
        get<::Tags::NormalDotFlux<Tags::ConformalFactorMinusOne<DataVector>>>(
            boosted_vars),
        get<::Tags::NormalDotFlux<Tags::ConformalFactorMinusOne<DataVector>>>(
            comoving_vars));
    CHECK_ITERABLE_APPROX(
        get<::Tags::NormalDotFlux<
            Tags::LapseTimesConformalFactorMinusOne<DataVector>>>(boosted_vars),
        get<::Tags::NormalDotFlux<
            Tags::LapseTimesConformalFactorMinusOne<DataVector>>>(
            comoving_vars));
  }
}

// With `ComovingWithConformalTangential` the tangential shift is
//   P [beta_Kerr + v + gamma^-1 L (Omega - Omega_Kerr)],
// so for Omega = Omega_Kerr the boosted Kerr data satisfy the shift condition
// on any excision surface, also inside the horizon, where neither the rigid
// rotation nor the boosted rotation of the horizon generators are consistent
// with the Kerr solution
void test_conformal_tangential(const std::array<double, 3>& velocity) {
  INFO("Kerr tangential shift with a conformal rotation offset");
  const double mass = 0.45;
  const std::array<double, 3> center{{8., 0., 0.}};
  const std::array<double, 3> dimensionless_spin{{0., 0., 0.8}};
  const double r_plus =
      mass * (1. + sqrt(1. - dot(dimensionless_spin, dimensionless_spin)));
  const std::array<double, 3> kerr_rotation =
      -0.5 * dimensionless_spin / r_plus;
  CAPTURE(velocity);
  const KerrSchild solution{mass, dimensionless_spin,
                            std::array<double, 3>{{0., 0., 0.}}, velocity};

  const size_t num_points = 30;
  const auto surface = contracted_kerr_surface(mass, dimensionless_spin,
                                               velocity, 0.9, num_points);
  const auto& x_centered = std::get<0>(surface);
  const auto& unnormalized_face_normal = std::get<1>(surface);
  const auto& deriv_unnormalized_face_normal = std::get<2>(surface);
  auto x = x_centered;
  for (size_t i = 0; i < 3; ++i) {
    x.get(i) += gsl::at(center, i);
  }
  // The conformal data of the boosted Kerr solution
  const auto background_fields = solution.variables(
      x_centered,
      tmpl::list<
          Tags::InverseConformalMetric<DataVector, 3, Frame::Inertial>,
          Tags::ConformalChristoffelSecondKind<DataVector, 3, Frame::Inertial>,
          gr::Tags::TraceExtrinsicCurvature<DataVector>,
          Tags::ShiftBackground<DataVector, 3, Frame::Inertial>,
          Tags::LongitudinalShiftBackgroundMinusDtConformalMetric<
              DataVector, 3, Frame::Inertial>,
          Tags::ConformalFactorMinusOne<DataVector>,
          Tags::LapseTimesConformalFactorMinusOne<DataVector>,
          Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>{});
  const auto& inv_conformal_metric =
      get<Tags::InverseConformalMetric<DataVector, 3, Frame::Inertial>>(
          background_fields);
  // The XCTS problem is posed with a binary-like background shift that moves
  // with the black hole, plus an orbital rotation and an expansion about its
  // center: beta_bg = beta_bg,sol + v + A (x - c). The Kerr solution is at rest
  // in the frame of the uniform boost v, so its comoving shift is
  // beta_Kerr + v and the expected shift excess is
  //   beta_Kerr + v - beta_bg = beta_excess,sol - A (x - c).
  const double orbital_angular_velocity = 0.05;
  const double expansion = 0.01;
  std::array<std::array<double, 3>, 3> affine_matrix{};
  affine_matrix[0] = {{expansion, -orbital_angular_velocity, 0.}};
  affine_matrix[1] = {{orbital_angular_velocity, expansion, 0.}};
  affine_matrix[2] = {{0., 0., expansion}};
  auto shift_background =
      get<Tags::ShiftBackground<DataVector, 3, Frame::Inertial>>(
          background_fields);
  auto expected_shift_excess =
      get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(background_fields);
  for (size_t i = 0; i < 3; ++i) {
    shift_background.get(i) += gsl::at(velocity, i);
    for (size_t j = 0; j < 3; ++j) {
      const double a_ij = gsl::at(gsl::at(affine_matrix, i), j);
      shift_background.get(i) += a_ij * x_centered.get(j);
      expected_shift_excess.get(i) -= a_ij * x_centered.get(j);
    }
  }
  const auto face_normal_magnitude =
      magnitude(unnormalized_face_normal, inv_conformal_metric);
  auto face_normal = unnormalized_face_normal;
  for (size_t i = 0; i < 3; ++i) {
    face_normal.get(i) /= get(face_normal_magnitude);
  }

  using SurfaceVars = Variables<tmpl::list<
      Tags::ConformalFactorMinusOne<DataVector>,
      Tags::LapseTimesConformalFactorMinusOne<DataVector>,
      Tags::ShiftExcess<DataVector, 3, Frame::Inertial>,
      ::Tags::NormalDotFlux<Tags::ConformalFactorMinusOne<DataVector>>,
      ::Tags::NormalDotFlux<
          Tags::LapseTimesConformalFactorMinusOne<DataVector>>,
      ::Tags::NormalDotFlux<
          Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>>>;
  const tnsr::i<DataVector, 3> deriv_conformal_factor{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  const tnsr::i<DataVector, 3> deriv_lapse_times_conformal_factor{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  const tnsr::iJ<DataVector, 3> deriv_shift_excess{
      num_points, std::numeric_limits<double>::signaling_NaN()};
  const auto kerr_lapse = get<gr::Tags::Lapse<DataVector>>(solution.variables(
      x_centered, tmpl::list<gr::Tags::Lapse<DataVector>>{}));
  // Apply the boundary condition with the conformal factor and lapse of the
  // Kerr solution, or with a different conformal factor `conformal_factor` and
  // the Kerr lapse, alpha psi = alpha_Kerr psi
  const auto apply_horizon = [&](const std::array<double, 3>& rotation,
                                 const NegativeExpansionShift shift,
                                 const std::optional<double> conformal_factor =
                                     std::nullopt) {
    const ApparentHorizon<Xcts::Geometry::Curved> horizon{
        center, rotation, std::nullopt,
        std::make_optional(
            ApparentHorizon<Xcts::Geometry::Curved>::NegativeExpansionOptions{
                std::make_unique<KerrSchild>(solution), shift})};
    // The condition on the conformal factor reads the normal flux of the
    // shift excess, which is set to zero here
    SurfaceVars vars{num_points, 0.};
    if (conformal_factor.has_value()) {
      get(get<Tags::ConformalFactorMinusOne<DataVector>>(vars)) =
          *conformal_factor - 1.;
      get(get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(vars)) =
          get(kerr_lapse) * *conformal_factor - 1.;
    } else {
      get<Tags::ConformalFactorMinusOne<DataVector>>(vars) =
          get<Tags::ConformalFactorMinusOne<DataVector>>(background_fields);
      get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(vars) =
          get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(
              background_fields);
    }
    horizon.apply(
        make_not_null(&get<Tags::ConformalFactorMinusOne<DataVector>>(vars)),
        make_not_null(
            &get<Tags::LapseTimesConformalFactorMinusOne<DataVector>>(vars)),
        make_not_null(
            &get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(vars)),
        make_not_null(&get<::Tags::NormalDotFlux<
                          Tags::ConformalFactorMinusOne<DataVector>>>(vars)),
        make_not_null(
            &get<::Tags::NormalDotFlux<
                Tags::LapseTimesConformalFactorMinusOne<DataVector>>>(vars)),
        make_not_null(
            &get<::Tags::NormalDotFlux<
                Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>>(vars)),
        deriv_conformal_factor, deriv_lapse_times_conformal_factor,
        deriv_shift_excess, face_normal, deriv_unnormalized_face_normal,
        face_normal_magnitude, x,
        get<gr::Tags::TraceExtrinsicCurvature<DataVector>>(background_fields),
        shift_background,
        get<Tags::LongitudinalShiftBackgroundMinusDtConformalMetric<
            DataVector, 3, Frame::Inertial>>(background_fields),
        inv_conformal_metric,
        get<Tags::ConformalChristoffelSecondKind<DataVector, 3,
                                                 Frame::Inertial>>(
            background_fields));
    return vars;
  };
  const auto max_difference = [](const tnsr::I<DataVector, 3>& a,
                                 const tnsr::I<DataVector, 3>& b) {
    double result = 0.;
    for (size_t i = 0; i < 3; ++i) {
      result = std::max(result, max(abs(a.get(i) - b.get(i))));
    }
    return result;
  };

  // Normal component n_i V^i (the face normal is the unit normal of the Kerr
  // metric here, since the conformal metric is the one of the solution)
  const auto normal_component =
      [&face_normal](const tnsr::I<DataVector, 3>& vector) {
        DataVector result = get<0>(face_normal) * get<0>(vector) +
                            get<1>(face_normal) * get<1>(vector) +
                            get<2>(face_normal) * get<2>(vector);
        return result;
      };

  // With the Kerr value of the rotation parameters the imposed shift is the
  // one of the Kerr solution in the comoving frame of the black hole
  const auto conformal_vars = apply_horizon(
      kerr_rotation, NegativeExpansionShift::ComovingWithConformalTangential);
  const auto& conformal_shift_excess =
      get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(conformal_vars);
  CHECK_ITERABLE_APPROX(conformal_shift_excess, expected_shift_excess);
  // The same holds for the full comoving shift with vanishing rotation
  // parameters, since its tangential part contains the spin of the solution
  {
    const auto vars =
        apply_horizon(std::array<double, 3>{{0., 0., 0.}},
                      NegativeExpansionShift::ComovingWithTangential);
    const auto& shift_excess =
        get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(vars);
    CHECK_ITERABLE_APPROX(shift_excess, expected_shift_excess);
  }
  // The rigid and the boosted rotation are not consistent with the Kerr
  // solution inside its horizon, so the test is not void. The normal part of
  // the imposed shift, without the rotation term, is the one of the Kerr
  // solution in the comoving frame of the black hole. The boosted rotation is
  // tangent to the contracted surfaces of constant Kerr-Schild radius, but the
  // rigid rotation Omega x r is not.
  tnsr::I<DataVector, 3> rigid_rotation{num_points};
  get<0>(rigid_rotation) = kerr_rotation[1] * get<2>(x_centered) -
                           kerr_rotation[2] * get<1>(x_centered);
  get<1>(rigid_rotation) = kerr_rotation[2] * get<0>(x_centered) -
                           kerr_rotation[0] * get<2>(x_centered);
  get<2>(rigid_rotation) = kerr_rotation[0] * get<1>(x_centered) -
                           kerr_rotation[1] * get<0>(x_centered);
  for (const auto shift :
       {NegativeExpansionShift::Comoving,
        NegativeExpansionShift::ComovingWithBoostedTangential}) {
    CAPTURE(shift);
    const auto vars = apply_horizon(kerr_rotation, shift);
    const auto& shift_excess =
        get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(vars);
    CHECK(max_difference(shift_excess, expected_shift_excess) > 1.e-3);
    DataVector expected_normal_component =
        normal_component(expected_shift_excess);
    if (shift == NegativeExpansionShift::Comoving) {
      expected_normal_component += normal_component(rigid_rotation);
    }
    CHECK_ITERABLE_APPROX(normal_component(shift_excess),
                          expected_normal_component);
    // The other boundary conditions are the same as with
    // `ComovingWithConformalTangential`
    CHECK_ITERABLE_APPROX(
        get<::Tags::NormalDotFlux<Tags::ConformalFactorMinusOne<DataVector>>>(
            vars),
        get<::Tags::NormalDotFlux<Tags::ConformalFactorMinusOne<DataVector>>>(
            conformal_vars));
  }

  // With a conformal factor different from the Kerr solution (psi != 1) and
  // the Kerr lapse, the orthogonal and tangential parts of the comoving shift
  // are projected with the same (current) normal, so the imposed shift is
  // still the comoving shift of the Kerr solution, as for
  // `ComovingWithTangential`. With `Comoving`, epsilon is computed with the
  // unit normal of the Kerr metric, so its normal part differs.
  {
    INFO("Conformal factor different from Kerr");
    const double conformal_factor = 1.3;
    for (const auto& [shift, rotation] :
         {std::pair{NegativeExpansionShift::ComovingWithConformalTangential,
                    kerr_rotation},
          std::pair{NegativeExpansionShift::ComovingWithTangential,
                    std::array<double, 3>{{0., 0., 0.}}}}) {
      CAPTURE(shift);
      const auto vars = apply_horizon(rotation, shift, conformal_factor);
      const auto& shift_excess =
          get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(vars);
      CHECK_ITERABLE_APPROX(shift_excess, expected_shift_excess);
    }
    const auto comoving_vars = apply_horizon(
        kerr_rotation, NegativeExpansionShift::Comoving, conformal_factor);
    CHECK(max(abs(normal_component(
                      get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(
                          comoving_vars)) -
                  normal_component(expected_shift_excess) -
                  normal_component(rigid_rotation))) > 1.e-3);
  }

  // A deviation of the rotation parameters from their Kerr value adds the
  // conformal rotation gamma^-1 L (Omega - Omega_Kerr). It is tangent to the
  // contracted surfaces of constant Kerr-Schild radius, so the projection
  // doesn't change it.
  const std::array<double, 3> rotation_offset{{0.02, -0.01, 0.03}};
  const auto offset_vars =
      apply_horizon(kerr_rotation + rotation_offset,
                    NegativeExpansionShift::ComovingWithConformalTangential);
  const auto& offset_shift_excess =
      get<Tags::ShiftExcess<DataVector, 3, Frame::Inertial>>(offset_vars);
  const auto expected_offset = Xcts::horizon_conformal_rotation(
      x_centered, rotation_offset, mass, dimensionless_spin, velocity,
      Xcts::HorizonCoordinates::KerrSchild);
  tnsr::I<DataVector, 3> offset{num_points};
  for (size_t i = 0; i < 3; ++i) {
    offset.get(i) = offset_shift_excess.get(i) - conformal_shift_excess.get(i);
  }
  CHECK(max(abs(get<0>(expected_offset))) > 1.e-4);
  CHECK_ITERABLE_APPROX(offset, expected_offset);
}

// All modes except `None` take the velocity of the black hole from a Kerr
// solution
void test_comoving_requires_kerr() {
  INFO("Comoving modes require a Kerr solution");
  using Horizon = ApparentHorizon<Xcts::Geometry::Curved>;
  for (const auto shift :
       {NegativeExpansionShift::Comoving,
        NegativeExpansionShift::ComovingWithTangential,
        NegativeExpansionShift::ComovingWithBoostedTangential,
        NegativeExpansionShift::ComovingWithConformalTangential}) {
    CAPTURE(shift);
    CHECK_THROWS_WITH(
        (Horizon{{{0., 0., 0.}},
                 {{0., 0., 0.}},
                 std::nullopt,
                 std::make_optional(Horizon::NegativeExpansionOptions{
                     std::make_unique<Xcts::Solutions::Flatness>(), shift})}),
        Catch::Matchers::ContainsSubstring(
            "'SolutionShift: " + get_output(shift) +
            "' takes the parameters of the black hole (e.g. its velocity) "
            "from the negative-expansion solution, so the solution must be a "
            "'KerrSchild' or 'SphericalKerrSchild' solution"));
    CHECK_NOTHROW((Horizon{
        {{0., 0., 0.}},
        {{0., 0., 0.}},
        std::nullopt,
        std::make_optional(Horizon::NegativeExpansionOptions{
            std::make_unique<
                Xcts::Solutions::WrappedGr<gr::Solutions::SphericalKerrSchild>>(
                1., std::array<double, 3>{{0., 0., 0.5}},
                std::array<double, 3>{{0., 0., 0.}}),
            shift})}));
  }
  // `None` doesn't need a Kerr solution
  CHECK_NOTHROW((Horizon{{{0., 0., 0.}},
                         {{0., 0., 0.}},
                         std::nullopt,
                         std::make_optional(Horizon::NegativeExpansionOptions{
                             std::make_unique<Xcts::Solutions::Flatness>(),
                             NegativeExpansionShift::None})}));
}

}  // namespace

SPECTRE_TEST_CASE("Unit.Xcts.BoundaryConditions.ApparentHorizon",
                  "[Unit][Elliptic]") {
  test_creation({{1., 2., 3.}}, {{0.1, 0.2, 0.3}}, std::nullopt, std::nullopt,
                NegativeExpansionShift::None,
                "ApparentHorizon:\n"
                "  Center: [1., 2., 3.]\n"
                "  Rotation: [0.1, 0.2, 0.3]\n"
                "  Lapse: Auto\n"
                "  NegativeExpansion: None\n");
  test_creation({{1., 2., 3.}}, {{0.1, 0.2, 0.3}},
                {Xcts::Solutions::WrappedGr<gr::Solutions::KerrSchild>{
                    2.3, std::array<double, 3>{{0.4, 0.5, 0.6}},
                    std::array<double, 3>{{0., 0., 0.}},
                    std::array<double, 3>{{0., 0., 0.}}}},
                {Xcts::Solutions::WrappedGr<gr::Solutions::KerrSchild>{
                    3.4, std::array<double, 3>{{0.3, 0.2, 0.1}},
                    std::array<double, 3>{{0., 0., 0.}},
                    std::array<double, 3>{{0., 0., 0.}}}},
                NegativeExpansionShift::None,
                "ApparentHorizon:\n"
                "  Center: [1., 2., 3.]\n"
                "  Rotation: [0.1, 0.2, 0.3]\n"
                "  Lapse:\n"
                "    KerrSchild:\n"
                "      Mass: 2.3\n"
                "      Spin: [0.4, 0.5, 0.6]\n"
                "      Center: [0., 0., 0.]\n"
                "      Velocity: [0., 0., 0.]\n"
                "  NegativeExpansion:\n"
                "    Solution:\n"
                "      KerrSchild:\n"
                "        Mass: 3.4\n"
                "        Spin: [0.3, 0.2, 0.1]\n"
                "        Center: [0., 0., 0.]\n"
                "        Velocity: [0., 0., 0.]\n"
                "    SolutionShift: None\n");
  test_creation({{1., 2., 3.}}, {{0., 0., 0.}}, std::nullopt,
                {Xcts::Solutions::WrappedGr<gr::Solutions::KerrSchild>{
                    3.4, std::array<double, 3>{{0.3, 0.2, 0.1}},
                    std::array<double, 3>{{0., 0., 0.}},
                    std::array<double, 3>{{0., 0., 0.}}}},
                NegativeExpansionShift::ComovingWithTangential,
                "ApparentHorizon:\n"
                "  Center: [1., 2., 3.]\n"
                "  Rotation: [0., 0., 0.]\n"
                "  Lapse: Auto\n"
                "  NegativeExpansion:\n"
                "    Solution:\n"
                "      KerrSchild:\n"
                "        Mass: 3.4\n"
                "        Spin: [0.3, 0.2, 0.1]\n"
                "        Center: [0., 0., 0.]\n"
                "        Velocity: [0., 0., 0.]\n"
                "    SolutionShift: ComovingWithTangential\n");
  CHECK(get_output(NegativeExpansionShift::None) == "None");
  CHECK(get_output(NegativeExpansionShift::Comoving) == "Comoving");
  CHECK(get_output(NegativeExpansionShift::ComovingWithTangential) ==
        "ComovingWithTangential");
  CHECK(get_output(NegativeExpansionShift::ComovingWithBoostedTangential) ==
        "ComovingWithBoostedTangential");
  CHECK(TestHelpers::test_creation<NegativeExpansionShift>("Comoving") ==
        NegativeExpansionShift::Comoving);
  CHECK(TestHelpers::test_creation<NegativeExpansionShift>(
            "ComovingWithBoostedTangential") ==
        NegativeExpansionShift::ComovingWithBoostedTangential);
  CHECK(get_output(NegativeExpansionShift::ComovingWithConformalTangential) ==
        "ComovingWithConformalTangential");
  CHECK(TestHelpers::test_creation<NegativeExpansionShift>(
            "ComovingWithConformalTangential") ==
        NegativeExpansionShift::ComovingWithConformalTangential);
  test_with_random_values();
  using enum NegativeExpansionShift;
  test_consistency_with_kerr(false, false, None);
  test_consistency_with_kerr(true, false, None);
  test_consistency_with_kerr(false, true, None);
  test_consistency_with_kerr(true, true, None);
  test_consistency_with_kerr(true, false, Comoving);
  test_consistency_with_kerr(true, true, Comoving);
  test_consistency_with_kerr(true, false, ComovingWithTangential);
  test_consistency_with_kerr(true, true, ComovingWithTangential);
  test_consistency_with_kerr(true, false, ComovingWithBoostedTangential);
  test_consistency_with_kerr(true, true, ComovingWithBoostedTangential);
  test_consistency_with_kerr(true, false, ComovingWithConformalTangential);
  test_consistency_with_kerr(true, true, ComovingWithConformalTangential);
  test_boosted_rotation();
  // The velocity of a black hole in a binary-like background, and large
  // velocities along, orthogonal to, and at a generic angle to the spin
  test_conformal_tangential({{0.18, 0.1, 0.2}});
  test_conformal_tangential({{0., 0., 0.9}});
  test_conformal_tangential({{0.9, 0., 0.}});
  test_conformal_tangential(0.9 * std::numbers::inv_sqrt3 *
                            std::array<double, 3>{{1., -1., 1.}});
  test_comoving_requires_kerr();
}

}  // namespace Xcts::BoundaryConditions
