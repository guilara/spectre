// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Elliptic/Systems/Xcts/BoundaryConditions/ApparentHorizon.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <optional>
#include <ostream>
#include <string>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/LeviCivitaIterator.hpp"
#include "DataStructures/Tags/TempTensor.hpp"
#include "DataStructures/TempBuffer.hpp"
#include "DataStructures/Tensor/EagerMath/Magnitude.hpp"
#include "DataStructures/Tensor/EagerMath/RaiseOrLowerIndex.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "Elliptic/BoundaryConditions/BoundaryCondition.hpp"
#include "Elliptic/Systems/Xcts/Geometry.hpp"
#include "NumericalAlgorithms/DiscontinuousGalerkin/NormalDotFlux.hpp"
#include "Options/Options.hpp"
#include "Options/ParseError.hpp"
#include "Options/ParseOptions.hpp"
#include "PointwiseFunctions/AnalyticData/Xcts/Binary.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/SphericalKerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/Xcts/Factory.hpp"
#include "PointwiseFunctions/AnalyticSolutions/Xcts/WrappedGr.hpp"
#include "PointwiseFunctions/GeneralRelativity/Christoffel.hpp"
#include "PointwiseFunctions/InitialDataUtilities/InitialGuess.hpp"
#include "PointwiseFunctions/SpecialRelativity/LorentzContractionMatrix.hpp"
#include "PointwiseFunctions/Xcts/HorizonConformalRotation.hpp"
#include "Utilities/CallWithDynamicType.hpp"
#include "Utilities/ConstantExpressions.hpp"
#include "Utilities/EqualWithinRoundoff.hpp"
#include "Utilities/ErrorHandling/Assert.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Serialization/PupStlCpp17.hpp"
#include "Utilities/StdArrayHelpers.hpp"

namespace Xcts::BoundaryConditions {

std::ostream& operator<<(
    std::ostream& os, const NegativeExpansionShift negative_expansion_shift) {
  switch (negative_expansion_shift) {
    case NegativeExpansionShift::None:
      return os << "None";
    case NegativeExpansionShift::Comoving:
      return os << "Comoving";
    case NegativeExpansionShift::ComovingWithTangential:
      return os << "ComovingWithTangential";
    case NegativeExpansionShift::ComovingWithBoostedTangential:
      return os << "ComovingWithBoostedTangential";
    case NegativeExpansionShift::ComovingWithConformalTangential:
      return os << "ComovingWithConformalTangential";
    default:
      ERROR("Missing case for operator<<(NegativeExpansionShift).");
  }
}

namespace {
// Parameters of a Kerr black hole, retrieved from an analytic solution
struct KerrParameters {
  double mass;
  std::array<double, 3> dimensionless_spin;
  std::array<double, 3> center;
  // The boost velocity of a `KerrSchild` solution. A `SphericalKerrSchild`
  // solution cannot be boosted, so its velocity is zero.
  std::array<double, 3> velocity;
  Xcts::HorizonCoordinates coordinates;
};

// Returns the parameters of the Kerr black hole if the `solution` is a
// `KerrSchild` or `SphericalKerrSchild` solution, and `std::nullopt` otherwise
std::optional<KerrParameters> kerr_parameters(
    const elliptic::analytic_data::InitialGuess& solution) {
  if (const auto* const kerr_schild = dynamic_cast<
          const Xcts::Solutions::WrappedGr<gr::Solutions::KerrSchild>*>(
          &solution);
      kerr_schild != nullptr) {
    const auto& gr_solution = kerr_schild->gr_solution();
    return KerrParameters{gr_solution.mass(), gr_solution.dimensionless_spin(),
                          gr_solution.center(), gr_solution.boost_velocity(),
                          Xcts::HorizonCoordinates::KerrSchild};
  }
  if (const auto* const spherical_kerr_schild =
          dynamic_cast<const Xcts::Solutions::WrappedGr<
              gr::Solutions::SphericalKerrSchild>*>(&solution);
      spherical_kerr_schild != nullptr) {
    const auto& gr_solution = spherical_kerr_schild->gr_solution();
    return KerrParameters{gr_solution.mass(), gr_solution.dimensionless_spin(),
                          gr_solution.center(),
                          std::array<double, 3>{{0., 0., 0.}},
                          Xcts::HorizonCoordinates::SphericalKerrSchild};
  }
  return std::nullopt;
}

// The velocity of the black hole, i.e. the boost velocity of the
// negative-expansion solution. It transforms the shift of the solution to the
// comoving frame of the black hole with all `SolutionShift` modes except
// `None`, for which it is zero.
std::array<double, 3> black_hole_velocity(
    const elliptic::analytic_data::InitialGuess& solution,
    const NegativeExpansionShift negative_expansion_shift) {
  if (negative_expansion_shift == NegativeExpansionShift::None) {
    return {{0., 0., 0.}};
  }
  const auto kerr = kerr_parameters(solution);
  ASSERT(kerr.has_value(),
         "The negative-expansion solution must be a 'KerrSchild' or "
         "'SphericalKerrSchild' solution. This is checked when the boundary "
         "condition is constructed.");
  return kerr->velocity;
}
}  // namespace

template <Xcts::Geometry ConformalGeometry>
ApparentHorizon<ConformalGeometry>::ApparentHorizon(
    std::array<double, 3> center, std::array<double, 3> rotation,
    std::optional<std::unique_ptr<elliptic::analytic_data::InitialGuess>>
        solution_for_lapse,
    std::optional<NegativeExpansionOptions> negative_expansion,
    const Options::Context& context)
    : center_(center),
      rotation_(rotation),
      // NOLINTNEXTLINE(performance-move-const-arg)
      solution_for_lapse_(std::move(solution_for_lapse)) {
  if (negative_expansion.has_value()) {
    solution_for_negative_expansion_ = std::move(negative_expansion->solution);
    negative_expansion_shift_ = negative_expansion->shift;
    if (negative_expansion_shift_ != NegativeExpansionShift::None and
        not kerr_parameters(*solution_for_negative_expansion_.value())
                .has_value()) {
      PARSE_ERROR(context,
                  "The 'SolutionShift: "
                      << negative_expansion_shift_
                      << "' takes the parameters of the black hole (e.g. its "
                         "velocity) from the negative-expansion solution, so "
                         "the solution must be a 'KerrSchild' or "
                         "'SphericalKerrSchild' solution.");
    }
  }
}

namespace {
// This sets the output buffer to: \bar{m}^{ij} \bar{\nabla}_i n_j
void normal_gradient_term_flat_cartesian(
    const gsl::not_null<Scalar<DataVector>*> n_dot_conformal_factor_gradient,
    const tnsr::i<DataVector, 3>& face_normal,
    const tnsr::ij<DataVector, 3>& deriv_unnormalized_face_normal,
    const Scalar<DataVector>& face_normal_magnitude) {
  // Write directly into the output buffer
  DataVector& projected_normal_gradient = get(*n_dot_conformal_factor_gradient);
  projected_normal_gradient = (1. - square(get<0>(face_normal))) *
                                  get<0, 0>(deriv_unnormalized_face_normal) -
                              get<0>(face_normal) * get<1>(face_normal) *
                                  get<0, 1>(deriv_unnormalized_face_normal) -
                              get<0>(face_normal) * get<2>(face_normal) *
                                  get<0, 2>(deriv_unnormalized_face_normal);
  for (size_t i = 1; i < 3; ++i) {
    projected_normal_gradient += deriv_unnormalized_face_normal.get(i, i);
    for (size_t j = 0; j < 3; ++j) {
      projected_normal_gradient -= face_normal.get(i) * face_normal.get(j) *
                                   deriv_unnormalized_face_normal.get(i, j);
    }
  }
  projected_normal_gradient /= get(face_normal_magnitude);
}

// This sets the output buffer to: \bar{m}^{ij} \bar{\nabla}_i n_j
void normal_gradient_term_curved(
    const gsl::not_null<Scalar<DataVector>*> n_dot_conformal_factor_gradient,
    const gsl::not_null<DataVector*> temp_buffer,
    const tnsr::i<DataVector, 3>& face_normal,
    const tnsr::I<DataVector, 3>& face_normal_raised,
    const tnsr::ij<DataVector, 3>& deriv_unnormalized_face_normal,
    const Scalar<DataVector>& face_normal_magnitude,
    const tnsr::II<DataVector, 3>& inv_conformal_metric,
    const tnsr::Ijj<DataVector, 3>& conformal_christoffel_second_kind) {
  // Write directly into the output buffer
  DataVector& projected_normal_gradient = get(*n_dot_conformal_factor_gradient);
  DataVector& projection = *temp_buffer;
  // Possible performance optimization: unroll the first iteration of the loop
  // to avoid zeroing the buffer. It's very verbose to do that though.
  *projected_normal_gradient = 0.;
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      projection = inv_conformal_metric.get(i, j) -
                   face_normal_raised.get(i) * face_normal_raised.get(j);
      projected_normal_gradient += projection *
                                   deriv_unnormalized_face_normal.get(i, j) /
                                   get(face_normal_magnitude);
      for (size_t k = 0; k < 3; ++k) {
        projected_normal_gradient -=
            projection * face_normal.get(k) *
            conformal_christoffel_second_kind.get(k, i, j);
      }
    }
  }
}

// Compute the expansion Theta = m^ij (D_i s_j - K_ij) and the shift-correction
// epsilon = shift_orthogonal - lapse of an analytic solution. Also returns the
// shift of the solution. With all `NegativeExpansionShift` modes except `None`,
// the shift of the solution (given in the inertial frame) is transformed to the
// comoving frame of the black hole, i.e. its velocity v is added to it. The
// solution, boosted with v, is at rest in this frame. The remaining part of the
// background shift (e.g. the orbital rotation and the expansion of a binary
// about the center of the black hole) is not a symmetry of the solution, so it
// does not enter the shift of the solution.
//
// With `ComovingWithTangential`, only the part -lapse of epsilon is returned.
// The orthogonal part s_i shift^i is then imposed with the normal of the
// current spatial metric, together with the tangential part, by imposing the
// full shift of the solution (see `apparent_horizon_impl`).
//
// With `ComovingWithConformalTangential` and a `conformal_tangential` input
// (the velocity v of the black hole and the conformal rotation offset
// Delta^i = gamma^-1 L^i_j (Omega^j - Omega_Kerr^j)), the returned
// `solution_shift` is instead the tangential shift
//   P_K [beta_Kerr + v + Delta],
// where P_K^i_j = delta^i_j - s^i s_j projects with the unit normal of the Kerr
// metric. Epsilon is computed as with `Comoving`.
struct ConformalTangentialInput {
  std::reference_wrapper<const tnsr::I<DataVector, 3>> conformal_offset;
};

void negative_expansion_quantities(
    const gsl::not_null<Scalar<DataVector>*> expansion,
    const gsl::not_null<Scalar<DataVector>*> beta_orthogonal_correction,
    const gsl::not_null<tnsr::I<DataVector, 3>*> solution_shift,
    const std::unique_ptr<elliptic::analytic_data::InitialGuess>& solution,
    const NegativeExpansionShift negative_expansion_shift,
    const std::array<double, 3>& velocity, const tnsr::I<DataVector, 3>& x,
    const tnsr::i<DataVector, 3>& conformal_face_normal,
    const Scalar<DataVector>& unnormalized_conformal_face_normal_magnitude,
    const tnsr::ij<DataVector, 3>& deriv_unnormalized_face_normal,
    const std::optional<ConformalTangentialInput>& conformal_tangential =
        std::nullopt) {
  using analytic_tags =
      tmpl::list<gr::Tags::InverseSpatialMetric<DataVector, 3>,
                 ::Tags::deriv<gr::Tags::SpatialMetric<DataVector, 3>,
                               tmpl::size_t<3>, Frame::Inertial>,
                 gr::Tags::Lapse<DataVector>, gr::Tags::Shift<DataVector, 3>,
                 gr::Tags::ExtrinsicCurvature<DataVector, 3>>;
  const auto solution_vars =
      call_with_dynamic_type<tuples::tagged_tuple_from_typelist<analytic_tags>,
                             Xcts::Solutions::all_analytic_solutions>(
          solution.get(), [&x](const auto* const local_solution) {
            return local_solution->variables(x, analytic_tags{});
          });
  const auto& inv_spatial_metric =
      get<gr::Tags::InverseSpatialMetric<DataVector, 3>>(solution_vars);
  const auto& deriv_spatial_metric =
      get<::Tags::deriv<gr::Tags::SpatialMetric<DataVector, 3>, tmpl::size_t<3>,
                        Frame::Inertial>>(solution_vars);
  const auto& lapse = get<gr::Tags::Lapse<DataVector>>(solution_vars);
  const auto& shift = get<gr::Tags::Shift<DataVector, 3>>(solution_vars);
  const auto& extrinsic_curvature =
      get<gr::Tags::ExtrinsicCurvature<DataVector, 3>>(solution_vars);
  // The passed-in face normal is normalized with the full conformal metric
  // (typically a superposition of isolated metrics). Therefore, we need to
  // normalized the face normal again with the isolated Kerr metric. Possible
  // optimization if this turns out to have a significant computational cost:
  // We could just re-use the face normal and the projected normal gradient
  // from the full conformal metric, since it's probably sufficiently close to
  // the isolated Kerr metric. However, the difference between the two metric
  // means that the expansion is not exactly zero when the excision surface
  // coincides with the isolated Kerr horizon, which users would probably
  // expect.
  TempBuffer<tmpl::list<::Tags::Tempi<0, 3>, ::Tags::TempScalar<1>,
                        ::Tags::TempI<2, 3>, ::Tags::TempIjj<3, 3>>>
      buffer{x.begin()->size()};
  auto& face_normal = get<::Tags::Tempi<0, 3>>(buffer);
  auto& face_normal_magnitude = get<::Tags::TempScalar<1>>(buffer);
  auto& face_normal_raised = get<::Tags::TempI<2, 3>>(buffer);
  auto& spatial_christoffel_second_kind = get<::Tags::TempIjj<3, 3>>(buffer);
  magnitude(make_not_null(&face_normal_magnitude), conformal_face_normal,
            inv_spatial_metric);
  face_normal = conformal_face_normal;
  for (size_t d = 0; d < 3; ++d) {
    face_normal.get(d) /= get(face_normal_magnitude);
  }
  get(face_normal_magnitude) *=
      get(unnormalized_conformal_face_normal_magnitude);
  raise_or_lower_index(make_not_null(&face_normal_raised), face_normal,
                       inv_spatial_metric);
  gr::christoffel_second_kind(make_not_null(&spatial_christoffel_second_kind),
                              deriv_spatial_metric, inv_spatial_metric);
  // Compute Theta = m^ij (D_i s_j - K_ij)
  // Use second output buffer as temporary memory
  DataVector& projection = get(*beta_orthogonal_correction);
  get(*expansion) = 0.;
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      projection = inv_spatial_metric.get(i, j) -
                   face_normal_raised.get(i) * face_normal_raised.get(j);
      // This first part is the same as `normal_gradient_term_curved` above
      get(*expansion) += projection * deriv_unnormalized_face_normal.get(i, j) /
                         get(face_normal_magnitude);
      for (size_t k = 0; k < 3; ++k) {
        get(*expansion) -= projection * face_normal.get(k) *
                           spatial_christoffel_second_kind.get(k, i, j);
      }
      // Additional extrinsic-curvature term
      get(*expansion) += projection * extrinsic_curvature.get(i, j);
    }
  }
  get(*expansion) *= -1.;
  // Compute epsilon = s_i (shift^i + v^i) - lapse in the comoving frame of the
  // black hole, and epsilon = s_i shift^i - lapse with `None` (where v = 0).
  // Note that the face normal points into the excised region, n_i = -s_i.
  for (size_t i = 0; i < 3; ++i) {
    solution_shift->get(i) = shift.get(i) + gsl::at(velocity, i);
  }
  if (negative_expansion_shift ==
      NegativeExpansionShift::ComovingWithTangential) {
    get(*beta_orthogonal_correction) = -get(lapse);
    return;
  }
  normal_dot_flux(beta_orthogonal_correction, face_normal, *solution_shift);
  get(*beta_orthogonal_correction) *= -1.;
  get(*beta_orthogonal_correction) -= get(lapse);
  if (negative_expansion_shift ==
          NegativeExpansionShift::ComovingWithConformalTangential and
      conformal_tangential.has_value()) {
    // Tangential shift P_K [beta_Kerr + v + Delta]. The frame rotation of the
    // background shift enters only through the rotation parameters (and hence
    // through the conformal Killing vectors). Use the magnitude buffer for
    // s_j V^j, since it's no longer needed.
    for (size_t i = 0; i < 3; ++i) {
      solution_shift->get(i) +=
          conformal_tangential->conformal_offset.get().get(i);
    }
    DataVector& normal_component = get(face_normal_magnitude);
    normal_component = get<0>(face_normal) * get<0>(*solution_shift) +
                       get<1>(face_normal) * get<1>(*solution_shift) +
                       get<2>(face_normal) * get<2>(*solution_shift);
    // The face normal points into the excised region, n = -s, so the
    // projector is the same with n
    for (size_t i = 0; i < 3; ++i) {
      solution_shift->get(i) -= normal_component * face_normal_raised.get(i);
    }
  }
}

// Add the rotation of the horizon generators of a black hole moving with
// velocity v,
//   R^i = (Lambda^-1)^i_j eps_jkl Omega^k Lambda^l_m x^m
//         / (gamma (1 - eps_jkl v^j Omega^k x^l)),
// to the shift excess. Here x are the centered coordinates and v is the
// velocity of the black hole, i.e. the boost velocity of the negative-expansion
// solution.
void add_boosted_rotation(
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess,
    const gsl::not_null<tnsr::I<DataVector, 3>*> rest_frame_x,
    const gsl::not_null<tnsr::I<DataVector, 3>*> rotation_at_rest_frame_x,
    const gsl::not_null<Scalar<DataVector>*> denominator,
    const std::array<double, 3>& rotation, const tnsr::I<DataVector, 3>& x,
    const std::array<double, 3>& velocity) {
  const double velocity_squared =
      square(velocity[0]) + square(velocity[1]) + square(velocity[2]);
  ASSERT(velocity_squared < 1.,
         "The velocity of the black hole must be slower than light to boost "
         "the horizon rotation, but it is "
             << "(" << velocity[0] << ", " << velocity[1] << ", " << velocity[2]
             << ") with magnitude " << sqrt(velocity_squared) << ".");
  const double lorentz_factor = 1. / sqrt(1. - velocity_squared);
  const auto contraction_matrix = sr::lorentz_contraction_matrix(velocity);
  const auto inverse_contraction_matrix =
      sr::inverse_lorentz_contraction_matrix(velocity);
  // Rest-frame coordinates X^i = Lambda^i_j x^j
  for (size_t i = 0; i < 3; ++i) {
    rest_frame_x->get(i) = contraction_matrix.get(i, 0) * get<0>(x);
    for (size_t j = 1; j < 3; ++j) {
      rest_frame_x->get(i) += contraction_matrix.get(i, j) * x.get(j);
    }
  }
  // Rigid rotation at the rest-frame coordinates, Omega x X, and the
  // denominator gamma (1 - v . (Omega x x))
  for (size_t i = 0; i < 3; ++i) {
    rotation_at_rest_frame_x->get(i) = 0.;
  }
  get(*denominator) = 0.;
  for (LeviCivitaIterator<3> it; it; ++it) {
    rotation_at_rest_frame_x->get(it[0]) +=
        it.sign() * gsl::at(rotation, it[1]) * rest_frame_x->get(it[2]);
    get(*denominator) += it.sign() * gsl::at(velocity, it[0]) *
                         gsl::at(rotation, it[1]) * x.get(it[2]);
  }
  get(*denominator) = lorentz_factor * (1. - get(*denominator));
  // Contract back and divide by the denominator
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      shift_excess->get(i) += inverse_contraction_matrix.get(i, j) *
                              rotation_at_rest_frame_x->get(j) /
                              get(*denominator);
    }
  }
}

template <Xcts::Geometry ConformalGeometry>
void apparent_horizon_impl(
    const gsl::not_null<Scalar<DataVector>*> conformal_factor_minus_one,
    const gsl::not_null<Scalar<DataVector>*>
        lapse_times_conformal_factor_minus_one,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess,
    const gsl::not_null<Scalar<DataVector>*> n_dot_conformal_factor_gradient,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient,
    const gsl::not_null<tnsr::I<DataVector, 3>*>
        n_dot_longitudinal_shift_excess,
    const std::array<double, 3>& center, const std::array<double, 3>& rotation,
    const std::optional<std::unique_ptr<elliptic::analytic_data::InitialGuess>>&
        solution_for_lapse,
    const std::optional<std::unique_ptr<elliptic::analytic_data::InitialGuess>>&
        solution_for_negative_expansion,
    const NegativeExpansionShift negative_expansion_shift,
    const tnsr::i<DataVector, 3>& face_normal,
    const tnsr::ij<DataVector, 3>& deriv_unnormalized_face_normal,
    const Scalar<DataVector>& face_normal_magnitude,
    const tnsr::I<DataVector, 3>& x_offcenter,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::I<DataVector, 3>& shift_background,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background,
    [[maybe_unused]] const std::optional<
        std::reference_wrapper<const tnsr::II<DataVector, 3>>>
        inv_conformal_metric,
    [[maybe_unused]] const std::optional<
        std::reference_wrapper<const tnsr::Ijj<DataVector, 3>>>
        conformal_christoffel_second_kind) {
  // Allocate some temporary memory
  TempBuffer<tmpl::list<::Tags::TempI<0, 3>, ::Tags::TempScalar<1>,
                        ::Tags::TempI<2, 3>, ::Tags::TempScalar<3>,
                        ::Tags::TempI<4, 3>, ::Tags::TempI<5, 3>>>
      buffer{face_normal.begin()->size()};
  // Center the coordinates
  tnsr::I<DataVector, 3>& x = get<::Tags::TempI<2, 3>>(buffer);
  x = x_offcenter;
  get<0>(x) -= center[0];
  get<1>(x) -= center[1];
  get<2>(x) -= center[2];
  // Note that the face normal points _out_ of the computational domain, i.e.
  // _into_ the excised region. It is opposite the conformal unit normal to the
  // horizon surface: \bar{s}_i = -n_i.
  tnsr::I<DataVector, 3>& face_normal_raised = get<::Tags::TempI<0, 3>>(buffer);
  if constexpr (ConformalGeometry == Xcts::Geometry::FlatCartesian) {
    get<0>(face_normal_raised) = get<0>(face_normal);
    get<1>(face_normal_raised) = get<1>(face_normal);
    get<2>(face_normal_raised) = get<2>(face_normal);
  } else {
    raise_or_lower_index(make_not_null(&face_normal_raised), face_normal,
                         inv_conformal_metric->get());
  }

  // Compute quantities for negative-expansion boundary conditions. We collect
  // all calls into the analytic solution in one place so it doesn't have to
  // compute intermediate quantities multiple times. Possible optimization:
  // Store the result in the DataBox and use it in repeated applications of the
  // boundary conditions.
  Scalar<DataVector>& expansion_of_solution =
      get<::Tags::TempScalar<3>>(buffer);
  Scalar<DataVector>& beta_orthogonal = get<::Tags::TempScalar<1>>(buffer);
  tnsr::I<DataVector, 3>& solution_shift = get<::Tags::TempI<4, 3>>(buffer);
  const bool conformal_tangential =
      solution_for_negative_expansion.has_value() and
      negative_expansion_shift ==
          NegativeExpansionShift::ComovingWithConformalTangential;
  std::optional<ConformalTangentialInput> conformal_tangential_input{};
  if (conformal_tangential) {
    // Deviation of the rotation parameters from their Kerr value,
    // Omega - Omega_Kerr with Omega_Kerr = -chi / (2 r_+), imposed with the
    // rotational conformal Killing vectors of the horizon of the Kerr solution:
    //   Delta^i = gamma^-1 L^i_j (Omega^j - Omega_Kerr^j)
    const auto kerr = kerr_parameters(*solution_for_negative_expansion.value());
    ASSERT(kerr.has_value(),
           "The negative-expansion solution must be a 'KerrSchild' or "
           "'SphericalKerrSchild' solution. This is checked when the boundary "
           "condition is constructed.");
    const double chi = magnitude(kerr->dimensionless_spin);
    const double r_plus = kerr->mass * (1. + sqrt(1. - square(chi)));
    const std::array<double, 3> rotation_offset =
        rotation + kerr->dimensionless_spin / (2. * r_plus);
    tnsr::I<DataVector, 3>& conformal_offset = get<::Tags::TempI<5, 3>>(buffer);
    if (rotation_offset == std::array<double, 3>{{0., 0., 0.}}) {
      for (size_t i = 0; i < 3; ++i) {
        conformal_offset.get(i) = 0.;
      }
    } else {
      // The generators are centered on the Kerr solution. Use the
      // `solution_shift` buffer for the coordinates, it is set below.
      tnsr::I<DataVector, 3>& x_kerr = solution_shift;
      for (size_t i = 0; i < 3; ++i) {
        x_kerr.get(i) = x.get(i) - gsl::at(kerr->center, i);
      }
      Xcts::horizon_conformal_rotation(
          make_not_null(&conformal_offset), x_kerr, rotation_offset, kerr->mass,
          kerr->dimensionless_spin, kerr->velocity, kerr->coordinates);
    }
    conformal_tangential_input =
        ConformalTangentialInput{std::cref(conformal_offset)};
  }
  if (solution_for_negative_expansion.has_value()) {
    negative_expansion_quantities(
        make_not_null(&expansion_of_solution), make_not_null(&beta_orthogonal),
        make_not_null(&solution_shift), *solution_for_negative_expansion,
        negative_expansion_shift,
        black_hole_velocity(**solution_for_negative_expansion,
                            negative_expansion_shift),
        x, face_normal, face_normal_magnitude, deriv_unnormalized_face_normal,
        conformal_tangential_input);
    ASSERT(max(get(expansion_of_solution)) <
               100.0 * std::numeric_limits<double>::epsilon(),
           "Expansion of solution is not negative everywhere.");
  }

  // Shift
  {
    if (solution_for_negative_expansion.has_value()) {
      get(beta_orthogonal) /= square(get(*conformal_factor_minus_one) + 1.);
    } else {
      get(beta_orthogonal) = 0.;
    }
    get(beta_orthogonal) +=
        (get(*lapse_times_conformal_factor_minus_one) + 1.) /
        cube(get(*conformal_factor_minus_one) + 1.);
    for (size_t i = 0; i < 3; ++i) {
      shift_excess->get(i) = -get(beta_orthogonal) * face_normal_raised.get(i) -
                             shift_background.get(i);
    }
  }
  // Rotation. At this point we're done with `beta_orthogonal`, and
  // `solution_shift` is only used below with `ComovingWithTangential` or
  // `ComovingWithConformalTangential`, so we can re-purpose their memory
  // buffers in the other modes.
  if (solution_for_negative_expansion.has_value() and
      negative_expansion_shift ==
          NegativeExpansionShift::ComovingWithBoostedTangential) {
    // The velocity of the black hole is the boost velocity of the
    // negative-expansion solution, which must be at rest in the comoving frame
    const auto kerr = kerr_parameters(*solution_for_negative_expansion.value());
    ASSERT(kerr.has_value(),
           "The negative-expansion solution must be a 'KerrSchild' or "
           "'SphericalKerrSchild' solution. This is checked when the boundary "
           "condition is constructed.");
    add_boosted_rotation(shift_excess,
                         make_not_null(&get<::Tags::TempI<4, 3>>(buffer)),
                         make_not_null(&get<::Tags::TempI<5, 3>>(buffer)),
                         make_not_null(&get<::Tags::TempScalar<1>>(buffer)),
                         rotation, x, kerr->velocity);
  } else if (conformal_tangential) {
    // Tangential shift of the solution in the comoving frame of the black hole
    // plus the conformal rotation offset, both projected with the Kerr normal
    // (computed by `negative_expansion_quantities`). It replaces the rigid
    // rotation.
    for (size_t i = 0; i < 3; ++i) {
      shift_excess->get(i) += solution_shift.get(i);
    }
  } else {
    for (LeviCivitaIterator<3> it; it; ++it) {
      shift_excess->get(it[0]) +=
          it.sign() * gsl::at(rotation, it[1]) * x.get(it[2]);
    }
  }
  // Full comoving shift of the negative-expansion solution. Its orthogonal part
  // s_i beta_co^i (with the unit normal s_i = psi^2 \bar{s}_i of the current
  // spatial metric) completes epsilon = s_i beta_co^i - lapse, of which
  // `negative_expansion_quantities` returned only the part -lapse. Its
  // tangential part tau^i = beta_co^i - \bar{s}^i \bar{s}_j beta_co^j is
  // projected with the same normal, so both parts recombine to beta_co^i.
  if (solution_for_negative_expansion.has_value() and
      negative_expansion_shift ==
          NegativeExpansionShift::ComovingWithTangential) {
    for (size_t i = 0; i < 3; ++i) {
      shift_excess->get(i) += solution_shift.get(i);
    }
  }

  // Conformal factor
  if constexpr (ConformalGeometry == Xcts::Geometry::FlatCartesian) {
    normal_gradient_term_flat_cartesian(
        n_dot_conformal_factor_gradient, face_normal,
        deriv_unnormalized_face_normal, face_normal_magnitude);
  } else {
    normal_gradient_term_curved(
        n_dot_conformal_factor_gradient,
        make_not_null(&get(get<::Tags::TempScalar<1>>(buffer))), face_normal,
        face_normal_raised, deriv_unnormalized_face_normal,
        face_normal_magnitude, *inv_conformal_metric,
        *conformal_christoffel_second_kind);
  }
  // At this point we're done with `face_normal_raised`, so we can re-purpose
  // the memory buffer.
  get(*n_dot_conformal_factor_gradient) *=
      -0.25 * (get(*conformal_factor_minus_one) + 1.);
  if (solution_for_negative_expansion.has_value()) {
    get(*n_dot_conformal_factor_gradient) -=
        0.25 * cube(get(*conformal_factor_minus_one) + 1.) *
        get(expansion_of_solution);
  }
  {
    tnsr::I<DataVector, 3>& n_dot_longitudinal_shift =
        get<::Tags::TempI<0, 3>>(buffer);
    normal_dot_flux(make_not_null(&n_dot_longitudinal_shift), face_normal,
                    longitudinal_shift_background);
    for (size_t i = 0; i < 3; ++i) {
      n_dot_longitudinal_shift.get(i) +=
          n_dot_longitudinal_shift_excess->get(i);
    }
    Scalar<DataVector>& nn_dot_longitudinal_shift =
        get<::Tags::TempScalar<1>>(buffer);
    normal_dot_flux(make_not_null(&nn_dot_longitudinal_shift), face_normal,
                    n_dot_longitudinal_shift);
    get(*n_dot_conformal_factor_gradient) +=
        -get(extrinsic_curvature_trace) *
            cube(get(*conformal_factor_minus_one) + 1.) / 6. +
        pow<4>(get(*conformal_factor_minus_one) + 1.) / 8. /
            (get(*lapse_times_conformal_factor_minus_one) + 1.) *
            get(nn_dot_longitudinal_shift);
  }

  // Lapse
  if (solution_for_lapse.has_value()) {
    using Binary =
        Xcts::AnalyticData::Binary<elliptic::analytic_data::AnalyticSolution,
                                   Xcts::Solutions::all_analytic_solutions>;
    // Evaluate isolated solutions at coordinates centered on the excision, but
    // evaluate the superposed binary data at the original coordinates
    const bool evaluate_centered =
        dynamic_cast<const Binary*>(solution_for_lapse.value().get()) ==
        nullptr;
    *lapse_times_conformal_factor_minus_one = call_with_dynamic_type<
        Scalar<DataVector>,
        tmpl::push_back<Xcts::Solutions::all_analytic_solutions, Binary>>(
        solution_for_lapse.value().get(),
        [&evaluate_centered, &x,
         &x_offcenter](const auto* const local_solution) {
          return get<Xcts::Tags::LapseTimesConformalFactorMinusOne<DataVector>>(
              local_solution->variables(
                  evaluate_centered ? x : x_offcenter,
                  tmpl::list<Xcts::Tags::LapseTimesConformalFactorMinusOne<
                      DataVector>>{}));
        });
  } else {
    get(*n_dot_lapse_times_conformal_factor_gradient) = 0.;
  }
}

template <Xcts::Geometry ConformalGeometry>
void linearized_apparent_horizon_impl(
    const gsl::not_null<Scalar<DataVector>*> conformal_factor_correction,
    const gsl::not_null<Scalar<DataVector>*>
        lapse_times_conformal_factor_correction,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_correction,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_conformal_factor_gradient_correction,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient_correction,
    const gsl::not_null<tnsr::I<DataVector, 3>*>
        n_dot_longitudinal_shift_correction,
    const std::array<double, 3>& center,
    const std::optional<std::unique_ptr<elliptic::analytic_data::InitialGuess>>&
        solution_for_lapse,
    const std::optional<std::unique_ptr<elliptic::analytic_data::InitialGuess>>&
        solution_for_negative_expansion,
    const NegativeExpansionShift negative_expansion_shift,
    const tnsr::i<DataVector, 3>& face_normal,
    const tnsr::ij<DataVector, 3>& deriv_unnormalized_face_normal,
    const Scalar<DataVector>& face_normal_magnitude,
    const tnsr::I<DataVector, 3>& x_offcenter,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background,
    const Scalar<DataVector>& conformal_factor_minus_one,
    const Scalar<DataVector>& lapse_times_conformal_factor_minus_one,
    const tnsr::I<DataVector, 3>& n_dot_longitudinal_shift_excess,
    [[maybe_unused]] const std::optional<
        std::reference_wrapper<const tnsr::II<DataVector, 3>>>
        inv_conformal_metric,
    [[maybe_unused]] const std::optional<
        std::reference_wrapper<const tnsr::Ijj<DataVector, 3>>>
        conformal_christoffel_second_kind) {
  // Allocate some temporary memory
  TempBuffer<tmpl::list<::Tags::TempI<0, 3>, ::Tags::TempScalar<1>,
                        ::Tags::TempScalar<2>, ::Tags::TempI<3, 3>>>
      buffer{face_normal.begin()->size()};

  // Negative-expansion quantities
  Scalar<DataVector>& expansion_of_solution =
      get<::Tags::TempScalar<2>>(buffer);
  Scalar<DataVector>& beta_orthogonal_correction =
      get<::Tags::TempScalar<1>>(buffer);
  if (solution_for_negative_expansion.has_value()) {
    // Center the coordinates
    tnsr::I<DataVector, 3>& x = get<::Tags::TempI<0, 3>>(buffer);
    x = x_offcenter;
    get<0>(x) -= center[0];
    get<1>(x) -= center[1];
    get<2>(x) -= center[2];
    // The shift of the solution (and hence the term added with
    // `ComovingWithTangential`) doesn't depend on the fields, so it doesn't
    // contribute to the linearization. The part of epsilon returned by
    // `negative_expansion_quantities` is divided by psi^2 in the nonlinear
    // condition, which gives the term -2 epsilon delta psi / psi^3 below.
    tnsr::I<DataVector, 3>& unused_solution_shift =
        get<::Tags::TempI<3, 3>>(buffer);
    negative_expansion_quantities(
        make_not_null(&expansion_of_solution),
        make_not_null(&beta_orthogonal_correction),
        make_not_null(&unused_solution_shift), *solution_for_negative_expansion,
        negative_expansion_shift,
        black_hole_velocity(**solution_for_negative_expansion,
                            negative_expansion_shift),
        x, face_normal, face_normal_magnitude, deriv_unnormalized_face_normal);
  }

  tnsr::I<DataVector, 3>& face_normal_raised = get<::Tags::TempI<0, 3>>(buffer);
  if constexpr (ConformalGeometry == Xcts::Geometry::FlatCartesian) {
    get<0>(face_normal_raised) = get<0>(face_normal);
    get<1>(face_normal_raised) = get<1>(face_normal);
    get<2>(face_normal_raised) = get<2>(face_normal);
  } else {
    raise_or_lower_index(make_not_null(&face_normal_raised), face_normal,
                         inv_conformal_metric->get());
  }

  // Shift
  {
    if (solution_for_negative_expansion.has_value()) {
      get(beta_orthogonal_correction) *=
          -2. * get(*conformal_factor_correction) /
          cube(get(conformal_factor_minus_one) + 1.);
    } else {
      get(beta_orthogonal_correction) = 0.;
    }
    get(beta_orthogonal_correction) +=
        get(*lapse_times_conformal_factor_correction) /
            cube(get(conformal_factor_minus_one) + 1.) -
        3. * (get(lapse_times_conformal_factor_minus_one) + 1.) /
            pow<4>(get(conformal_factor_minus_one) + 1.) *
            get(*conformal_factor_correction);
    for (size_t i = 0; i < 3; ++i) {
      shift_correction->get(i) =
          -get(beta_orthogonal_correction) * face_normal_raised.get(i);
    }
  }
  // At this point we're done with `beta_orthogonal_correction`, so we can
  // re-purpose the memory buffer.

  // Conformal factor
  if constexpr (ConformalGeometry == Xcts::Geometry::FlatCartesian) {
    normal_gradient_term_flat_cartesian(
        n_dot_conformal_factor_gradient_correction, face_normal,
        deriv_unnormalized_face_normal, face_normal_magnitude);
  } else {
    normal_gradient_term_curved(
        n_dot_conformal_factor_gradient_correction,
        make_not_null(&get(get<::Tags::TempScalar<1>>(buffer))), face_normal,
        face_normal_raised, deriv_unnormalized_face_normal,
        face_normal_magnitude, *inv_conformal_metric,
        *conformal_christoffel_second_kind);
  }
  // At this point we're done with `face_normal_raised`, so we can re-purpose
  // the memory buffer.
  get(*n_dot_conformal_factor_gradient_correction) *=
      -0.25 * get(*conformal_factor_correction);
  if (solution_for_negative_expansion.has_value()) {
    get(*n_dot_conformal_factor_gradient_correction) -=
        0.75 * square(get(conformal_factor_minus_one) + 1.) *
        get(expansion_of_solution) * get(*conformal_factor_correction);
  }
  {
    tnsr::I<DataVector, 3>& n_dot_longitudinal_shift =
        get<::Tags::TempI<0, 3>>(buffer);
    normal_dot_flux(make_not_null(&n_dot_longitudinal_shift), face_normal,
                    longitudinal_shift_background);
    for (size_t i = 0; i < 3; ++i) {
      n_dot_longitudinal_shift.get(i) += n_dot_longitudinal_shift_excess.get(i);
    }
    Scalar<DataVector>& nn_dot_longitudinal_shift =
        get<::Tags::TempScalar<1>>(buffer);
    normal_dot_flux(make_not_null(&nn_dot_longitudinal_shift), face_normal,
                    n_dot_longitudinal_shift);
    get(*n_dot_conformal_factor_gradient_correction) +=
        -0.5 * get(extrinsic_curvature_trace) *
            square(get(conformal_factor_minus_one) + 1.) *
            get(*conformal_factor_correction) +
        0.5 * pow<3>(get(conformal_factor_minus_one) + 1.) /
            (get(lapse_times_conformal_factor_minus_one) + 1.) *
            get(nn_dot_longitudinal_shift) * get(*conformal_factor_correction) -
        0.125 * pow<4>(get(conformal_factor_minus_one) + 1.) /
            square(get(lapse_times_conformal_factor_minus_one) + 1.) *
            get(nn_dot_longitudinal_shift) *
            get(*lapse_times_conformal_factor_correction);
  }
  {
    Scalar<DataVector>& nn_dot_longitudinal_shift_correction =
        get<::Tags::TempScalar<1>>(buffer);
    normal_dot_flux(make_not_null(&nn_dot_longitudinal_shift_correction),
                    face_normal, *n_dot_longitudinal_shift_correction);
    get(*n_dot_conformal_factor_gradient_correction) +=
        0.125 * pow<4>(get(conformal_factor_minus_one) + 1.) /
        (get(lapse_times_conformal_factor_minus_one) + 1.) *
        get(nn_dot_longitudinal_shift_correction);
  }

  // Lapse
  if (solution_for_lapse.has_value()) {
    get(*lapse_times_conformal_factor_correction) = 0.;
  } else {
    get(*n_dot_lapse_times_conformal_factor_gradient_correction) = 0.;
  }
}
}  // namespace

template <Xcts::Geometry ConformalGeometry>
void ApparentHorizon<ConformalGeometry>::apply(
    const gsl::not_null<Scalar<DataVector>*> conformal_factor_minus_one,
    const gsl::not_null<Scalar<DataVector>*>
        lapse_times_conformal_factor_minus_one,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess,
    const gsl::not_null<Scalar<DataVector>*> n_dot_conformal_factor_gradient,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient,
    const gsl::not_null<tnsr::I<DataVector, 3>*>
        n_dot_longitudinal_shift_excess,
    const tnsr::i<DataVector, 3>& /*deriv_conformal_factor*/,
    const tnsr::i<DataVector, 3>& /*deriv_lapse_times_conformal_factor*/,
    const tnsr::iJ<DataVector, 3>& /*deriv_shift_excess*/,
    const tnsr::i<DataVector, 3>& face_normal,
    const tnsr::ij<DataVector, 3>& deriv_unnormalized_face_normal,
    const Scalar<DataVector>& face_normal_magnitude,
    const tnsr::I<DataVector, 3>& x,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::I<DataVector, 3>& shift_background,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background) const {
  apparent_horizon_impl<ConformalGeometry>(
      conformal_factor_minus_one, lapse_times_conformal_factor_minus_one,
      shift_excess, n_dot_conformal_factor_gradient,
      n_dot_lapse_times_conformal_factor_gradient,
      n_dot_longitudinal_shift_excess, center_, rotation_, solution_for_lapse_,
      solution_for_negative_expansion_, negative_expansion_shift_, face_normal,
      deriv_unnormalized_face_normal, face_normal_magnitude, x,
      extrinsic_curvature_trace, shift_background,
      longitudinal_shift_background, std::nullopt, std::nullopt);
}

template <Xcts::Geometry ConformalGeometry>
void ApparentHorizon<ConformalGeometry>::apply(
    const gsl::not_null<Scalar<DataVector>*> conformal_factor_minus_one,
    const gsl::not_null<Scalar<DataVector>*>
        lapse_times_conformal_factor_minus_one,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess,
    const gsl::not_null<Scalar<DataVector>*> n_dot_conformal_factor_gradient,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient,
    const gsl::not_null<tnsr::I<DataVector, 3>*>
        n_dot_longitudinal_shift_excess,
    const tnsr::i<DataVector, 3>& /*deriv_conformal_factor*/,
    const tnsr::i<DataVector, 3>& /*deriv_lapse_times_conformal_factor*/,
    const tnsr::iJ<DataVector, 3>& /*deriv_shift_excess*/,
    const tnsr::i<DataVector, 3>& face_normal,
    const tnsr::ij<DataVector, 3>& deriv_unnormalized_face_normal,
    const Scalar<DataVector>& face_normal_magnitude,
    const tnsr::I<DataVector, 3>& x,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::I<DataVector, 3>& shift_background,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background,
    const tnsr::II<DataVector, 3>& inv_conformal_metric,
    const tnsr::Ijj<DataVector, 3>& conformal_christoffel_second_kind) const {
  apparent_horizon_impl<ConformalGeometry>(
      conformal_factor_minus_one, lapse_times_conformal_factor_minus_one,
      shift_excess, n_dot_conformal_factor_gradient,
      n_dot_lapse_times_conformal_factor_gradient,
      n_dot_longitudinal_shift_excess, center_, rotation_, solution_for_lapse_,
      solution_for_negative_expansion_, negative_expansion_shift_, face_normal,
      deriv_unnormalized_face_normal, face_normal_magnitude, x,
      extrinsic_curvature_trace, shift_background,
      longitudinal_shift_background, inv_conformal_metric,
      conformal_christoffel_second_kind);
}

template <Xcts::Geometry ConformalGeometry>
void ApparentHorizon<ConformalGeometry>::apply_linearized(
    const gsl::not_null<Scalar<DataVector>*> conformal_factor_correction,
    const gsl::not_null<Scalar<DataVector>*>
        lapse_times_conformal_factor_correction,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess_correction,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_conformal_factor_gradient_correction,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient_correction,
    const gsl::not_null<tnsr::I<DataVector, 3>*>
        n_dot_longitudinal_shift_excess_correction,
    const tnsr::i<DataVector, 3>& /*deriv_conformal_factor_correction*/,
    const tnsr::i<DataVector,
                  3>& /*deriv_lapse_times_conformal_factor_correction*/,
    const tnsr::iJ<DataVector, 3>& /*deriv_shift_excess_correction*/,
    const tnsr::i<DataVector, 3>& face_normal,
    const tnsr::ij<DataVector, 3>& deriv_unnormalized_face_normal,
    const Scalar<DataVector>& face_normal_magnitude,
    const tnsr::I<DataVector, 3>& x,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background,
    const Scalar<DataVector>& conformal_factor_minus_one,
    const Scalar<DataVector>& lapse_times_conformal_factor_minus_one,
    const tnsr::I<DataVector, 3>& n_dot_longitudinal_shift_excess) const {
  linearized_apparent_horizon_impl<ConformalGeometry>(
      conformal_factor_correction, lapse_times_conformal_factor_correction,
      shift_excess_correction, n_dot_conformal_factor_gradient_correction,
      n_dot_lapse_times_conformal_factor_gradient_correction,
      n_dot_longitudinal_shift_excess_correction, center_, solution_for_lapse_,
      solution_for_negative_expansion_, negative_expansion_shift_, face_normal,
      deriv_unnormalized_face_normal, face_normal_magnitude, x,
      extrinsic_curvature_trace, longitudinal_shift_background,
      conformal_factor_minus_one, lapse_times_conformal_factor_minus_one,
      n_dot_longitudinal_shift_excess, std::nullopt, std::nullopt);
}

template <Xcts::Geometry ConformalGeometry>
void ApparentHorizon<ConformalGeometry>::apply_linearized(
    const gsl::not_null<Scalar<DataVector>*> conformal_factor_correction,
    const gsl::not_null<Scalar<DataVector>*>
        lapse_times_conformal_factor_correction,
    const gsl::not_null<tnsr::I<DataVector, 3>*> shift_excess_correction,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_conformal_factor_gradient_correction,
    const gsl::not_null<Scalar<DataVector>*>
        n_dot_lapse_times_conformal_factor_gradient_correction,
    const gsl::not_null<tnsr::I<DataVector, 3>*>
        n_dot_longitudinal_shift_excess_correction,
    const tnsr::i<DataVector, 3>& /*deriv_conformal_factor_correction*/,
    const tnsr::i<DataVector,
                  3>& /*deriv_lapse_times_conformal_factor_correction*/,
    const tnsr::iJ<DataVector, 3>& /*deriv_shift_excess_correction*/,
    const tnsr::i<DataVector, 3>& face_normal,
    const tnsr::ij<DataVector, 3>& deriv_unnormalized_face_normal,
    const Scalar<DataVector>& face_normal_magnitude,
    const tnsr::I<DataVector, 3>& x,
    const Scalar<DataVector>& extrinsic_curvature_trace,
    const tnsr::II<DataVector, 3>& longitudinal_shift_background,
    const Scalar<DataVector>& conformal_factor_minus_one,
    const Scalar<DataVector>& lapse_times_conformal_factor_minus_one,
    const tnsr::I<DataVector, 3>& n_dot_longitudinal_shift_excess,
    const tnsr::II<DataVector, 3>& inv_conformal_metric,
    const tnsr::Ijj<DataVector, 3>& conformal_christoffel_second_kind) const {
  linearized_apparent_horizon_impl<ConformalGeometry>(
      conformal_factor_correction, lapse_times_conformal_factor_correction,
      shift_excess_correction, n_dot_conformal_factor_gradient_correction,
      n_dot_lapse_times_conformal_factor_gradient_correction,
      n_dot_longitudinal_shift_excess_correction, center_, solution_for_lapse_,
      solution_for_negative_expansion_, negative_expansion_shift_, face_normal,
      deriv_unnormalized_face_normal, face_normal_magnitude, x,
      extrinsic_curvature_trace, longitudinal_shift_background,
      conformal_factor_minus_one, lapse_times_conformal_factor_minus_one,
      n_dot_longitudinal_shift_excess, inv_conformal_metric,
      conformal_christoffel_second_kind);
}

template <Xcts::Geometry ConformalGeometry>
void ApparentHorizon<ConformalGeometry>::pup(PUP::er& p) {
  p | center_;
  p | rotation_;
  p | solution_for_lapse_;
  p | solution_for_negative_expansion_;
  p | negative_expansion_shift_;
}

template <Xcts::Geometry ConformalGeometry>
PUP::able::PUP_ID ApparentHorizon<ConformalGeometry>::my_PUP_ID = 0;  // NOLINT

template class ApparentHorizon<Xcts::Geometry::FlatCartesian>;
template class ApparentHorizon<Xcts::Geometry::Curved>;

}  // namespace Xcts::BoundaryConditions

template <>
Xcts::BoundaryConditions::NegativeExpansionShift
Options::create_from_yaml<Xcts::BoundaryConditions::NegativeExpansionShift>::
    create<void>(const Options::Option& options) {
  const auto type_read = options.parse_as<std::string>();
  if ("None" == type_read) {
    return Xcts::BoundaryConditions::NegativeExpansionShift::None;
  } else if ("Comoving" == type_read) {
    return Xcts::BoundaryConditions::NegativeExpansionShift::Comoving;
  } else if ("ComovingWithTangential" == type_read) {
    return Xcts::BoundaryConditions::NegativeExpansionShift::
        ComovingWithTangential;
  } else if ("ComovingWithBoostedTangential" == type_read) {
    return Xcts::BoundaryConditions::NegativeExpansionShift::
        ComovingWithBoostedTangential;
  } else if ("ComovingWithConformalTangential" == type_read) {
    return Xcts::BoundaryConditions::NegativeExpansionShift::
        ComovingWithConformalTangential;
  }
  PARSE_ERROR(options.context(),
              "Failed to convert \""
                  << type_read
                  << "\" to Xcts::BoundaryConditions::NegativeExpansionShift. "
                     "Must be one of 'None', 'Comoving', "
                     "'ComovingWithTangential', "
                     "'ComovingWithBoostedTangential' or "
                     "'ComovingWithConformalTangential'.");
}
