// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"

#include <array>
#include <boost/core/demangle.hpp>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <hdf5.h>
#include <iomanip>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <variant>
#include <vector>

#include "DataStructures/Tensor/EagerMath/CrossProduct.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "IO/H5/CheckH5.hpp"
#include "IO/H5/Dat.hpp"
#include "IO/H5/File.hpp"
#include "IO/H5/Helpers.hpp"
#include "IO/H5/Wrappers.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/KerrSolver.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "Utilities/ErrorHandling/Assert.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"
#include "Utilities/Overloader.hpp"
#include "Utilities/PrettyType.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing {

namespace {
// Euclidean cross product, using the flat-space `cross_product` on tensors
std::array<double, 3> cross(const std::array<double, 3>& a,
                            const std::array<double, 3>& b) {
  const auto result =
      cross_product(tnsr::I<double, 3>{a}, tnsr::I<double, 3>{b});
  return {{get<0>(result), get<1>(result), get<2>(result)}};
}

bool all_finite(const std::array<double, 3>& vector) {
  return std::isfinite(vector[0]) and std::isfinite(vector[1]) and
         std::isfinite(vector[2]);
}

std::string format_number(const double value) {
  std::ostringstream stream{};
  stream << std::setprecision(17) << value;
  return stream.str();
}

// Entries that describe how the work was split, not what was traced
bool excluded_from_cache_key(const std::string& key) {
  return key == "Rank" or key == "NumRanks" or key == "NumSamples" or
         key == "Batch" or key == "Batches";
}

std::string format_vector(const std::array<double, 3>& vector) {
  return "[" + format_number(vector[0]) + "," + format_number(vector[1]) + "," +
         format_number(vector[2]) + "]";
}

// Type name without namespaces and template arguments, e.g. "NumericData"
std::string bare_type_name(const std::string& type_name) {
  const std::string without_templates =
      type_name.substr(0, type_name.find('<'));
  const size_t colon = without_templates.rfind("::");
  return colon == std::string::npos ? without_templates
                                    : without_templates.substr(colon + 2);
}

// Background entries of the metadata (see `trace_beams`)
void add_background(const gsl::not_null<BeamMetadata*> metadata,
                    const BackgroundSpacetime& background_spacetime,
                    const std::string& background_id) {
  const std::string type_name =
      pretty_type::get_runtime_type_name(background_spacetime);
  metadata->text["BackgroundType"] = type_name;
  const auto identifier = background_identifier(background_spacetime);
  if (background_id.find_first_of("\r\n\0", 0, 3) != std::string::npos) {
    throw std::invalid_argument("Invalid background label");
  }
  const bool reusable = identifier.has_value();
  if (const auto* kerr =
          dynamic_cast<const WrappedGr<gr::Solutions::KerrSchild>*>(
              &background_spacetime)) {
    const auto& boost = kerr->wrapped_solution().boost_velocity();
    metadata->numbers["BackgroundBoostX"] = boost[0];
    metadata->numbers["BackgroundBoostY"] = boost[1];
    metadata->numbers["BackgroundBoostZ"] = boost[2];
  }
  if (identifier.has_value()) {
    metadata->text["Background"] = identifier.value();
    if (not background_id.empty()) {
      metadata->text["BackgroundLabel"] = background_id;
    }
  } else if (background_id.empty() or background_id == type_name or
             background_id == bare_type_name(type_name)) {
    // Only the type is known, so cached beams can't be matched to the data
    metadata->text["Background"] = type_name;
  } else {
    metadata->text["Background"] = background_id;
  }
  metadata->numbers["CacheReusable"] = reusable ? 1.0 : 0.0;
}

// Require the complete analytic identifier emitted by background_identifier.
bool valid_kerr_name(std::string_view name) {
  for (const std::string_view prefix :
       {"KerrSchild(Mass=", ",Spin=[", ",", ",", "],Center=[", ",", ","}) {
    if (not name.starts_with(prefix)) {
      return false;
    }
    name.remove_prefix(prefix.size());
    double value = 0.;
    const auto [end, error] =
        std::from_chars(name.data(), name.data() + name.size(), value);
    if (error != std::errc{} or not std::isfinite(value) or
        (prefix == "KerrSchild(Mass=" and value <= 0.)) {
      return false;
    }
    name.remove_prefix(static_cast<size_t>(end - name.data()));
  }
  return name == "])";
}

bool is_sky_entry(const std::string& key) { return key.rfind("Sky", 0) == 0; }

// Keep the entire original identity for an untouched solver. New identities
// carry redundant versioned semantics so a partial table cannot be reused.
bool valid_solver(const BeamMetadata& metadata) {
  const auto& t = metadata.text;
  const auto& n = metadata.numbers;
  const auto field = [&](const char* key) {
    return t.contains(key) ? t.at(key) : std::string{};
  };
  const auto solver = field("Solver");
  if (!solver.starts_with("Bohn21/v2"))
    return !t.contains("RateBackend") && !t.contains("DerivativeMethod") &&
           !t.contains("ErrorNorm") && !t.contains("Startup") &&
           !n.contains("AngularAbsTol") && !n.contains("AngularRelTol") &&
           !n.contains("PhysicalLength");
  const bool compact = field("RateBackend") == "CompactKerr";
  const bool physical = field("ErrorNorm") == "PhysicalRowsSqrt2";
  if ((!compact && field("RateBackend") != "Legacy") ||
      (!physical && field("ErrorNorm") != "StoredComponents") ||
      (!compact && !physical))
    return false;
  if (solver !=
          "Bohn21/v2/" + field("RateBackend") + "/" + field("ErrorNorm") ||
      (compact ? (field("DerivativeMethod") != "DirectionalAD" and
                  field("DerivativeMethod") != "InternalF1")
               : field("DerivativeMethod") != "CenteredStencil") ||
      field("Startup") != (physical ? "LengthScaled/v1" : "Legacy/v1"))
    return false;
  for (const char* key : {"AbsTol", "RelTol", "AngularAbsTol", "AngularRelTol",
                          "LengthScale", "PhysicalLength"}) {
    if (!n.contains(key) || !std::isfinite(n.at(key)) || n.at(key) <= 0.)
      return false;
  }
  if (compact && field("Background") != "Minkowski") {
    if (!valid_kerr_name(field("Background")))
      return false;
    for (const char* key :
         {"BackgroundBoostX", "BackgroundBoostY", "BackgroundBoostZ"})
      if (!n.contains(key) || n.at(key) != 0.)
        return false;
  }
  return physical || (n.at("AngularAbsTol") == n.at("AbsTol") &&
                      n.at("AngularRelTol") == n.at("RelTol") &&
                      n.at("PhysicalLength") == 1.);
}

BeamMetadata make_metadata(const RayTracer_detail::ResolvedSolver& solver,
                           const Camera& camera, const size_t frame,
                           const size_t rank, const size_t num_ranks,
                           const size_t num_samples,
                           const TraceOptions& options,
                           const LightBeamOptions& beam_options,
                           const size_t batch) {
  BeamMetadata metadata{};
  auto& text = metadata.text;
  auto& numbers = metadata.numbers;
  const double nan = std::numeric_limits<double>::quiet_NaN();

  text["SchemaName"] = "SpECTRE RayTracer beams";
  text["Units"] =
      "Lengths and times in the code units of the background spacetime "
      "(G = c = 1). Angles in radians. Pixel indices and offsets in output "
      "pixels. Energies relative to the unit energy the camera measures.";
  text["CoordinateFrame"] =
      "Inertial: the asymptotically Cartesian coordinates of the background. "
      "Products of positions and directions are Euclidean.";
  text["SamplingConvention"] =
      "Pixel index (i_right, i_down) = (RayIndex mod ResolutionRight + "
      "OffsetRight, floor(RayIndex / ResolutionRight) + OffsetDown). Screen "
      "coordinate s_m = 2 (i_m + b) / M_m - 1 with b = 1/2 and M_m = N_m if "
      "CenterRays, else b = 0 and M_m = N_m - 1. The pixel matrix is the "
      "nominal one of the output grid at the displaced center.";
  text["Solver"] =
      "Dormand-Prince 5(4) with dense output on the 21-state light beam "
      "(trace_light_beams) with centered-stencil column rates. Readout at "
      "the dense root of the first outward crossing of the target sphere.";
  if (solver.hole || options.solver.physical) {
    const bool physical = options.solver.physical.has_value();
    text["RateBackend"] = solver.hole ? "CompactKerr" : "Legacy";
    text["DerivativeMethod"] =
        solver.hole ? (options.solver.beam_method == KerrBeamMethod::Internal
                           ? "InternalF1"
                           : "DirectionalAD")
                    : "CenteredStencil";
    text["ErrorNorm"] = physical ? "PhysicalRowsSqrt2" : "StoredComponents";
    text["Startup"] = physical ? "LengthScaled/v1" : "Legacy/v1";
    text["Solver"] =
        "Bohn21/v2/" + text["RateBackend"] + "/" + text["ErrorNorm"];
    numbers["PhysicalLength"] = physical ? solver.length : 1.;
    numbers["AngularAbsTol"] = physical ? solver.angular_abs : options.abs_tol;
    numbers["AngularRelTol"] = physical ? solver.angular_rel : options.rel_tol;
  }
  text["ArrayOrder"] =
      "Row-major (C order). S[i][A] = dn^i/dq^A has shape 3x2, "
      "A[A][m] = dq^A/dp^m has shape 2x2, C[A][k] is component k of the "
      "launch axis c_A. Flattened columns are Sx1, Sx2, Sy1, Sy2, Sz1, Sz2 "
      "and A11, A12, A21, A22.";
  text["Orientation"] =
      "Launch axes satisfy c_1 x c_2 = nu, with c_1 = right and c_2 = down at "
      "the screen center. Pixel offsets p^m point right and down. "
      "AngularDeterminant = det J = n . (S_1 x S_2), which is +1 in flat "
      "spacetime for a static camera.";
  text["LaunchBasis"] =
      "Camera rest frame with components (right, forward, up), right x up = "
      "-forward.";
  text["SourceBasis"] =
      "e_1 = (b - n (n . b)) / |b - n (n . b)| for the unit Cartesian axis b "
      "least aligned with n (smallest |n^k|, ties to the lowest k), "
      "e_2 = n x e_1. J_aA = sum_i e_a^i S^i_A.";

  std::visit(
      Overloader{
          [&](const PerspectiveProjection& projection) {
            text["Projection"] = "Perspective(OpeningAngle)";
            numbers["ProjectionParameter0"] = projection.opening_angle[0];
            numbers["ProjectionParameter1"] = projection.opening_angle[1];
          },
          [&](const OrthographicProjection& projection) {
            text["Projection"] = "Orthographic(Extent)";
            numbers["ProjectionParameter0"] = projection.extent[0];
            numbers["ProjectionParameter1"] = projection.extent[1];
          },
          [&](const SphericalProjection& projection) {
            text["Projection"] = "Spherical(AngularExtent)";
            numbers["ProjectionParameter0"] = projection.angular_extent[0];
            numbers["ProjectionParameter1"] = projection.angular_extent[1];
          }},
      camera.projection());

  numbers["SchemaVersion"] = static_cast<double>(beam_schema_version);
  numbers["Frame"] = RayTracer_detail::table_index(frame, "Frame");
  numbers["Epoch"] = camera.time();
  const std::array<std::string, 3> spatial_names{{"X", "Y", "Z"}};
  const std::array<std::string, 4> spacetime_names{{"T", "X", "Y", "Z"}};
  for (size_t i = 0; i < 3; ++i) {
    numbers["CameraPosition" + gsl::at(spatial_names, i)] =
        camera.position().get(i);
    numbers["CameraVelocity" + gsl::at(spatial_names, i)] =
        gsl::at(camera.velocity(), i);
  }
  for (size_t a = 0; a < 4; ++a) {
    const auto& name = gsl::at(spacetime_names, a);
    numbers["CameraFourVelocity" + name] = camera.four_velocity().get(a);
    numbers["CameraForward" + name] = camera.direction().get(a);
    numbers["CameraUp" + name] = camera.up().get(a);
    numbers["CameraRight" + name] = camera.right().get(a);
  }
  numbers["ResolutionRight"] =
      RayTracer_detail::table_index(camera.resolution()[0], "ResolutionRight");
  numbers["ResolutionDown"] =
      RayTracer_detail::table_index(camera.resolution()[1], "ResolutionDown");
  numbers["CenterRays"] = camera.center_rays() ? 1.0 : 0.0;
  numbers["OnlyUpperHalf"] = camera.only_upper_half() ? 1.0 : 0.0;
  numbers["NumRays"] =
      RayTracer_detail::table_index(camera.num_rays(frame), "NumRays");
  numbers["IntegrationTime"] = camera.integration_time();
  numbers["TargetRadius"] = beam_options.target_radius;
  numbers["EscapeRadius"] = options.escape_radius.value_or(nan);
  numbers["AbsTol"] = options.abs_tol;
  numbers["RelTol"] = options.rel_tol;
  numbers["MaxRedshift"] = options.max_redshift;
  numbers["LengthScale"] = beam_options.length_scale;
  numbers["StencilScale"] = beam_options.stencil_scale;
  numbers["MaxStencilRetries"] = RayTracer_detail::table_index(
      beam_options.max_stencil_retries, "MaxStencilRetries");
  numbers["PoleTolerance"] = beam_options.pole_tolerance;
  numbers["GrazingTolerance"] = beam_options.grazing_tolerance;
  numbers["NumCrossingSamples"] = RayTracer_detail::table_index(
      beam_options.num_crossing_samples, "NumCrossingSamples");
  numbers["Rank"] = RayTracer_detail::table_index(rank, "Rank");
  numbers["NumRanks"] = RayTracer_detail::table_index(num_ranks, "NumRanks");
  numbers["NumSamples"] =
      RayTracer_detail::table_index(num_samples, "NumSamples");
  numbers["Batch"] = RayTracer_detail::table_index(batch, "Batch");
  return metadata;
}
}  // namespace

BeamTable::BeamTable(const size_t num_samples)
    : ray_index("RayIndex", RayTracer_detail::checked_rows(num_samples)),
      sample_id("SampleId", num_samples),
      pixel_offset("PixelOffset", num_samples),
      ray_status("RayStatus", num_samples),
      beam_status("BeamStatus", num_samples),
      time("Time", num_samples),
      state("State", num_samples),
      launch_energy("LaunchEnergy", num_samples),
      sky_direction("SkyDirection", num_samples),
      sky_jacobian("SkyJacobian", num_samples),
      pixel_jacobian("PixelJacobian", num_samples),
      launch_direction("LaunchDirection", num_samples),
      launch_axes("LaunchAxes", num_samples),
      angular_determinant("AngularDeterminant", num_samples) {}

std::array<std::array<double, 3>, 2> oriented_source_basis(
    const std::array<double, 3>& n) {
  size_t axis = 0;
  for (size_t k = 1; k < 3; ++k) {
    if (std::abs(gsl::at(n, k)) < std::abs(gsl::at(n, axis))) {
      axis = k;
    }
  }
  std::array<double, 3> e1{{0.0, 0.0, 0.0}};
  gsl::at(e1, axis) = 1.0;
  e1 = e1 - n * gsl::at(n, axis);
  e1 = e1 / magnitude(e1);
  return {{e1, cross(n, e1)}};
}

std::array<std::array<double, 2>, 2> angular_jacobian(
    const std::array<double, 3>& n,
    const std::array<std::array<double, 3>, 2>& sky_jacobian) {
  const auto basis = oriented_source_basis(n);
  std::array<std::array<double, 2>, 2> result{};
  for (size_t a = 0; a < 2; ++a) {
    for (size_t b = 0; b < 2; ++b) {
      gsl::at(gsl::at(result, a), b) =
          dot(gsl::at(basis, a), gsl::at(sky_jacobian, b));
    }
  }
  return result;
}

std::vector<std::string> beam_table_legend() {
  return {"RayIndex",
          "SampleId",
          "OffsetRight",
          "OffsetDown",
          "RayStatus",
          "CentralValid",
          "BeamValid",
          "BeamReason",
          "Time",
          "X",
          "Y",
          "Z",
          "Px",
          "Py",
          "Pz",
          "L",
          "LaunchEnergy",
          "Nx",
          "Ny",
          "Nz",
          "Sx1",
          "Sx2",
          "Sy1",
          "Sy2",
          "Sz1",
          "Sz2",
          "A11",
          "A12",
          "A21",
          "A22",
          "NuRight",
          "NuForward",
          "NuUp",
          "C1Right",
          "C1Forward",
          "C1Up",
          "C2Right",
          "C2Forward",
          "C2Up",
          "AngularDeterminant"};
}

std::optional<std::string> background_identifier(
    const BackgroundSpacetime& background_spacetime) {
  std::optional<std::string> result = std::nullopt;
  tmpl::for_each<analytic_background_spacetimes>([&](auto background_type_v) {
    using Derived = tmpl::type_from<decltype(background_type_v)>;
    if (typeid(background_spacetime) != typeid(Derived)) {
      return;
    }
    if constexpr (std::is_same_v<Derived,
                                 WrappedGr<gr::Solutions::KerrSchild>>) {
      const auto& solution =
          static_cast<const Derived&>(background_spacetime).wrapped_solution();
      result = "KerrSchild(Mass=" + format_number(solution.mass()) +
               ",Spin=" + format_vector(solution.dimensionless_spin()) +
               ",Center=" + format_vector(solution.center()) + ")";
    } else if constexpr (std::is_same_v<
                             Derived, WrappedGr<gr::Solutions::Minkowski<3>>>) {
      result = "Minkowski";
    }
    // Other backgrounds, e.g. numeric data, depend on the content of files
  });
  return result;
}

bool beam_cache_reusable(const BeamMetadata& metadata) {
  if (!valid_solver(metadata))
    return false;
  const auto entry = metadata.numbers.find("CacheReusable");
  if (entry == metadata.numbers.end() or entry->second != 1.0 or
      not metadata.text.contains("Background") or
      not metadata.text.contains("BackgroundType")) {
    return false;
  }
  const auto& type = metadata.text.at("BackgroundType");
  const auto& name = metadata.text.at("Background");
  if (name == "Minkowski") {
    return type == boost::core::demangle(
                       typeid(WrappedGr<gr::Solutions::Minkowski<3>>).name());
  }
  if (type != boost::core::demangle(
                  typeid(WrappedGr<gr::Solutions::KerrSchild>).name()) or
      not valid_kerr_name(name)) {
    return false;
  }
  double speed_squared = 0.0;
  for (const auto* field :
       {"BackgroundBoostX", "BackgroundBoostY", "BackgroundBoostZ"}) {
    const auto it = metadata.numbers.find(field);
    if (it == metadata.numbers.end()) {
      return false;
    }
    if (not(std::abs(it->second) < 1.)) {
      return false;
    }
    speed_squared += it->second * it->second;
  }
  return speed_squared < 1.0;
}

std::string beam_cache_key(const BeamMetadata& metadata) {
  // Merge both maps so the key is sorted by name across them
  std::map<std::string, std::string> entries{};
  for (const auto& [key, value] : metadata.text) {
    if (not excluded_from_cache_key(key) and not is_sky_entry(key)) {
      entries[key] = value;
    }
  }
  for (const auto& [key, value] : metadata.numbers) {
    if (not excluded_from_cache_key(key) and not is_sky_entry(key)) {
      entries[key] = format_number(value);
    }
  }
  std::string result{};
  for (const auto& [key, value] : entries) {
    result += key + "=" + value + "\n";
  }
  return result;
}

BeamTable RayTracer_detail::beam_table(
    const std::vector<BeamSample>& local_samples,
    const std::vector<size_t>& sample_ids, const std::vector<LightBeam>& beams,
    const size_t rank) {
  const size_t num_local = beams.size();
  BeamTable table{num_local};
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (size_t p = 0; p < num_local; ++p) {
    const auto& beam = beams[p];
    table.ray_index(p) = local_samples[p].ray_index;
    table.sample_id(p) = sample_ids[p];
    table.ray_status(p) = beam.ray_status;
    table.beam_status(p) = beam.status;
    table.time(p) = beam.crossing_time;
    table.launch_energy(p) = beam.launch_energy;
    for (size_t m = 0; m < 2; ++m) {
      table.pixel_offset(p, m) = gsl::at(local_samples[p].pixel_offset, m);
    }
    for (size_t r = 0; r < num_vars; ++r) {
      table.state(p, r) = gsl::at(beam.crossing_state, r);
    }
    for (size_t i = 0; i < 3; ++i) {
      table.sky_direction(p, i) = gsl::at(beam.sky_direction, i);
      table.launch_direction(p, i) = gsl::at(beam.screen.direction, i);
      for (size_t a = 0; a < 2; ++a) {
        table.sky_jacobian(p, i, a) = gsl::at(gsl::at(beam.sky_jacobian, a), i);
        table.launch_axes(p, a, i) =
            gsl::at(gsl::at(beam.screen.tangents, a), i);
      }
    }
    for (size_t a = 0; a < 2; ++a) {
      for (size_t m = 0; m < 2; ++m) {
        table.pixel_jacobian(p, a, m) =
            gsl::at(gsl::at(beam.screen.pixel_jacobian, a), m);
      }
    }
    // Launch handedness c_1 x c_2 = nu
    const auto& tangents = beam.screen.tangents;
    if (not beam.screen.degenerate_pole and all_finite(tangents[0]) and
        all_finite(tangents[1]) and
        not(dot(cross(tangents[0], tangents[1]), beam.screen.direction) >
            0.5)) {
      ERROR("The launch axes of sample "
            << p << " on rank " << rank
            << " are not right-handed: c_1 x c_2 . nu = "
            << dot(cross(tangents[0], tangents[1]), beam.screen.direction));
    }
    const auto& n = beam.sky_direction;
    const auto& sky_jacobian = beam.sky_jacobian;
    if (beam.status == LightBeamStatus::Valid and all_finite(n) and
        all_finite(sky_jacobian[0]) and all_finite(sky_jacobian[1])) {
      const auto jacobian = angular_jacobian(n, sky_jacobian);
      table.angular_determinant(p) =
          jacobian[0][0] * jacobian[1][1] - jacobian[0][1] * jacobian[1][0];
    } else {
      table.angular_determinant(p) = nan;
    }
  }

  return table;
}

BeamFrame trace_beams(
    const gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    const gsl::not_null<Camera*> camera_ptr, const size_t frame,
    const size_t rank, const size_t num_ranks, const TraceOptions& options,
    const LightBeamOptions& beam_options,
    const std::optional<std::vector<BeamSample>>& samples,
    const std::string& background_id,
    const std::optional<std::string>& output_file_name, const size_t batch) {
  const auto solver = RayTracer_detail::resolve_solver(
      *background_spacetime_ptr, options, true);
  if (num_ranks == 0 or rank >= num_ranks) {
    ERROR("Rank " << rank << " is out of range for " << num_ranks << " ranks.");
  }
  auto& camera = *camera_ptr;
  const size_t num_rays = camera.num_rays(frame);
  RayTracer_detail::table_index(num_rays, "NumRays");
  RayTracer_detail::table_index(camera.resolution()[1], "ResolutionDown");
  RayTracer_detail::table_index(frame, "Frame");
  RayTracer_detail::table_index(batch, "Batch");
  RayTracer_detail::table_index(num_ranks, "NumRanks");
  RayTracer_detail::table_index(beam_options.max_stencil_retries,
                                "MaxStencilRetries");
  RayTracer_detail::table_index(beam_options.num_crossing_samples,
                                "NumCrossingSamples");
  RayTracer_detail::table_index(samples ? samples->size() : num_rays,
                                "NumSamples");
  const size_t width = camera.resolution()[0];
  const auto [first_ray, num_rays_this_rank] =
      partition_ranks(num_rays, rank, num_ranks);

  // Select the samples of this rank. Automatic sample IDs count the samples
  // of each parent pixel in the global list, so they don't depend on the
  // partition. Every rank checks the whole list, so all ranks agree on errors.
  std::vector<BeamSample> local_samples{};
  std::vector<size_t> sample_ids{};
  size_t num_samples = num_rays;
  if (samples.has_value()) {
    num_samples = samples->size();
    const bool explicit_ids =
        not samples->empty() and samples->front().sample_id.has_value();
    std::map<std::pair<size_t, size_t>, std::array<double, 2>> offsets{};
    std::map<size_t, size_t> counts{};
    for (size_t s = 0; s < samples->size(); ++s) {
      const auto& sample = (*samples)[s];
      if (sample.ray_index >= num_rays) {
        ERROR("Sample " << s << " has ray index " << sample.ray_index
                        << " but the frame has only " << num_rays << " rays.");
      }
      if (not(std::isfinite(sample.pixel_offset[0]) and
              std::isfinite(sample.pixel_offset[1]))) {
        ERROR("Sample " << s << " has a non-finite pixel offset ("
                        << sample.pixel_offset[0] << ", "
                        << sample.pixel_offset[1] << ").");
      }
      if (sample.sample_id.has_value() != explicit_ids) {
        ERROR("Either all samples or none must have a sample ID, but sample 0 "
              << (explicit_ids ? "has" : "has none") << " and sample " << s
              << (explicit_ids ? " has none." : " has one."));
      }
      if (output_file_name and explicit_ids) {
        RayTracer_detail::table_index(*sample.sample_id, "SampleId");
      }
      if (explicit_ids) {
        const auto [entry, inserted] = offsets.emplace(
            std::pair{sample.ray_index, sample.sample_id.value()},
            sample.pixel_offset);
        if (not inserted) {
          const auto& other = entry->second;
          ERROR("Sample " << s << " repeats ray index " << sample.ray_index
                          << " and sample ID " << sample.sample_id.value()
                          << (other == sample.pixel_offset
                                  ? " with the same offset."
                                  : " with inconsistent offsets")
                          << " (" << other[0] << ", " << other[1] << ") and ("
                          << sample.pixel_offset[0] << ", "
                          << sample.pixel_offset[1] << ").");
        }
      }
      if (sample.ray_index >= first_ray and
          sample.ray_index < first_ray + num_rays_this_rank) {
        local_samples.push_back(sample);
        sample_ids.push_back(explicit_ids ? sample.sample_id.value()
                                          : counts[sample.ray_index]++);
      }
    }
  } else {
    RayTracer_detail::checked_rows(num_rays_this_rank);
    if (num_rays_this_rank > std::vector<LightBeam>{}.max_size()) {
      throw std::overflow_error("Too many light beams");
    }
    for (size_t i = 0; i < num_rays_this_rank; ++i) {
      local_samples.emplace_back(first_ray + i,
                                 std::array<double, 2>{{0.0, 0.0}});
      sample_ids.push_back(0);
    }
  }

  // Launch only depends on the parent pixel and the offset
  const size_t num_local = local_samples.size();
  std::vector<std::array<double, 2>> pixel_indices(num_local);
  for (size_t p = 0; p < num_local; ++p) {
    pixel_indices[p] = RayTracer_detail::pixel_index(local_samples[p], width);
  }
  const auto beams =
      trace_light_beams(background_spacetime_ptr, camera_ptr, frame,
                        pixel_indices, options, beam_options);

  BeamFrame result{};
  result.table =
      RayTracer_detail::beam_table(local_samples, sample_ids, beams, rank);
  result.metadata = make_metadata(solver, camera, frame, rank, num_ranks,
                                  num_samples, options, beam_options, batch);
  add_background(make_not_null(&result.metadata), *background_spacetime_ptr,
                 background_id);
  if (output_file_name.has_value()) {
    write_beams(output_file_name.value(), frame, result);
  }
  return result;
}

BeamMetadata beam_metadata(
    const gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    const gsl::not_null<Camera*> camera_ptr, const size_t frame,
    const TraceOptions& options, const LightBeamOptions& beam_options,
    const std::string& background_id) {
  auto& background_spacetime = *background_spacetime_ptr;
  auto& camera = *camera_ptr;
  if (frame >= camera.num_frames()) {
    throw std::invalid_argument("Invalid camera frame");
  }
  RayTracer_detail::table_index(camera.num_rays(frame), "NumRays");
  RayTracer_detail::table_index(frame, "Frame");
  const auto solver =
      RayTracer_detail::resolve_solver(background_spacetime, options, true);
  // Same initialization as `trace_light_beams`, which sets the camera tetrad
  background_spacetime.initialize(camera.time_bounds(frame));
  camera.initialize(frame, background_spacetime);
  auto metadata =
      make_metadata(solver, camera, frame, 0, 1, 0, options, beam_options, 0);
  add_background(make_not_null(&metadata), background_spacetime, background_id);
  return metadata;
}

void write_beams(const std::string& file_name, const size_t frame,
                 const BeamFrame& beams) {
  if (!valid_solver(beams.metadata))
    throw std::invalid_argument("Inconsistent beam solver metadata");
  const auto& table = beams.table;
  const std::string subfile_name = "Beams/Frame" + std::to_string(frame);
  const auto legend = beam_table_legend();
  const auto& numbers = beams.metadata.numbers;
  for (const auto extent :
       {table.sample_id.extent(0), table.pixel_offset.extent(0),
        table.ray_status.extent(0), table.beam_status.extent(0),
        table.time.extent(0), table.state.extent(0),
        table.launch_energy.extent(0), table.sky_direction.extent(0),
        table.sky_jacobian.extent(0), table.pixel_jacobian.extent(0),
        table.launch_direction.extent(0), table.launch_axes.extent(0),
        table.angular_determinant.extent(0)}) {
    if (extent != table.size()) {
      throw std::invalid_argument("Inconsistent beam view extents");
    }
  }
  for (const auto* name : {"Frame", "ResolutionRight", "ResolutionDown",
                           "NumRays", "MaxStencilRetries", "NumCrossingSamples",
                           "Rank", "NumRanks", "NumSamples", "Batch"}) {
    const double value = numbers.at(name);
    if (not(value >= 0 and value < 0x1p53 and value == std::floor(value))) {
      throw std::invalid_argument(std::string{name} + "=" +
                                  format_number(value) +
                                  " must be an integer in [0, 2^53)");
    }
  }
  if (numbers.at("Frame") != RayTracer_detail::table_index(frame, "Frame") or
      numbers.at("Rank") >= numbers.at("NumRanks") or
      numbers.at("NumSamples") <
          RayTracer_detail::table_index(table.size(), "NumSamples")) {
    throw std::invalid_argument("Inconsistent beam frame, rank or count");
  }
  const auto width = numbers.at("ResolutionRight");
  const auto height = numbers.at("ResolutionDown");
  const double rows =
      numbers.at("OnlyUpperHalf") == 1.0 ? std::ceil(height / 2.0) : height;
  if (width == 0.0 or rows == 0.0 or width * rows != numbers.at("NumRays")) {
    throw std::invalid_argument("Inconsistent beam resolution and NumRays");
  }
  std::set<std::pair<size_t, size_t>> keys{};
  for (size_t i = 0; i < table.size(); ++i) {
    const auto parent = table.ray_index(i);
    const auto id = table.sample_id(i);
    if (not std::isfinite(table.pixel_offset(i, 0)) or
        not std::isfinite(table.pixel_offset(i, 1))) {
      throw std::invalid_argument("Non-finite pixel offset");
    }
    RayTracer_detail::table_index(id, "SampleId");
    if (RayTracer_detail::table_index(parent, "RayIndex") >=
            numbers.at("NumRays") or
        not keys.emplace(parent, id).second) {
      throw std::invalid_argument(
          "Invalid or repeated RayIndex=" + std::to_string(parent) +
          ", SampleId=" + std::to_string(id));
    }
  }
  {
    h5::H5File<h5::AccessType::ReadWrite> h5file(file_name, true);
    auto& datfile =
        h5file.insert<h5::Dat>(subfile_name, legend, beam_schema_version);
    std::vector<std::vector<double>> rows(table.size(),
                                          std::vector<double>(legend.size()));
    for (size_t p = 0; p < table.size(); ++p) {
      auto& row = rows[p];
      size_t column = 0;
      const auto push = [&row, &column](const double value) {
        row[column] = value;
        ++column;
      };
      const double time = table.time(p);
      push(static_cast<double>(table.ray_index(p)));
      push(static_cast<double>(table.sample_id(p)));
      push(table.pixel_offset(p, 0));
      push(table.pixel_offset(p, 1));
      push(static_cast<double>(static_cast<int>(table.ray_status(p))));
      push(std::isfinite(time) ? 1.0 : 0.0);
      push(table.beam_status(p) == LightBeamStatus::Valid ? 1.0 : 0.0);
      push(static_cast<double>(static_cast<int>(table.beam_status(p))));
      push(time);
      for (size_t r = 0; r < num_vars; ++r) {
        push(table.state(p, r));
      }
      push(table.launch_energy(p));
      for (size_t i = 0; i < 3; ++i) {
        push(table.sky_direction(p, i));
      }
      for (size_t i = 0; i < 3; ++i) {
        for (size_t a = 0; a < 2; ++a) {
          push(table.sky_jacobian(p, i, a));
        }
      }
      for (size_t a = 0; a < 2; ++a) {
        for (size_t m = 0; m < 2; ++m) {
          push(table.pixel_jacobian(p, a, m));
        }
      }
      for (size_t k = 0; k < 3; ++k) {
        push(table.launch_direction(p, k));
      }
      for (size_t a = 0; a < 2; ++a) {
        for (size_t k = 0; k < 3; ++k) {
          push(table.launch_axes(p, a, k));
        }
      }
      push(table.angular_determinant(p));
      ASSERT(column == legend.size(),
             "Filled " << column << " columns but the legend has "
                       << legend.size() << ".");
    }
    datfile.append(rows);
    h5file.close_current_object();
  }

  // h5::Dat has no metadata, so write it as attributes of its dataset
  const hid_t file_id =
      H5Fopen(file_name.c_str(), h5::h5f_acc_rdwr(), h5::h5p_default());
  CHECK_H5(file_id, "Failed to open file '" << file_name << "'");
  const std::string dataset_name = "/" + subfile_name + h5::Dat::extension();
  const hid_t dataset_id =
      H5Dopen2(file_id, dataset_name.c_str(), h5::h5p_default());
  CHECK_H5(dataset_id, "Failed to open dataset '" << dataset_name << "'");
  for (const auto& [key, value] : beams.metadata.text) {
    h5::write_to_attribute(dataset_id, key, value);
  }
  for (const auto& [key, value] : beams.metadata.numbers) {
    h5::write_to_attribute(dataset_id, key, value);
  }
  h5::write_to_attribute(dataset_id, "CacheKey",
                         beam_cache_key(beams.metadata));
  CHECK_H5(H5Dclose(dataset_id), "Failed to close dataset");
  CHECK_H5(H5Fclose(file_id), "Failed to close file");
}

}  // namespace ray_tracing
