// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <array>
#include <cstddef>
#include <optional>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <stdexcept>
#include <string>
#include <vector>

#include "DataStructures/Tensor/Tensor.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceBeams.hpp"
#include "Utilities/ErrorHandling/SegfaultHandler.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"
#include "Utilities/PrettyType.hpp"

namespace py = pybind11;

namespace ray_tracing {

namespace {
size_t kokkos_num_threads() {
  return static_cast<size_t>(Kokkos::DefaultHostExecutionSpace{}.concurrency());
}

// Initializes Kokkos once per process. Kokkos can't be re-initialized, so the
// number of threads is fixed by the first call. Later calls only check that
// they don't ask for a different number of threads.
void initialize_kokkos(const std::optional<size_t> num_threads) {
  if (num_threads.has_value() and *num_threads == 0) {
    throw std::invalid_argument(
        "The number of threads must be at least 1, or None to use the default "
        "of the Kokkos backend (for OpenMP: OMP_NUM_THREADS, or all cores).");
  }
  if (Kokkos::is_finalized()) {
    throw std::runtime_error(
        "Kokkos was already finalized and can't be initialized again in this "
        "process.");
  }
  if (Kokkos::is_initialized()) {
    if (num_threads.has_value() and *num_threads != kokkos_num_threads()) {
      throw std::runtime_error(
          "Kokkos is already initialized with " +
          std::to_string(kokkos_num_threads()) +
          " threads, so it can't use the requested " +
          std::to_string(*num_threads) +
          ". Call 'initialize' before anything else that uses Kokkos, e.g. "
          "'trace_frame'.");
    }
    return;
  }
  Kokkos::InitializationSettings settings{};
  if (num_threads.has_value()) {
    settings.set_num_threads(static_cast<int>(*num_threads));
  }
  Kokkos::initialize(settings);
  // Finalize Kokkos when the interpreter exits. All Kokkos views are local
  // to the bound functions, so none outlive this point.
  py::module_::import("atexit").attr("register")(
      py::cpp_function([]() { Kokkos::finalize(); }));
}
}  // namespace

PYBIND11_MODULE(_Pybindings, m) {  // NOLINT
  enable_segfault_handler();
  py::module_::import("spectre.DataStructures");
  py::module_::import("spectre.DataStructures.Tensor");
  m.def("initialize", &initialize_kokkos,
        py::arg("num_threads") = std::nullopt,
        "Initialize Kokkos with the given number of host threads. Kokkos is "
        "initialized only once per process, so call this before anything "
        "else that traces rays. Without a call, 'trace_frame' initializes "
        "Kokkos with the backend's default number of threads (for OpenMP: "
        "OMP_NUM_THREADS, or all cores). Repeating the call with the same "
        "number of threads, or with None, does nothing. The Serial backend "
        "always runs one thread.");
  m.def("is_initialized", []() { return Kokkos::is_initialized(); },
        "Whether Kokkos is initialized");
  m.def(
      "num_threads",
      []() {
        if (not Kokkos::is_initialized()) {
          throw std::runtime_error(
              "Kokkos is not initialized yet. Call 'initialize' first.");
        }
        return kokkos_num_threads();
      },
      "Number of host threads Kokkos runs on. Kokkos must be initialized.");
  py::class_<BackgroundSpacetime>(m, "BackgroundSpacetime").doc() =
      "Abstract base class for background spacetimes";
  py::class_<WrappedGr<gr::Solutions::KerrSchild>, BackgroundSpacetime>(
      m, "KerrSchild")
      .def(py::init([](const double mass, const std::array<double, 3> spin) {
             return WrappedGr<gr::Solutions::KerrSchild>{
                 gr::Solutions::KerrSchild{mass, spin, {0., 0., 0.}}};
           }),
           py::arg("mass"), py::arg("spin"));
  py::class_<WrappedGr<gr::Solutions::Minkowski<3>>, BackgroundSpacetime>(
      m, "Minkowski")
      .def(py::init<>());
  py::class_<RaySource>(m, "RaySource").doc() =
      "Abstract base class for ray sources";
  py::class_<PerspectiveProjection>(m, "PerspectiveProjection",
                                    PerspectiveProjection::help)
      .def(py::init<std::array<double, 2>>(), py::arg("opening_angle"))
      .def_readonly("opening_angle", &PerspectiveProjection::opening_angle);
  py::class_<OrthographicProjection>(m, "OrthographicProjection",
                                     OrthographicProjection::help)
      .def(py::init<std::array<double, 2>>(), py::arg("extent"))
      .def_readonly("extent", &OrthographicProjection::extent);
  py::class_<SphericalProjection>(m, "SphericalProjection",
                                  SphericalProjection::help)
      .def(py::init([](const std::array<double, 2> angular_extent) {
             return SphericalProjection{angular_extent};
           }),
           py::arg("angular_extent"))
      .def_readonly("angular_extent", &SphericalProjection::angular_extent);
  py::class_<Camera, RaySource>(m, "Camera")
      .def(py::init<std::array<double, 3>, std::array<double, 3>,
                    std::array<double, 3>, Camera::Projection::type,
                    std::array<size_t, 2>, bool, double, double, size_t, double,
                    bool, std::array<double, 3>>(),
           py::arg("position"), py::arg("focus"), py::arg("up"),
           py::arg("projection"), py::arg("resolution"), py::arg("center_rays"),
           py::arg("start_time"), py::arg("interval"), py::arg("num_frames"),
           py::arg("integration_time"), py::arg("only_upper_half") = false,
           py::arg("velocity") = std::array<double, 3>{{0.0, 0.0, 0.0}})
      .def_property_readonly("position", &Camera::position)
      .def_property_readonly("velocity", &Camera::velocity)
      .def_property_readonly("four_velocity", &Camera::four_velocity)
      .def_property_readonly("direction", &Camera::direction)
      .def_property_readonly("up", &Camera::up)
      .def_property_readonly("right", &Camera::right)
      .def_property_readonly("projection", &Camera::projection)
      .def_property_readonly("resolution", &Camera::resolution)
      .def_property_readonly("center_rays", &Camera::center_rays)
      .def_property_readonly("start_time", &Camera::start_time)
      .def_property_readonly("interval", &Camera::interval)
      .def_property_readonly("integration_time", &Camera::integration_time)
      .def_property_readonly("only_upper_half", &Camera::only_upper_half)
      .def_property_readonly("time", &Camera::time);
  py::enum_<RayStatus>(m, "RayStatus", "Why the integration of a ray stopped")
      .value("TimeLimitReached", RayStatus::TimeLimitReached)
      .value("Escaped", RayStatus::Escaped)
      .value("Captured", RayStatus::Captured)
      .value("OutsideBackground", RayStatus::OutsideBackground)
      .value("Failed", RayStatus::Failed);
  const TraceOptions default_options{};
  m.def(
      "trace_frame",
      [](BackgroundSpacetime& background_spacetime, RaySource& ray_source,
         const size_t frame, const size_t rank, const size_t num_ranks,
         const double abs_tol, const double rel_tol,
         const size_t num_output_steps,
         const std::optional<double> escape_radius, const double max_redshift,
         const std::optional<std::string>& output_file_name,
         const std::optional<std::string>& results_subfile_name,
         const std::optional<std::string>& traces_subfile_name) {
        initialize_kokkos(std::nullopt);
        const TraceOptions options{.abs_tol = abs_tol,
                                   .rel_tol = rel_tol,
                                   .num_output_steps = num_output_steps,
                                   .escape_radius = escape_radius,
                                   .max_redshift = max_redshift};
        const size_t num_rays_this_rank =
            partition_ranks(ray_source.num_rays(frame), rank, num_ranks).second;
        const RayResults ray_results{"RayResults", num_rays_this_rank};
        const RayStatuses ray_statuses{"RayStatuses", num_rays_this_rank};
        std::optional<RayTraces> ray_traces;
        if (num_output_steps > 0) {
          ray_traces.emplace("RayTraces", num_rays_this_rank, num_output_steps);
        }
        trace_frame(ray_results, ray_statuses, ray_traces,
                    make_not_null(&background_spacetime),
                    make_not_null(&ray_source), frame, rank, num_ranks, options,
                    output_file_name, results_subfile_name,
                    traces_subfile_name);
        // Copies the data because no base object is passed
        const py::array_t<double> results{
            {ray_results.extent(0), ray_results.extent(1)}, ray_results.data()};
        py::array_t<int> statuses(static_cast<py::ssize_t>(num_rays_this_rank));
        auto statuses_view = statuses.mutable_unchecked<1>();
        for (size_t i = 0; i < num_rays_this_rank; ++i) {
          statuses_view(static_cast<py::ssize_t>(i)) =
              static_cast<int>(ray_statuses(i));
        }
        return py::make_tuple(results, statuses);
      },
      py::arg("background_spacetime"), py::arg("ray_source"),
      py::arg("frame") = 0, py::arg("rank") = 0, py::arg("num_ranks") = 1,
      py::arg("abs_tol") = default_options.abs_tol,
      py::arg("rel_tol") = default_options.rel_tol,
      py::arg("num_output_steps") = default_options.num_output_steps,
      py::arg("escape_radius") = default_options.escape_radius,
      py::arg("max_redshift") = default_options.max_redshift,
      py::arg("output_file_name") = std::nullopt,
      py::arg("results_subfile_name") = std::nullopt,
      py::arg("traces_subfile_name") = std::nullopt,
      "Trace the rays of a frame on this rank. Returns the final state of each "
      "ray (an array of shape (num_rays, 7) with columns X, Y, Z, Px, Py, Pz, "
      "Redshift) and why each ray stopped (an array of RayStatus values).");
  py::enum_<BeamStatus>(m, "BeamStatus", "Outcome of a five-ray reference beam")
      .value("Valid", BeamStatus::Valid)
      .value("DegeneratePole", BeamStatus::DegeneratePole)
      .value("Missing", BeamStatus::Missing)
      .value("Ambiguous", BeamStatus::Ambiguous)
      .value("Grazing", BeamStatus::Grazing)
      .value("NotSmooth", BeamStatus::NotSmooth);
  py::class_<ScreenDirection>(
      m, "ScreenDirection",
      "Outward unit direction of a pixel in camera rest-frame components "
      "(right, forward, up), the tangents c_A with c_1 x c_2 = direction, and "
      "the pixel Jacobian A[A][m] = c_A . d(direction)/d(pixel index m).")
      .def_readonly("direction", &ScreenDirection::direction)
      .def_readonly("tangents", &ScreenDirection::tangents)
      .def_readonly("pixel_jacobian", &ScreenDirection::pixel_jacobian)
      .def_readonly("degenerate_pole", &ScreenDirection::degenerate_pole);
  py::class_<ReferenceBeam>(
      m, "ReferenceBeam",
      "Result of a five-ray reference beam at one pixel. Rays are ordered "
      "(central, +c_1, -c_1, +c_2, -c_2). 'sky_jacobian[A]' is the column "
      "S_A = (n_{+A} - n_{-A}) / (2h) of the Cartesian sky direction at the "
      "target sphere, NaN unless 'status' is BeamStatus.Valid.")
      .def_readonly("status", &ReferenceBeam::status)
      .def_readonly("screen", &ReferenceBeam::screen)
      .def_readonly("launch_energy", &ReferenceBeam::launch_energy)
      .def_readonly("ray_statuses", &ReferenceBeam::ray_statuses)
      .def_readonly("crossing_times", &ReferenceBeam::crossing_times)
      .def_readonly("crossing_position", &ReferenceBeam::crossing_position)
      .def_readonly("sky_direction", &ReferenceBeam::sky_direction)
      .def_readonly("sky_jacobian", &ReferenceBeam::sky_jacobian);
  const BeamOptions default_beam_options{};
  m.def(
      "trace_reference_beams",
      [](BackgroundSpacetime& background_spacetime, Camera& camera,
         const std::vector<std::array<double, 2>>& pixel_indices,
         const double target_radius, const size_t frame,
         const double angular_step, const double abs_tol, const double rel_tol,
         const std::optional<double> escape_radius, const double max_redshift,
         const double pole_tolerance, const double grazing_tolerance,
         const size_t num_crossing_samples, const double smoothness_tolerance) {
        initialize_kokkos(std::nullopt);
        const TraceOptions options{.abs_tol = abs_tol,
                                   .rel_tol = rel_tol,
                                   .escape_radius = escape_radius,
                                   .max_redshift = max_redshift};
        const BeamOptions beam_options{
            .target_radius = target_radius,
            .angular_step = angular_step,
            .pole_tolerance = pole_tolerance,
            .grazing_tolerance = grazing_tolerance,
            .num_crossing_samples = num_crossing_samples,
            .smoothness_tolerance = smoothness_tolerance};
        return trace_reference_beams(make_not_null(&background_spacetime),
                                     make_not_null(&camera), frame,
                                     pixel_indices, options, beam_options);
      },
      py::arg("background_spacetime"), py::arg("camera"),
      py::arg("pixel_indices"), py::arg("target_radius"), py::arg("frame") = 0,
      py::arg("angular_step") = default_beam_options.angular_step,
      py::arg("abs_tol") = default_options.abs_tol,
      py::arg("rel_tol") = default_options.rel_tol,
      py::arg("escape_radius") = default_options.escape_radius,
      py::arg("max_redshift") = default_options.max_redshift,
      py::arg("pole_tolerance") = default_beam_options.pole_tolerance,
      py::arg("grazing_tolerance") = default_beam_options.grazing_tolerance,
      py::arg("num_crossing_samples") =
          default_beam_options.num_crossing_samples,
      py::arg("smoothness_tolerance") =
          default_beam_options.smoothness_tolerance,
      "Trace five-ray reference beams at the given (possibly fractional) "
      "pixel indices [i_right, i_down] of a perspective or spherical camera. "
      "Each beam launches the central ray and rays perturbed by the angular "
      "step h (radians) along the two screen tangents, integrates them "
      "backward to their first outward crossing of the sphere of radius "
      "'target_radius', and differences the sky directions there. Returns a "
      "list of ReferenceBeam, one per pixel. Raises for orthographic "
      "cameras.");
  py::enum_<LightBeamStatus>(m, "LightBeamStatus", "Outcome of a light beam")
      .value("Valid", LightBeamStatus::Valid)
      .value("DegeneratePole", LightBeamStatus::DegeneratePole)
      .value("Missing", LightBeamStatus::Missing)
      .value("Ambiguous", LightBeamStatus::Ambiguous)
      .value("Grazing", LightBeamStatus::Grazing)
      .value("Unavailable", LightBeamStatus::Unavailable);
  py::class_<LightBeam>(
      m, "LightBeam",
      "Result of a light beam at one pixel. The states are ordered (X, Y, Z, "
      "Px, Py, Pz, L). 'columns[A]' are the equal-time variations W_A of the "
      "state along the camera axes c_A at the crossing, 'sphere_columns[A]' "
      "the variations W*_A projected onto the target sphere, and "
      "'sky_jacobian[A]' the columns S_A of the derivative of the Cartesian "
      "sky direction. Entries that weren't computed are NaN.")
      .def_readonly("status", &LightBeam::status)
      .def_readonly("ray_status", &LightBeam::ray_status)
      .def_readonly("screen", &LightBeam::screen)
      .def_readonly("launch_energy", &LightBeam::launch_energy)
      .def_readonly("crossing_time", &LightBeam::crossing_time)
      .def_readonly("crossing_state", &LightBeam::crossing_state)
      .def_readonly("columns", &LightBeam::columns)
      .def_readonly("sphere_columns", &LightBeam::sphere_columns)
      .def_readonly("sky_direction", &LightBeam::sky_direction)
      .def_readonly("sky_jacobian", &LightBeam::sky_jacobian)
      .def_readonly("null_constraint", &LightBeam::null_constraint);
  const LightBeamOptions default_light_beam_options{};
  m.def(
      "trace_light_beams",
      [](BackgroundSpacetime& background_spacetime, Camera& camera,
         const std::vector<std::array<double, 2>>& pixel_indices,
         const double target_radius, const size_t frame,
         const std::optional<double> length_scale, const double stencil_scale,
         const size_t max_stencil_retries, const double abs_tol,
         const double rel_tol, const std::optional<double> escape_radius,
         const double max_redshift, const double pole_tolerance,
         const double grazing_tolerance, const size_t num_crossing_samples) {
        initialize_kokkos(std::nullopt);
        const TraceOptions options{.abs_tol = abs_tol,
                                   .rel_tol = rel_tol,
                                   .escape_radius = escape_radius,
                                   .max_redshift = max_redshift};
        const LightBeamOptions beam_options{
            .target_radius = target_radius,
            .length_scale = length_scale.value_or(target_radius),
            .stencil_scale = stencil_scale,
            .max_stencil_retries = max_stencil_retries,
            .pole_tolerance = pole_tolerance,
            .grazing_tolerance = grazing_tolerance,
            .num_crossing_samples = num_crossing_samples};
        return trace_light_beams(make_not_null(&background_spacetime),
                                 make_not_null(&camera), frame, pixel_indices,
                                 options, beam_options);
      },
      py::arg("background_spacetime"), py::arg("camera"),
      py::arg("pixel_indices"), py::arg("target_radius"), py::arg("frame") = 0,
      py::arg("length_scale") = std::nullopt,
      py::arg("stencil_scale") = default_light_beam_options.stencil_scale,
      py::arg("max_stencil_retries") =
          default_light_beam_options.max_stencil_retries,
      py::arg("abs_tol") = default_options.abs_tol,
      py::arg("rel_tol") = default_options.rel_tol,
      py::arg("escape_radius") = default_options.escape_radius,
      py::arg("max_redshift") = default_options.max_redshift,
      py::arg("pole_tolerance") = default_light_beam_options.pole_tolerance,
      py::arg("grazing_tolerance") =
          default_light_beam_options.grazing_tolerance,
      py::arg("num_crossing_samples") =
          default_light_beam_options.num_crossing_samples,
      "Trace light beams at the given (possibly fractional) pixel indices "
      "[i_right, i_down] of a perspective or spherical camera. Each beam "
      "integrates the central ray together with its variations along the two "
      "camera axes (evaluated with a centered stencil of scale "
      "'stencil_scale' on the ray equations) backward to the first outward "
      "crossing of the sphere of radius 'target_radius', and reads out the "
      "derivative of the sky direction there. 'length_scale' makes positions "
      "dimensionless in the stencil and the error control and defaults to "
      "'target_radius'. Returns a list of LightBeam, one per pixel. Raises "
      "for orthographic cameras.");
}

}  // namespace ray_tracing
