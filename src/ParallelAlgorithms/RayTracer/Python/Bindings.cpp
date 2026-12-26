// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "DataStructures/Tensor/Tensor.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/BeamRequest.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseSession.hpp"
#include "ParallelAlgorithms/RayTracer/KerrSolver.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/Python/Diffuse.hpp"
#include "ParallelAlgorithms/RayTracer/Python/Events.hpp"
#include "ParallelAlgorithms/RayTracer/Python/Screen.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/CameraSequence.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceBeams.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceRays.hpp"
#include "ParallelAlgorithms/RayTracer/Timelike.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"
#include "ParallelAlgorithms/RayTracer/Transport.hpp"
#include "Utilities/ErrorHandling/SegfaultHandler.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"
#include "Utilities/PrettyType.hpp"

namespace py = pybind11;

namespace {
// Keep the existing ArrayLike signature, but check values in their original
// dtype before NumPy can silently truncate them to native unsigned indices.
using IndexArray =
    py::array_t<size_t, py::array::c_style | py::array::forcecast>;
struct CheckedIndices {
  IndexArray values;
};
}  // namespace

namespace pybind11::detail {
template <>
struct type_caster<CheckedIndices> {
  PYBIND11_TYPE_CASTER(CheckedIndices, make_caster<IndexArray>::name);
  bool load(handle source, bool /*convert*/) {
    value.values = module_::import("spectre.RayTracer.ReadBeams")
                       .attr("_indices")(source, "RayIndex or SampleId",
                                         std::numeric_limits<size_t>::max())
                       .cast<IndexArray>();
    return true;
  }
};
}  // namespace pybind11::detail

namespace ray_tracing {

namespace {
size_t kokkos_num_threads() {
  return static_cast<size_t>(Kokkos::DefaultHostExecutionSpace{}.concurrency());
}

// Initializes Kokkos once per process. Kokkos can't be re-initialized, so the
// number of threads is fixed by the first call. Later calls only check that
// they don't ask for a different number of threads.
void initialize_kokkos(const std::optional<size_t> num_threads) {
  if (num_threads and *num_threads > std::numeric_limits<int>::max()) {
    throw std::invalid_argument("num_threads=" + std::to_string(*num_threads) +
                                " exceeds INT_MAX");
  }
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

// Copy a rank-local host view with trailing extents `shape` into a numpy array
template <typename T, typename ViewType>
py::array_t<T> view_to_array(const ViewType& view,
                             const std::vector<py::ssize_t>& shape) {
  std::vector<py::ssize_t> full_shape{static_cast<py::ssize_t>(view.extent(0))};
  full_shape.insert(full_shape.end(), shape.begin(), shape.end());
  py::array_t<T> result(full_shape);
  auto* const data = result.mutable_data();
  for (size_t k = 0; k < view.span(); ++k) {
    data[k] = static_cast<T>(view.data()[k]);
  }
  return result;
}

py::dict rays_to_dict(const std::vector<ReferenceRay>& rays) {
  const auto size = static_cast<py::ssize_t>(rays.size());
  py::array_t<int> ray_status(size);
  py::array_t<bool> degenerate_pole(size);
  py::array_t<bool> crossed(size);
  py::array_t<bool> ambiguous(size);
  py::array_t<bool> grazing(size);
  py::array_t<double> launch_energy(size);
  py::array_t<double> time(size);
  py::array_t<double> state(std::vector<py::ssize_t>{size, 7});
  py::array_t<double> sky_direction(std::vector<py::ssize_t>{size, 3});
  py::array_t<double> launch_direction(std::vector<py::ssize_t>{size, 3});
  for (py::ssize_t s = 0; s < size; ++s) {
    const auto& ray = rays[static_cast<size_t>(s)];
    ray_status.mutable_at(s) = static_cast<int>(ray.ray_status);
    degenerate_pole.mutable_at(s) = ray.degenerate_pole;
    crossed.mutable_at(s) = ray.crossed;
    ambiguous.mutable_at(s) = ray.ambiguous;
    grazing.mutable_at(s) = ray.grazing;
    launch_energy.mutable_at(s) = ray.launch_energy;
    time.mutable_at(s) = ray.crossing_time;
    for (py::ssize_t k = 0; k < 7; ++k) {
      state.mutable_at(s, k) =
          gsl::at(ray.crossing_state, static_cast<size_t>(k));
    }
    for (py::ssize_t k = 0; k < 3; ++k) {
      sky_direction.mutable_at(s, k) =
          gsl::at(ray.sky_direction, static_cast<size_t>(k));
      launch_direction.mutable_at(s, k) =
          gsl::at(ray.launch_direction, static_cast<size_t>(k));
    }
  }
  py::dict result{};
  result["RayStatus"] = ray_status;
  result["DegeneratePole"] = degenerate_pole;
  result["Crossed"] = crossed;
  result["Ambiguous"] = ambiguous;
  result["Grazing"] = grazing;
  result["LaunchEnergy"] = launch_energy;
  result["Time"] = time;
  result["State"] = state;
  result["SkyDirection"] = sky_direction;
  result["LaunchDirection"] = launch_direction;
  return result;
}

py::dict beam_table_to_dict(const BeamTable& table) {
  const size_t size = table.size();
  py::array_t<int> ray_status(static_cast<py::ssize_t>(size));
  py::array_t<int> beam_reason(static_cast<py::ssize_t>(size));
  py::array_t<bool> central_valid(static_cast<py::ssize_t>(size));
  py::array_t<bool> beam_valid(static_cast<py::ssize_t>(size));
  for (size_t p = 0; p < size; ++p) {
    const auto index = static_cast<py::ssize_t>(p);
    ray_status.mutable_at(index) = static_cast<int>(table.ray_status(p));
    beam_reason.mutable_at(index) = static_cast<int>(table.beam_status(p));
    central_valid.mutable_at(index) = std::isfinite(table.time(p));
    beam_valid.mutable_at(index) =
        table.beam_status(p) == LightBeamStatus::Valid;
  }
  py::dict result{};
  result["RayIndex"] = view_to_array<uint64_t>(table.ray_index, {});
  result["SampleId"] = view_to_array<uint64_t>(table.sample_id, {});
  result["PixelOffset"] = view_to_array<double>(table.pixel_offset, {2});
  result["RayStatus"] = ray_status;
  result["CentralValid"] = central_valid;
  result["BeamValid"] = beam_valid;
  result["BeamReason"] = beam_reason;
  result["Time"] = view_to_array<double>(table.time, {});
  result["State"] = view_to_array<double>(table.state, {7});
  result["LaunchEnergy"] = view_to_array<double>(table.launch_energy, {});
  result["SkyDirection"] = view_to_array<double>(table.sky_direction, {3});
  result["SkyJacobian"] = view_to_array<double>(table.sky_jacobian, {3, 2});
  result["PixelJacobian"] = view_to_array<double>(table.pixel_jacobian, {2, 2});
  result["LaunchDirection"] =
      view_to_array<double>(table.launch_direction, {3});
  result["LaunchAxes"] = view_to_array<double>(table.launch_axes, {2, 3});
  result["AngularDeterminant"] =
      view_to_array<double>(table.angular_determinant, {});
  return result;
}

py::dict metadata_to_dict(const BeamMetadata& metadata) {
  py::dict result{};
  for (const auto& [key, value] : metadata.text) {
    result[py::str(key)] = value;
  }
  for (const auto& [key, value] : metadata.numbers) {
    result[py::str(key)] = value;
  }
  result["CacheKey"] = beam_cache_key(metadata);
  return result;
}

// Numbers (including numpy scalars) go to the numeric map and everything else
// to the text map. The CacheKey entry itself is skipped.
std::string beam_cache_key_from_dict(const py::dict& dict) {
  const py::object numpy_number = py::module_::import("numpy").attr("number");
  BeamMetadata metadata{};
  for (const auto& [key, value] : dict) {
    const auto name = key.cast<std::string>();
    if (name == "CacheKey") {
      continue;
    }
    if (py::isinstance<py::str>(value)) {
      metadata.text[name] = value.cast<std::string>();
    } else if (py::isinstance<py::float_>(value) or
               py::isinstance<py::int_>(value) or
               py::isinstance(value, numpy_number)) {
      metadata.numbers[name] = value.cast<double>();
    } else {
      metadata.text[name] = py::str(value).cast<std::string>();
    }
  }
  return beam_cache_key(metadata);
}

std::optional<std::vector<BeamSample>> make_samples(
    const std::optional<py::array_t<
        size_t, py::array::c_style | py::array::forcecast>>& ray_indices,
    const std::optional<
        py::array_t<double, py::array::c_style | py::array::forcecast>>&
        pixel_offsets,
    const std::optional<
        py::array_t<size_t, py::array::c_style | py::array::forcecast>>&
        sample_ids) {
  if (not ray_indices.has_value()) {
    if (pixel_offsets.has_value() or sample_ids.has_value()) {
      throw std::invalid_argument(
          "'pixel_offsets' and 'sample_ids' need 'ray_indices' that name the "
          "parent pixel of each sample.");
    }
    return std::nullopt;
  }
  if (ray_indices->ndim() != 1) {
    throw std::invalid_argument("'ray_indices' must have shape (n,), but has " +
                                std::to_string(ray_indices->ndim()) +
                                " dimensions.");
  }
  const auto num_samples = static_cast<size_t>(ray_indices->shape(0));
  if (pixel_offsets.has_value() and
      (pixel_offsets->ndim() != 2 or
       static_cast<size_t>(pixel_offsets->shape(0)) != num_samples or
       pixel_offsets->shape(1) != 2)) {
    throw std::invalid_argument("'pixel_offsets' must have shape (" +
                                std::to_string(num_samples) +
                                ", 2) to match 'ray_indices'.");
  }
  if (sample_ids.has_value() and
      (sample_ids->ndim() != 1 or
       static_cast<size_t>(sample_ids->shape(0)) != num_samples)) {
    throw std::invalid_argument("'sample_ids' must have shape (" +
                                std::to_string(num_samples) +
                                ",) to match 'ray_indices'.");
  }
  std::vector<BeamSample> samples(num_samples);
  for (size_t s = 0; s < num_samples; ++s) {
    samples[s].ray_index = ray_indices->at(static_cast<py::ssize_t>(s));
    if (sample_ids.has_value()) {
      samples[s].sample_id = sample_ids->at(static_cast<py::ssize_t>(s));
    }
    if (pixel_offsets.has_value()) {
      for (size_t m = 0; m < 2; ++m) {
        gsl::at(samples[s].pixel_offset, m) = pixel_offsets->at(
            static_cast<py::ssize_t>(s), static_cast<py::ssize_t>(m));
      }
    }
  }
  return samples;
}

std::pair<TraceOptions, LightBeamOptions> make_beam_options(
    const double target_radius, const std::optional<double> length_scale,
    const double stencil_scale, const size_t max_stencil_retries,
    const double abs_tol, const double rel_tol,
    const std::optional<double> escape_radius, const double max_redshift,
    const double pole_tolerance, const double grazing_tolerance,
    const size_t num_crossing_samples, const SolverOptions& solver) {
  const TraceOptions options{.abs_tol = abs_tol,
                             .rel_tol = rel_tol,
                             .escape_radius = escape_radius,
                             .max_redshift = max_redshift,
                             .solver = solver};
  const LightBeamOptions beam_options{
      .target_radius = target_radius,
      .length_scale = length_scale.value_or(target_radius),
      .stencil_scale = stencil_scale,
      .max_stencil_retries = max_stencil_retries,
      .pole_tolerance = pole_tolerance,
      .grazing_tolerance = grazing_tolerance,
      .num_crossing_samples = num_crossing_samples};
  return {options, beam_options};
}

// Rows (RayIndex, SampleId, OffsetRight, OffsetDown) as a numpy array (n, 4)
py::array_t<double> identities_to_array(
    const std::vector<BeamIdentity>& identities) {
  py::array_t<double> result(
      std::vector<py::ssize_t>{static_cast<py::ssize_t>(identities.size()), 4});
  auto* const data = result.mutable_data();
  for (size_t row = 0; row < identities.size(); ++row) {
    for (size_t column = 0; column < 4; ++column) {
      data[4 * row + column] = gsl::at(identities[row], column);
    }
  }
  return result;
}

std::vector<BeamIdentity> array_to_identities(
    const py::array_t<double, py::array::c_style | py::array::forcecast>&
        array) {
  if (array.ndim() != 2 or array.shape(1) != 4) {
    throw std::invalid_argument("Sample identities must have shape (n, 4).");
  }
  std::vector<BeamIdentity> result(static_cast<size_t>(array.shape(0)));
  for (size_t row = 0; row < result.size(); ++row) {
    for (size_t column = 0; column < 4; ++column) {
      gsl::at(result[row], column) = array.at(static_cast<py::ssize_t>(row),
                                              static_cast<py::ssize_t>(column));
    }
  }
  return result;
}

py::dict beam_request_to_dict(const BeamRequest& request) {
  std::vector<BeamIdentity> requests{};
  for (const auto& sample : request.samples) {
    requests.push_back({{static_cast<double>(sample.ray_index),
                         static_cast<double>(sample.sample_id.value_or(0)),
                         sample.pixel_offset[0], sample.pixel_offset[1]}});
  }
  py::dict result{};
  result["Frame"] = request.frame;
  result["Batch"] = request.batch;
  result["CacheKey"] = request.cache_key;
  result["Fingerprint"] = request.fingerprint;
  result["BaselineDigest"] = request.baseline_digest;
  result["RequestDigest"] = request.request_digest;
  result["Rule"] = request.rule;
  result["SubdivisionFactor"] = request.subdivision_factor;
  result["FilterRadius"] = request.filter_radius;
  result["NumEscapedParents"] = request.num_escaped_parents;
  result["NumCapturedParents"] = request.num_captured_parents;
  result["EligibleParents"] = request.eligible_parents;
  result["BaselineBatches"] = request.baseline_batches;
  result["Requests"] = identities_to_array(requests);
  result["Baseline"] = identities_to_array(request.baseline);
  return result;
}

BeamRequest dict_to_beam_request(const py::dict& dict) {
  BeamRequest request{};
  request.frame = dict["Frame"].cast<size_t>();
  request.batch = dict["Batch"].cast<size_t>();
  request.cache_key = dict["CacheKey"].cast<std::string>();
  request.fingerprint = dict["Fingerprint"].cast<std::string>();
  request.baseline_digest = dict["BaselineDigest"].cast<std::string>();
  request.request_digest = dict["RequestDigest"].cast<std::string>();
  request.rule = dict["Rule"].cast<std::string>();
  request.subdivision_factor = dict["SubdivisionFactor"].cast<size_t>();
  request.filter_radius = dict["FilterRadius"].cast<double>();
  request.num_escaped_parents = dict["NumEscapedParents"].cast<size_t>();
  request.num_captured_parents = dict["NumCapturedParents"].cast<size_t>();
  request.eligible_parents =
      dict["EligibleParents"].cast<std::vector<size_t>>();
  request.baseline_batches =
      dict["BaselineBatches"].cast<std::vector<size_t>>();
  const auto validate =
      py::module_::import("spectre.RayTracer.ReadBeams").attr("_indices");
  for (const auto* field : {"Baseline", "Requests"}) {
    if (py::isinstance<py::array_t<double>>(dict[field])) {
      continue;  // Native validation precedes conversion from binary64.
    }
    const auto data =
        py::module_::import("numpy").attr("asarray")(dict[field], "O");
    if (data.attr("ndim").cast<int>() == 2) {
      validate(data[py::make_tuple(py::ellipsis(), py::slice(0, 2, 1))],
               std::string{field} + " identity");
    }
  }
  request.baseline = array_to_identities(
      dict["Baseline"]
          .cast<py::array_t<double,
                            py::array::c_style | py::array::forcecast>>());
  for (const auto& identity : array_to_identities(
           dict["Requests"]
               .cast<py::array_t<double, py::array::c_style |
                                             py::array::forcecast>>())) {
    // The native writer checks the converted indices. Reject malformed
    // doubles before a cast can truncate them or exceed the index range.
    constexpr double max_exact_index = 9007199254740992.0;
    for (const double index : {identity[0], identity[1]}) {
      if (not std::isfinite(index) or index < 0.0 or index >= max_exact_index or
          index != std::floor(index)) {
        throw py::value_error(
            "Request identity indices must be integers in [0, 2^53).");
      }
    }
    request.samples.emplace_back(
        static_cast<size_t>(identity[0]),
        std::array<double, 2>{{identity[2], identity[3]}},
        static_cast<size_t>(identity[1]));
  }
  return request;
}
}  // namespace

PYBIND11_MODULE(_Pybindings, m) {  // NOLINT
  bind_screen(m);
  bind_diffuse(m);
  enable_segfault_handler();
  py::module_::import("spectre.DataStructures");
  m.def("initialize", &initialize_kokkos, py::arg("num_threads") = std::nullopt,
        "Initialize Kokkos with the given number of host threads. Kokkos is "
        "initialized only once per process, so call this before anything "
        "else that traces rays. Without a call, 'trace_frame' initializes "
        "Kokkos with the backend's default number of threads (for OpenMP: "
        "OMP_NUM_THREADS, or all cores). Repeating the call with the same "
        "number of threads, or with None, does nothing. The Serial backend "
        "always runs one thread.");
  m.def(
      "is_initialized", []() { return Kokkos::is_initialized(); },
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
      .def(py::init([](const double mass, const std::array<double, 3> spin,
                       const std::array<double, 3> center) {
             return WrappedGr<gr::Solutions::KerrSchild>{
                 gr::Solutions::KerrSchild{mass, spin, center}};
           }),
           py::arg("mass"), py::arg("spin"),
           py::arg("center") = std::array<double, 3>{});
  py::class_<WrappedGr<gr::Solutions::Minkowski<3>>, BackgroundSpacetime>(
      m, "Minkowski")
      .def(py::init<>());
  py::enum_<TimelikeStatus>(m, "TimelikeStatus")
      .value("Success", TimelikeStatus::Success)
      .value("InvalidInitial", TimelikeStatus::InvalidInitial)
      .value("Unavailable", TimelikeStatus::Unavailable)
      .value("InvalidMetric", TimelikeStatus::InvalidMetric)
      .value("StepUnderflow", TimelikeStatus::StepUnderflow)
      .value("WorkLimit", TimelikeStatus::WorkLimit)
      .value("SolverFailure", TimelikeStatus::SolverFailure);
  py::class_<TimelikeSample>(m, "TimelikeSample")
      .def_readonly("epoch", &TimelikeSample::epoch)
      .def_readonly("position", &TimelikeSample::position)
      .def_readonly("four_velocity", &TimelikeSample::four_velocity)
      .def_readonly("proper_time", &TimelikeSample::proper_time)
      .def_readonly("momentum", &TimelikeSample::momentum)
      .def_readonly("lorentz_factor", &TimelikeSample::lorentz_factor)
      .def_readonly("log_energy", &TimelikeSample::log_energy)
      .def_readonly("constraint", &TimelikeSample::constraint)
      .def_readonly("normalization", &TimelikeSample::normalization)
      .def_readonly("rates", &TimelikeSample::rates);
  py::class_<TimelikeResult>(m, "TimelikeResult")
      .def_readonly("status", &TimelikeResult::status)
      .def_readonly("message", &TimelikeResult::message)
      .def_readonly("diagnostic_epoch", &TimelikeResult::diagnostic_epoch)
      .def_readonly("branches", &TimelikeResult::branches)
      .def_readonly("accepted", &TimelikeResult::accepted)
      .def_readonly("rejected", &TimelikeResult::rejected)
      .def_readonly("evaluations", &TimelikeResult::evaluations)
      .def_readonly("min_step", &TimelikeResult::min_step)
      .def_readonly("max_step", &TimelikeResult::max_step)
      .def_readonly("samples", &TimelikeResult::samples);
  const TimelikeOptions defaults{};
  m.def(
      "integrate_timelike",
      [](BackgroundSpacetime& bg, double t0,
         const std::array<double, 3>& position,
         const std::array<double, 4>& four_velocity,
         const std::vector<double>& epochs, double proper_time, double abs_tol,
         double rel_tol, double initial_step, double max_step,
         size_t max_trials) {
        return integrate_timelike(
            make_not_null(&bg), {t0, position, four_velocity, proper_time},
            epochs, {abs_tol, rel_tol, initial_step, max_step, max_trials});
      },
      py::arg("background"), py::arg("t0"), py::arg("position"),
      py::arg("four_velocity"), py::arg("epochs"), py::arg("proper_time") = 0.,
      py::arg("abs_tol") = defaults.abs_tol,
      py::arg("rel_tol") = defaults.rel_tol,
      py::arg("initial_step") = defaults.initial_step,
      py::arg("max_step") = defaults.max_step,
      py::arg("max_trials") = defaults.max_trials,
      "Sample a future timelike geodesic at increasing inertial times. Check "
      "status before using samples.");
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
  py::class_<ObserverState>(
      m, "ObserverState",
      "Owned inertial event and legs in (t,x,y,z) component order.")
      .def(py::init<double, std::array<double, 3>, std::array<double, 4>,
                    std::array<double, 4>, std::array<double, 4>,
                    std::array<double, 4>>(),
           py::arg("epoch"), py::arg("position"), py::arg("four_velocity"),
           py::arg("forward"), py::arg("up"), py::arg("right"))
      .def_readonly("epoch", &ObserverState::epoch)
      .def_readonly("position", &ObserverState::position)
      .def_readonly("four_velocity", &ObserverState::four_velocity)
      .def_readonly("forward", &ObserverState::forward)
      .def_readonly("up", &ObserverState::up)
      .def_readonly("right", &ObserverState::right);
  py::class_<TransportFrame>(m, "TransportFrame")
      .def_readonly("raw", &TransportFrame::raw)
      .def_readonly("rates", &TransportFrame::rates)
      .def_readonly("normalization", &TransportFrame::normalization)
      .def_readonly("orthogonality", &TransportFrame::orthogonality)
      .def_readonly("spatial_error", &TransportFrame::spatial_error)
      .def_readonly("gram_ratio", &TransportFrame::gram_ratio)
      .def_readonly("right_handed", &TransportFrame::right_handed)
      .def_readonly("raw_valid", &TransportFrame::raw_valid)
      .def_readonly("event", &TransportFrame::event)
      .def_readonly("velocity_change", &TransportFrame::velocity_change)
      .def_readonly("axis_change", &TransportFrame::axis_change)
      .def_readonly("energy_scale", &TransportFrame::energy_scale);
  py::class_<TransportResult>(m, "TransportResult")
      .def_readonly("orbit", &TransportResult::orbit)
      .def_readonly("frames", &TransportResult::frames)
      .def("observers", &TransportResult::observers);
  m.def(
      "transport_observer",
      [](BackgroundSpacetime& bg, const ObserverState& initial,
         const std::vector<double>& epochs, double proper_time, double abs_tol,
         double rel_tol, double initial_step, double max_step,
         size_t max_trials, bool restore) {
        return transport_observer(
            make_not_null(&bg), initial, epochs, proper_time,
            {abs_tol, rel_tol, initial_step, max_step, max_trials}, restore);
      },
      py::arg("background"), py::arg("initial"), py::arg("epochs"),
      py::arg("proper_time") = 0., py::arg("abs_tol") = defaults.abs_tol,
      py::arg("rel_tol") = defaults.rel_tol,
      py::arg("initial_step") = defaults.initial_step,
      py::arg("max_step") = defaults.max_step,
      py::arg("max_trials") = defaults.max_trials, py::arg("restore") = false,
      "Parallel transport a freely falling tetrad. Optional bounded symmetric "
      "restoration affects only output events.");
  py::class_<Camera, RaySource>(m, "Camera")
      .def_static(
          "from_observer", &Camera::from_observer, py::arg("state"),
          py::arg("projection"), py::arg("resolution"), py::arg("center_rays"),
          py::arg("integration_time"), py::arg("only_upper_half") = false,
          py::arg("start_time") = std::nullopt, py::arg("interval") = 0.,
          py::arg("num_frames") = 1,
          "Copy a single event. Metric validation occurs on initialization.")
      .def_property_readonly("observer_state", &Camera::observer_state)
      .def(py::init<std::array<double, 3>, std::array<double, 3>,
                    std::array<double, 3>, Camera::Projection::type,
                    std::array<size_t, 2>, bool, double, double, size_t, double,
                    bool, std::array<double, 3>>(),
           py::arg("position"), py::arg("focus"), py::arg("up"),
           py::arg("projection"), py::arg("resolution"), py::arg("center_rays"),
           py::arg("start_time"), py::arg("interval"), py::arg("num_frames"),
           py::arg("integration_time"), py::arg("only_upper_half") = false,
           py::arg("velocity") = std::array<double, 3>{{0.0, 0.0, 0.0}})
      .def_property_readonly(
          "position",
          [](const Camera& cam) -> decltype(auto) {
            py::module_::import("spectre.DataStructures.Tensor");
            return cam.position();
          })
      .def_property_readonly("velocity", &Camera::velocity)
      .def_property_readonly(
          "four_velocity",
          [](const Camera& cam) -> decltype(auto) {
            py::module_::import("spectre.DataStructures.Tensor");
            return cam.four_velocity();
          })
      .def_property_readonly(
          "direction",
          [](const Camera& cam) -> decltype(auto) {
            py::module_::import("spectre.DataStructures.Tensor");
            return cam.direction();
          })
      .def_property_readonly(
          "up",
          [](const Camera& cam) -> decltype(auto) {
            py::module_::import("spectre.DataStructures.Tensor");
            return cam.up();
          })
      .def_property_readonly(
          "right",
          [](const Camera& cam) -> decltype(auto) {
            py::module_::import("spectre.DataStructures.Tensor");
            return cam.right();
          })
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
  py::enum_<RayBackend>(m, "RayBackend")
      .value("Legacy", RayBackend::Legacy)
      .value("CompactKerr", RayBackend::CompactKerr);
  py::class_<PhysicalErrorControl>(
      m, "PhysicalErrorControl",
      "Length-scaled startup and angular row norm. Angular pair is (absolute, "
      "relative).")
      .def(py::init<std::optional<double>,
                    std::optional<std::array<double, 2>>>(),
           py::arg("length") = std::nullopt,
           py::arg("angular_tolerances") = std::nullopt)
      .def_readonly("length", &PhysicalErrorControl::length)
      .def_readonly("angular_tolerances",
                    &PhysicalErrorControl::angular_tolerances);
  py::enum_<KerrBeamMethod>(m, "KerrBeamMethod")
      .value("DirectionalAD", KerrBeamMethod::DirectionalAD)
      .value("Internal", KerrBeamMethod::Internal);
  py::class_<SolverOptions>(m, "SolverOptions")
      .def(py::init<RayBackend, std::optional<PhysicalErrorControl>,
                    KerrBeamMethod>(),
           py::arg("backend") = RayBackend::Legacy,
           py::arg("physical") = std::nullopt,
           py::arg("beam_method") = KerrBeamMethod::DirectionalAD)
      .def_readonly("beam_method", &SolverOptions::beam_method)
      .def_readonly("backend", &SolverOptions::backend)
      .def_readonly("physical", &SolverOptions::physical);
  m.def("kerr_beam_method_available", &kerr_beam_method_available,
        py::arg("method"),
        "Build capability only. Background checks still apply.");
  m.attr("compact_beams_available") =
      kerr_beam_method_available(SolverOptions{}.beam_method);
  const TraceOptions default_options{};
  py::class_<CameraSequence>(
      m, "CameraSequence",
      "Owned observer events in strictly increasing coordinate time.")
      .def(py::init<std::vector<ObserverState>, CameraProjection,
                    std::array<size_t, 2>, bool, double, bool>(),
           py::arg("states"), py::arg("projection"), py::arg("resolution"),
           py::arg("center_rays"), py::arg("integration_time"),
           py::arg("only_upper_half") = false)
      .def("__len__", &CameraSequence::size)
      .def("state", &CameraSequence::state, py::arg("frame"),
           "Copy the prescribed event without metric validation.")
      .def("resolve", &CameraSequence::resolve, py::arg("frame"),
           "Make a camera bound to this global frame. Pass the same frame to "
           "the tracer.");
  m.def(
      "trace_sequence",
      [](BackgroundSpacetime& bg, const CameraSequence& sequence,
         const std::optional<std::vector<size_t>>& frames, size_t rank,
         size_t num_ranks, double abs_tol, double rel_tol,
         size_t num_output_steps, std::optional<double> escape_radius,
         double max_redshift,
         const std::optional<std::string>& output_file_name,
         const SolverOptions& solver) {
        initialize_kokkos(std::nullopt);
        const TraceOptions options{.abs_tol = abs_tol,
                                   .rel_tol = rel_tol,
                                   .num_output_steps = num_output_steps,
                                   .escape_radius = escape_radius,
                                   .max_redshift = max_redshift,
                                   .solver = solver};
        py::list result;
        for (const auto& row :
             trace_sequence(make_not_null(&bg), sequence, frames, rank,
                            num_ranks, options, output_file_name)) {
          py::dict data;
          data["Frame"] = row.frame;
          data["Epoch"] = row.epoch;
          data["FirstRay"] = row.first_ray;
          data["State"] = view_to_array<double>(row.results, {7});
          data["RayStatus"] = view_to_array<int>(row.statuses, {});
          if (row.history) {
            data["History"] = view_to_array<double>(
                *row.history, {static_cast<py::ssize_t>(num_output_steps), 7});
          }
          result.append(data);
        }
        return result;
      },
      py::arg("background_spacetime"), py::arg("sequence"),
      py::arg("frames") = std::nullopt, py::arg("rank") = 0,
      py::arg("num_ranks") = 1, py::arg("abs_tol") = default_options.abs_tol,
      py::arg("rel_tol") = default_options.rel_tol,
      py::arg("num_output_steps") = 0, py::arg("escape_radius") = std::nullopt,
      py::arg("max_redshift") = default_options.max_redshift,
      py::arg("output_file_name") = std::nullopt,
      py::arg("solver") = SolverOptions{},
      "Trace all or selected global indices in order. Returns a list of owned "
      "rank-local arrays and frame identifiers. Use a new .h5 path per rank.");
  m.def(
      "trace_frame",
      [](BackgroundSpacetime& background_spacetime, RaySource& ray_source,
         const size_t frame, const size_t rank, const size_t num_ranks,
         const double abs_tol, const double rel_tol,
         const size_t num_output_steps,
         const std::optional<double> escape_radius, const double max_redshift,
         const std::optional<std::string>& output_file_name,
         const std::optional<std::string>& results_subfile_name,
         const std::optional<std::string>& traces_subfile_name,
         const SolverOptions& solver) {
        initialize_kokkos(std::nullopt);
        const TraceOptions options{.abs_tol = abs_tol,
                                   .rel_tol = rel_tol,
                                   .num_output_steps = num_output_steps,
                                   .escape_radius = escape_radius,
                                   .max_redshift = max_redshift,
                                   .solver = solver};
        const auto [start, num_rays_this_rank] =
            partition_ranks(ray_source.num_rays(frame), rank, num_ranks);
        if (output_file_name and results_subfile_name and
            num_rays_this_rank > 0) {
          RayTracer_detail::table_index(start + (num_rays_this_rank - 1),
                                        "RayIndex");
        }
        RayTracer_detail::checked_rows(num_rays_this_rank, num_output_steps);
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
      py::arg("solver") = SolverOptions{},
      "Trace the rays of a frame on this rank. Returns the final state of each "
      "ray (an array of shape (num_rays, 7) with columns X, Y, Z, Px, Py, Pz, "
      "Redshift) and why each ray stopped (an array of RayStatus values). "
      "Redshift is ln(E/E_c) for Eulerian energy E = lapse * k^0 relative "
      "to its launch value. Capture uses a strict max_redshift threshold.");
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
         const size_t num_crossing_samples, const double smoothness_tolerance,
         const SolverOptions& solver) {
        initialize_kokkos(std::nullopt);
        const TraceOptions options{.abs_tol = abs_tol,
                                   .rel_tol = rel_tol,
                                   .escape_radius = escape_radius,
                                   .max_redshift = max_redshift,
                                   .solver = solver};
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
      py::arg("solver") = SolverOptions{},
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
         const double grazing_tolerance, const size_t num_crossing_samples,
         const SolverOptions& solver) {
        initialize_kokkos(std::nullopt);
        const TraceOptions options{.abs_tol = abs_tol,
                                   .rel_tol = rel_tol,
                                   .escape_radius = escape_radius,
                                   .max_redshift = max_redshift,
                                   .solver = solver};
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
      py::arg("solver") = SolverOptions{},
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
  m.def("beam_cache_key", &beam_cache_key_from_dict, py::arg("metadata"),
        "Canonical text that identifies the beam configuration described by "
        "the metadata dict (as returned by 'trace_beams' or 'read_beams'), "
        "for use as a cache key. Entries Rank, NumRanks, NumSamples, Batch and "
        "entries starting with 'Sky' are ignored.");
  m.def(
      "trace_beams",
      [](BackgroundSpacetime& background_spacetime, Camera& camera,
         const double target_radius, const size_t frame, const size_t rank,
         const size_t num_ranks,
         const std::optional<CheckedIndices>& ray_indices,
         const std::optional<py::array_t<
             double, py::array::c_style | py::array::forcecast>>& pixel_offsets,
         const std::optional<CheckedIndices>& sample_ids, const size_t batch,
         const std::string& background_id,
         const std::optional<std::string>& output_file_name,
         const std::optional<double> length_scale, const double stencil_scale,
         const size_t max_stencil_retries, const double abs_tol,
         const double rel_tol, const std::optional<double> escape_radius,
         const double max_redshift, const double pole_tolerance,
         const double grazing_tolerance, const size_t num_crossing_samples,
         const SolverOptions& solver) {
        initialize_kokkos(std::nullopt);
        const TraceOptions options{.abs_tol = abs_tol,
                                   .rel_tol = rel_tol,
                                   .escape_radius = escape_radius,
                                   .max_redshift = max_redshift,
                                   .solver = solver};
        const LightBeamOptions beam_options{
            .target_radius = target_radius,
            .length_scale = length_scale.value_or(target_radius),
            .stencil_scale = stencil_scale,
            .max_stencil_retries = max_stencil_retries,
            .pole_tolerance = pole_tolerance,
            .grazing_tolerance = grazing_tolerance,
            .num_crossing_samples = num_crossing_samples};
        const auto samples = make_samples(
            ray_indices ? std::optional{ray_indices->values} : std::nullopt,
            pixel_offsets,
            sample_ids ? std::optional{sample_ids->values} : std::nullopt);
        const auto beams = trace_beams(
            make_not_null(&background_spacetime), make_not_null(&camera), frame,
            rank, num_ranks, options, beam_options, samples, background_id,
            output_file_name, batch);
        return py::make_tuple(beam_table_to_dict(beams.table),
                              metadata_to_dict(beams.metadata));
      },
      py::arg("background_spacetime"), py::arg("camera"),
      py::arg("target_radius"), py::arg("frame") = 0, py::arg("rank") = 0,
      py::arg("num_ranks") = 1, py::arg("ray_indices") = std::nullopt,
      py::arg("pixel_offsets") = std::nullopt,
      py::arg("sample_ids") = std::nullopt, py::arg("batch") = 0,
      py::arg("background_id") = "", py::arg("output_file_name") = std::nullopt,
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
      py::arg("solver") = SolverOptions{},
      "Trace the beams of a frame on this rank (opt-in; 'trace_frame' is "
      "unchanged). Without 'ray_indices', every output pixel is one sample "
      "with zero offset. Otherwise 'ray_indices' (shape (n,)) and "
      "'pixel_offsets' (shape (n, 2), right and down in output pixels, "
      "default zero) are the same global list of samples on every rank, and "
      "each rank traces the samples whose parent pixel it owns. "
      "'sample_ids' (shape (n,)) optionally sets the sample IDs, e.g. for "
      "independently traced refinement batches numbered by 'batch'; by "
      "default they count the samples of each parent pixel. Analytic "
      "backgrounds are identified with their parameters; for others, "
      "'background_id' is descriptive and cache reuse is "
      "unavailable (CacheReusable = 0). If "
      "'output_file_name' is given, the rows are written to the subfile "
      "'Beams/Frame<frame>' of that file (use one file per rank). Returns "
      "(arrays, metadata): a dict of named numpy arrays with one row per "
      "sample (see 'spectre.RayTracer.ReadBeams' for the names and shapes) "
      "and a dict of metadata.");
  py::class_<TraceSession>(
      m, "TraceSession",
      "One initialized scene. Pass C-contiguous uintp parent indices, "
      "float64 offsets (n,2) and uintp sample IDs. Results own their arrays.")
      .def(
          py::init([](BackgroundSpacetime& background_spacetime, Camera& camera,
                      const double target_radius, const size_t frame,
                      const std::optional<double> length_scale,
                      const double stencil_scale,
                      const size_t max_stencil_retries, const double abs_tol,
                      const double rel_tol,
                      const std::optional<double> escape_radius,
                      const double max_redshift, const double pole_tolerance,
                      const double grazing_tolerance,
                      const size_t num_crossing_samples,
                      const SolverOptions& solver) {
            initialize_kokkos(std::nullopt);
            const auto [options, beam_options] = make_beam_options(
                target_radius, length_scale, stencil_scale, max_stencil_retries,
                abs_tol, rel_tol, escape_radius, max_redshift, pole_tolerance,
                grazing_tolerance, num_crossing_samples, solver);
            return std::make_unique<TraceSession>(background_spacetime, camera,
                                                  frame, options, beam_options);
          }),
          py::arg("background_spacetime"), py::arg("camera"),
          py::arg("target_radius"), py::arg("frame") = 0,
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
          py::arg("solver") = SolverOptions{})
      .def_property_readonly(
          "metadata",
          [](const TraceSession& session) {
            return metadata_to_dict(session.metadata());
          },
          "Return a copy of the session metadata.")
      .def_property_readonly(
          "ray_key", &TraceSession::ray_key,
          "Ordinary cache identity for this scene and frame.")
      .def_property_readonly(
          "beam_key", &TraceSession::beam_key,
          "Tangent cache identity including stencil settings.")
      .def_property_readonly("capacities", &TraceSession::capacities,
                             "Current scratch capacities for sequential reuse.")
      .def(
          "trace_rays",
          [](TraceSession& session,
             const py::array_t<size_t, py::array::c_style>& indices,
             const py::array_t<double, py::array::c_style>& offsets,
             const py::array_t<size_t, py::array::c_style>& ids) {
            const auto samples = make_samples(indices, offsets, ids).value();
            auto batch = [&]() {
              const py::gil_scoped_release release{};
              return session.trace_rays(samples);
            }();
            auto result = rays_to_dict(batch.rays);
            const auto n = static_cast<py::ssize_t>(batch.samples.size());
            py::array_t<size_t> parents(n), identities(n);
            py::array_t<double> positions(std::vector<py::ssize_t>{n, 2});
            for (py::ssize_t i = 0; i < n; ++i) {
              const auto& sample = batch.samples[static_cast<size_t>(i)];
              parents.mutable_at(i) = sample.ray_index;
              identities.mutable_at(i) = sample.sample_id.value();
              positions.mutable_at(i, 0) = sample.pixel_offset[0];
              positions.mutable_at(i, 1) = sample.pixel_offset[1];
            }
            result["RayIndex"] = parents;
            result["PixelOffset"] = positions;
            result["SampleId"] = identities;
            return result;
          },
          py::arg("ray_indices").noconvert(),
          py::arg("pixel_offsets").noconvert(),
          py::arg("sample_ids").noconvert(),
          "Trace ordinary rays in request order. Returns a dictionary of owned "
          "arrays.")
      .def(
          "trace_beams",
          [](TraceSession& session,
             const py::array_t<size_t, py::array::c_style>& indices,
             const py::array_t<double, py::array::c_style>& offsets,
             const py::array_t<size_t, py::array::c_style>& ids) {
            const auto samples = make_samples(indices, offsets, ids).value();
            auto batch = [&]() {
              const py::gil_scoped_release release{};
              return session.trace_beams(samples);
            }();
            return beam_table_to_dict(batch);
          },
          py::arg("ray_indices").noconvert(),
          py::arg("pixel_offsets").noconvert(),
          py::arg("sample_ids").noconvert(),
          "Return an owned beam table in request order. Check BeamValid before "
          "using derivatives.");
  m.def(
      "beam_metadata",
      [](BackgroundSpacetime& background_spacetime, Camera& camera,
         const double target_radius, const size_t frame,
         const std::string& background_id,
         const std::optional<double> length_scale, const double stencil_scale,
         const size_t max_stencil_retries, const double abs_tol,
         const double rel_tol, const std::optional<double> escape_radius,
         const double max_redshift, const double pole_tolerance,
         const double grazing_tolerance, const size_t num_crossing_samples,
         const SolverOptions& solver) {
        initialize_kokkos(std::nullopt);
        const auto [options, beam_options] = make_beam_options(
            target_radius, length_scale, stencil_scale, max_stencil_retries,
            abs_tol, rel_tol, escape_radius, max_redshift, pole_tolerance,
            grazing_tolerance, num_crossing_samples, solver);
        return metadata_to_dict(beam_metadata(
            make_not_null(&background_spacetime), make_not_null(&camera), frame,
            options, beam_options, background_id));
      },
      py::arg("background_spacetime"), py::arg("camera"),
      py::arg("target_radius"), py::arg("frame") = 0,
      py::arg("background_id") = "", py::arg("length_scale") = std::nullopt,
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
      py::arg("solver") = SolverOptions{},
      "The metadata that 'trace_beams' writes for this configuration, from "
      "the initialized background and camera, without tracing. The partition "
      "entries are those of one rank without samples.");
  m.def(
      "trace_reference_rays",
      [](BackgroundSpacetime& background_spacetime, Camera& camera,
         const CheckedIndices& ray_indices,
         const py::array_t<double, py::array::c_style | py::array::forcecast>&
             pixel_offsets,
         const double target_radius, const size_t frame, const double abs_tol,
         const double rel_tol, const std::optional<double> escape_radius,
         const double max_redshift, const double pole_tolerance,
         const double grazing_tolerance, const size_t num_crossing_samples,
         const SolverOptions& solver) {
        initialize_kokkos(std::nullopt);
        const TraceOptions options{.abs_tol = abs_tol,
                                   .rel_tol = rel_tol,
                                   .escape_radius = escape_radius,
                                   .max_redshift = max_redshift,
                                   .solver = solver};
        LightBeamOptions beam_options{};
        beam_options.target_radius = target_radius;
        beam_options.pole_tolerance = pole_tolerance;
        beam_options.grazing_tolerance = grazing_tolerance;
        beam_options.num_crossing_samples = num_crossing_samples;
        const auto samples =
            make_samples(ray_indices.values, pixel_offsets, std::nullopt)
                .value();
        const auto rays = trace_reference_rays(
            make_not_null(&background_spacetime), make_not_null(&camera), frame,
            samples, options, beam_options);
        return rays_to_dict(rays);
      },
      py::arg("background_spacetime"), py::arg("camera"),
      py::arg("ray_indices"), py::arg("pixel_offsets"),
      py::arg("target_radius"), py::arg("frame") = 0,
      py::arg("abs_tol") = default_options.abs_tol,
      py::arg("rel_tol") = default_options.rel_tol,
      py::arg("escape_radius") = default_options.escape_radius,
      py::arg("max_redshift") = default_options.max_redshift,
      py::arg("pole_tolerance") = default_light_beam_options.pole_tolerance,
      py::arg("grazing_tolerance") =
          default_light_beam_options.grazing_tolerance,
      py::arg("num_crossing_samples") =
          default_light_beam_options.num_crossing_samples,
      py::arg("solver") = SolverOptions{},
      "Trace independent ordinary rays (diagnostic, opt-in) at the parent "
      "pixels 'ray_indices' (shape (n,)) displaced by 'pixel_offsets' (shape "
      "(n, 2), right and down in output pixels), launched exactly as "
      "'trace_beams' launches a sample with that offset. Each ray is "
      "integrated on its own, without tangent equations, backward to the "
      "first outward crossing of the sphere of radius 'target_radius'. Pass "
      "the options of the beams being validated. Returns a dict of arrays "
      "with one row per ray: RayStatus, DegeneratePole, Crossed, Ambiguous, "
      "Grazing, LaunchEnergy, Time, State (n, 7), SkyDirection (n, 3) "
      "(outward n = -Pi / |Pi| at the crossing, NaN unless Crossed) and "
      "LaunchDirection (n, 3) in the camera rest frame.");
  m.def(
      "read_beam_request",
      [](const std::string& file_name) {
        return beam_request_to_dict(read_beam_request(file_name));
      },
      py::arg("file_name"),
      "Read a beam request file with the C++ reader. Returns a dict with "
      "'Requests' and 'Baseline' as arrays (n, 4) of (RayIndex, SampleId, "
      "OffsetRight, OffsetDown) and the other entries of the file.");
  m.def(
      "write_beam_request",
      [](const std::string& file_name, const py::dict& request) {
        write_beam_request(file_name, dict_to_beam_request(request));
      },
      py::arg("file_name"), py::arg("request"),
      "Write a beam request file with the C++ writer from a dict as "
      "'read_beam_request' returns it. The digests are written as given.");
  m.def(
      "execute_beam_request",
      [](BackgroundSpacetime& background_spacetime, Camera& camera,
         const std::string& request_file,
         const std::vector<std::string>& baseline_files,
         const double target_radius, const size_t rank, const size_t num_ranks,
         const std::string& background_id,
         const std::optional<std::string>& output_file_name,
         const std::optional<double> length_scale, const double stencil_scale,
         const size_t max_stencil_retries, const double abs_tol,
         const double rel_tol, const std::optional<double> escape_radius,
         const double max_redshift, const double pole_tolerance,
         const double grazing_tolerance, const size_t num_crossing_samples,
         const SolverOptions& solver) {
        initialize_kokkos(std::nullopt);
        const auto [options, beam_options] = make_beam_options(
            target_radius, length_scale, stencil_scale, max_stencil_retries,
            abs_tol, rel_tol, escape_radius, max_redshift, pole_tolerance,
            grazing_tolerance, num_crossing_samples, solver);
        const auto beams = execute_beam_request(
            make_not_null(&background_spacetime), make_not_null(&camera), rank,
            num_ranks, options, beam_options, read_beam_request(request_file),
            baseline_files, background_id, output_file_name);
        return py::make_tuple(beam_table_to_dict(beams.table),
                              metadata_to_dict(beams.metadata));
      },
      py::arg("background_spacetime"), py::arg("camera"),
      py::arg("request_file"), py::arg("baseline_files"),
      py::arg("target_radius"), py::arg("rank") = 0, py::arg("num_ranks") = 1,
      py::arg("background_id") = "", py::arg("output_file_name") = std::nullopt,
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
      py::arg("solver") = SolverOptions{},
      "Execute a beam request with the C++ consumer "
      "('ray_tracing::execute_beam_request'): check the live configuration "
      "and the baseline files, then trace the requested samples of this rank "
      "as the request's batch. Returns (arrays, metadata) like "
      "'trace_beams'.");
  bind_events(m);
  m.def("reconstruct_c8", &screen::reconstruct_c8, py::arg("model"),
        py::arg("identity"), py::arg("first_row"), py::arg("count"),
        py::arg("threads") = 1, py::call_guard<py::gil_scoped_release>(),
        "Build count full C8 rows starting at first_row. Deferred directions "
        "remain unknown.");
  m.def("resolve_c8", &screen::resolve_c8, py::arg("block"), py::arg("session"),
        py::arg("rolled"), py::call_guard<py::gil_scoped_release>(),
        "Return a new block resolving pending samples for the selected session "
        "orientation.");
}

}  // namespace ray_tracing
