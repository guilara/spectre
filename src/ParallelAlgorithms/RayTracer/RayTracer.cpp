// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"

#include <array>
#include <boost/multiprecision/cpp_int.hpp>
#include <limits>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "IO/H5/Dat.hpp"
#include "IO/H5/File.hpp"
#include "Parallel/Printf/Printf.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/KerrSolver.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "Utilities/ErrorHandling/Assert.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/GetOutput.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"

namespace ray_tracing {

std::ostream& operator<<(std::ostream& os, const RayStatus status) {
  switch (status) {
    case RayStatus::TimeLimitReached:
      return os << "TimeLimitReached";
    case RayStatus::Escaped:
      return os << "Escaped";
    case RayStatus::Captured:
      return os << "Captured";
    case RayStatus::OutsideBackground:
      return os << "OutsideBackground";
    case RayStatus::Failed:
      return os << "Failed";
    default:
      ERROR("Unknown RayStatus " << static_cast<int>(status));
  }
}

template <typename BackgroundSpacetime, typename RaySource>
RayTracer<BackgroundSpacetime, RaySource>::RayTracer(
    BackgroundSpacetime* background_spacetime, RaySource* ray_source,
    RayResults ray_results, RayStatuses ray_statuses,
    std::optional<RayTraces> ray_traces, const size_t ray_index_start,
    TraceOptions options)
    : background_spacetime_(background_spacetime),
      ray_source_(ray_source),
      ray_results_(std::move(ray_results)),
      ray_statuses_(std::move(ray_statuses)),
      ray_traces_(std::move(ray_traces)),
      ray_index_start_(ray_index_start),
      options_(std::move(options)) {}

template <typename BackgroundSpacetime, typename RaySource>
void RayTracer<BackgroundSpacetime, RaySource>::operator()(
    const size_t i) const {
  const size_t ray_index = ray_index_start_ + i;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const auto clear_history = [&]() {
    for (size_t j = 0; j < options_.num_output_steps; ++j) {
      for (size_t k = 0; k < num_vars; ++k) {
        ray_traces_.value()(i, j, k) = nan;
      }
    }
  };
  clear_history();
  RayTracer_detail::Vars ray{};
  ray.fill(nan);
  RayStatus status = RayStatus::Failed;
  const char* stage = "Launching";
  try {
    const auto initial_state =
        (*ray_source_)(ray_index, *background_spacetime_);
    const auto& initial_position =
        get<Tags::Position<double, Dim, Frame>>(initial_state);
    const auto& initial_momentum =
        get<Tags::Momentum<double, Dim, Frame>>(initial_state);
    ray = RayTracer_detail::Vars{
        {get<0>(initial_position), get<1>(initial_position),
         get<2>(initial_position), get<0>(initial_momentum),
         get<1>(initial_momentum), get<2>(initial_momentum), 0.0}};
    const double start_time = get<::Tags::Time>(initial_state);
    // Integration time can be negative if tracing backwards in time
    const double integration_time = get<Tags::IntegrationTime>(initial_state);

    stage = "Integrating";
    status = RayTracer_detail::integrate_ray(
        make_not_null(&ray), start_time, integration_time,
        *background_spacetime_, options_, ray_traces_, i);
  } catch (const RayTracer_detail::BackgroundUnavailable& /*e*/) {
    status = RayStatus::OutsideBackground;
  } catch (const std::runtime_error& e) {
    if (not RayTracer_detail::is_recoverable(e)) {
      throw;
    }
    ray.fill(nan);
    clear_history();
    if (options_.verbosity >= ::Verbosity::Quiet) {
      Parallel::printf("%s ray %zu failed: %s\n", stage, ray_index, e.what());
    }
  }
  if (options_.verbosity >= ::Verbosity::Debug) {
    Parallel::printf("Done integrating ray %zu: %s\n", ray_index,
                     get_output(status));
  }
  ray_statuses_(i) = status;
  for (size_t j = 0; j < num_vars; ++j) {
    ray_results_(i, j) = gsl::at(ray, j);
  }
}

std::pair<size_t, size_t> partition_ranks(const size_t total_num_rays,
                                          const size_t rank,
                                          const size_t num_ranks) {
  if (rank >= num_ranks) {
    throw std::invalid_argument("Ray tracer rank out of range");
  }
  // The historical endpoints are floors. Even the remainder times the
  // rank can overflow size_t, so form the exact product in twice the width.
  static_assert(std::numeric_limits<size_t>::digits <= 64);
  const auto endpoint = [total_num_rays, num_ranks](const size_t boundary) {
    return static_cast<size_t>(
        boost::multiprecision::uint128_t{total_num_rays} * boundary /
        num_ranks);
  };
  const size_t ray_index_start = endpoint(rank);
  const size_t ray_index_end = endpoint(rank + 1);
  return {ray_index_start, ray_index_end - ray_index_start};
}

void trace_frame(
    const RayResults& ray_results, const RayStatuses& ray_statuses,
    const std::optional<RayTraces>& ray_traces,
    const gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    const gsl::not_null<RaySource*> ray_source_ptr, const size_t frame,
    const size_t rank, const size_t num_ranks, const TraceOptions& options,
    const std::optional<std::string>& output_file_name,
    const std::optional<std::string>& results_subfile_name,
    const std::optional<std::string>& traces_subfile_name) {
  auto& background_spacetime = *background_spacetime_ptr;
  auto& ray_source = *ray_source_ptr;
  const size_t num_output_steps = options.num_output_steps;

  RayTracer_detail::validate_options(options);
  RayTracer_detail::resolve_solver(*background_spacetime_ptr, options, false);
  if (frame >= ray_source.num_frames() or num_output_steps == 1) {
    throw std::invalid_argument("Invalid frame or history sample count");
  }
  // Load data for this frame
  background_spacetime.initialize(ray_source.time_bounds(frame));

  // Initialize ray source given the background spacetime
  ray_source.initialize(frame, background_spacetime);

  // Get number of rays to trace for this rank
  const auto [ray_index_start, num_rays_this_rank] =
      partition_ranks(ray_source.num_rays(frame), rank, num_ranks);

  RayTracer_detail::checked_rows(num_rays_this_rank, num_output_steps);
  if (output_file_name and results_subfile_name and num_rays_this_rank > 0) {
    RayTracer_detail::table_index(ray_index_start + (num_rays_this_rank - 1),
                                  "RayIndex");
  }
  // Check size of output arrays
  if (ray_results.extent(0) != num_rays_this_rank or
      ray_statuses.extent(0) != num_rays_this_rank) {
    throw std::invalid_argument("Incorrect ray result or status extent");
  }
  if (num_output_steps > 0 and
      (not ray_traces or ray_traces->extent(0) != num_rays_this_rank or
       ray_traces->extent(1) != num_output_steps)) {
    throw std::invalid_argument("Missing or incorrectly sized ray history");
  }

  // Integrate geodesics in parallel
  if (options.verbosity >= ::Verbosity::Quiet) {
    Parallel::printf("Rank %zu: tracing %zu geodesics on %d threads...\n", rank,
                     num_rays_this_rank,
                     Kokkos::DefaultHostExecutionSpace{}.concurrency());
  }
  RayTracer_detail::with_scene<analytic_background_spacetimes>(
      background_spacetime, [&](const auto& background) {
        RayTracer_detail::with_scene<all_ray_sources>(
            ray_source, [&](const auto& source) {
              const RayTracer tracer(&background, &source, ray_results,
                                     ray_statuses, ray_traces, ray_index_start,
                                     options);
              RayTracer_detail::trace_on_host("Trace geodesics",
                                              num_rays_this_rank, tracer);
            });
      });

  // Write results to disk if requested
  if (output_file_name.has_value()) {
    h5::H5File<h5::AccessType::ReadWrite> h5file(output_file_name.value(),
                                                 true);
    const std::vector<std::string> vars_legend{"X",  "Y",  "Z",       "Px",
                                               "Py", "Pz", "Redshift"};
    ASSERT(vars_legend.size() == num_vars,
           "Legend size does not match number of ray variables.");
    // Write frame data
    if (results_subfile_name.has_value()) {
      std::vector<std::string> legend{"RayIndex", "Status"};
      legend.insert(legend.end(), vars_legend.begin(), vars_legend.end());
      auto& frame_datfile =
          h5file.insert<h5::Dat>(results_subfile_name.value(), legend);
      std::vector<double> row_data(legend.size());
      for (size_t i = 0; i < num_rays_this_rank; ++i) {
        row_data[0] = static_cast<double>(ray_index_start + i);
        row_data[1] = static_cast<double>(static_cast<int>(ray_statuses(i)));
        for (size_t k = 0; k < num_vars; ++k) {
          row_data[k + 2] = ray_results(i, k);
        }  // for vars
        frame_datfile.append(row_data);
      }  // for num_rays_this_rank
      h5file.close_current_object();
    }
    // Write ray traces
    if (num_output_steps > 0 and traces_subfile_name.has_value()) {
      std::vector<double> row_data(num_vars);
      for (size_t i = 0; i < num_rays_this_rank; ++i) {
        auto& datfile =
            h5file.insert<h5::Dat>(traces_subfile_name.value() + "/Ray" +
                                       std::to_string(ray_index_start + i),
                                   vars_legend);
        for (size_t j = 0; j < num_output_steps; ++j) {
          for (size_t k = 0; k < num_vars; ++k) {
            row_data[k] = (*ray_traces)(i, j, k);
          }  // for vars
          datfile.append(row_data);
        }  // for num_output_steps
        h5file.close_current_object();
      }  // for num_rays_this_rank
    }
  }  // if output_file_name
}

void trace_frames(
    const gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    const gsl::not_null<RaySource*> ray_source_ptr, const size_t rank,
    const size_t num_ranks, const TraceOptions& options,
    const std::optional<std::string>& output_file_name) {
  if (options.num_output_steps == 1) {
    throw std::invalid_argument("History requires at least two samples");
  }
  // Ray source keeps track of time
  auto& ray_source = *ray_source_ptr;
  // Allocate memory for output (will be resized later)
  RayResults ray_results;
  RayStatuses ray_statuses;
  std::optional<RayTraces> ray_traces;
  // Loop over frames
  const size_t num_frames = ray_source.num_frames();
  if (const auto* camera = dynamic_cast<const Camera*>(&ray_source);
      camera != nullptr and camera->has_supplied_observer() and
      num_frames != 1) {
    throw std::invalid_argument(
        "A supplied observer cannot trace multiple frames");
  }
  Kokkos::Timer timer{};
  for (size_t frame = 0; frame < num_frames; ++frame) {
    if (options.verbosity >= ::Verbosity::Quiet) {
      Parallel::printf("Rank %zu: tracing frame %zu...\n", rank, frame);
    }
    timer.reset();
    // Resize output arrays if needed
    const auto [start, num_rays_this_rank] =
        partition_ranks(ray_source.num_rays(frame), rank, num_ranks);
    if (output_file_name and num_rays_this_rank > 0) {
      RayTracer_detail::table_index(start + (num_rays_this_rank - 1),
                                    "RayIndex");
    }
    RayTracer_detail::checked_rows(num_rays_this_rank,
                                   options.num_output_steps);
    if (ray_results.extent(0) != num_rays_this_rank or
        ray_statuses.extent(0) != num_rays_this_rank) {
      ray_results = RayResults("RayResults", num_rays_this_rank);
      ray_statuses = RayStatuses("RayStatuses", num_rays_this_rank);
    }
    if (options.num_output_steps > 0 and
        (not ray_traces or ray_traces->extent(0) != num_rays_this_rank or
         ray_traces->extent(1) != options.num_output_steps)) {
      ray_traces.emplace("RayTraces", num_rays_this_rank,
                         options.num_output_steps);
    }
    // Trace geodesics for this frame
    trace_frame(ray_results, ray_statuses, ray_traces, background_spacetime_ptr,
                ray_source_ptr, frame, rank, num_ranks, options,
                output_file_name, "Camera/Frame" + std::to_string(frame),
                "RayTraces/Frame" + std::to_string(frame));
    if (options.verbosity >= ::Verbosity::Quiet) {
      Parallel::printf("Rank %zu: frame %zu done in %g seconds.\n", rank, frame,
                       timer.seconds());
    }
  }
}

}  // namespace ray_tracing
