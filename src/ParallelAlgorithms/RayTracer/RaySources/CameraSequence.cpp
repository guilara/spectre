// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/RaySources/CameraSequence.hpp"

#include <filesystem>
#include <numeric>
#include <pup_stl.h>
#include <set>
#include <stdexcept>
#include <utility>

#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "Utilities/Serialization/PupStlCpp17.hpp"

namespace ray_tracing {
CameraSequence::CameraSequence(std::vector<ObserverState> states,
                               CameraProjection projection,
                               std::array<size_t, 2> resolution,
                               bool center_rays, double integration_time,
                               bool only_upper_half)
    : states_(std::move(states)),
      projection_(std::move(projection)),
      resolution_(resolution),
      center_rays_(center_rays),
      integration_time_(integration_time),
      only_upper_half_(only_upper_half) {
  validate();
}

ObserverState CameraSequence::state(const size_t frame) const {
  return states_.at(frame);
}

Camera CameraSequence::resolve(const size_t frame) const {
  auto camera = Camera::from_observer(
      states_.at(frame), projection_, resolution_, center_rays_,
      integration_time_, only_upper_half_, std::nullopt, 0., size());
  camera.sequence_frame_ = frame;
  return camera;
}

void CameraSequence::validate() const {
  if (states_.empty()) {
    throw std::invalid_argument("Camera sequence requires at least one event");
  }
  for (size_t i = 0; i < size(); ++i) {
    if (i != 0 and not(states_[i].epoch > states_[i - 1].epoch)) {
      throw std::invalid_argument(
          "Observer epochs must be strictly increasing");
    }
    const auto camera = resolve(i);
    camera.num_rays(i);
    const auto bounds = camera.time_bounds(i);
    if (not(bounds[0] < bounds[1])) {
      throw std::invalid_argument("Duration does not advance coordinate time");
    }
  }
}

void CameraSequence::pup(PUP::er& p) {
  size_t count = size();
  p | count;
  if (p.isUnpacking()) {
    states_.resize(count);
  }
  for (auto& s : states_) {
    p | s.epoch;
    p | s.position;
    p | s.four_velocity;
    p | s.forward;
    p | s.up;
    p | s.right;
  }
  p | projection_;
  p | resolution_;
  p | center_rays_;
  p | integration_time_;
  p | only_upper_half_;
  if (p.isUnpacking()) {
    validate();
  }
}

std::vector<SequenceFrame> trace_sequence(
    const gsl::not_null<BackgroundSpacetime*> background,
    const CameraSequence& sequence,
    const std::optional<std::vector<size_t>>& frames, const size_t rank,
    const size_t num_ranks, const TraceOptions& options,
    const std::optional<std::string>& output_file_name) {
  if (sequence.size() == 0 or options.num_output_steps == 1) {
    throw std::invalid_argument("Invalid sequence or history sample count");
  }
  RayTracer_detail::validate_options(options);
  std::vector<size_t> all;
  if (not frames) {
    all.resize(sequence.size());
    std::iota(all.begin(), all.end(), size_t{0});
  }
  const auto& selected = frames ? *frames : all;
  std::set<size_t> destinations;
  if (output_file_name) {
    const std::filesystem::path path(*output_file_name);
    if (output_file_name->find('\0') != std::string::npos or
        path.extension() != ".h5" or
        std::filesystem::exists(std::filesystem::symlink_status(path)) or
        (path.has_parent_path() and
         not std::filesystem::is_directory(path.parent_path()))) {
      throw std::invalid_argument(
          "Sequence output requires a new .h5 file in an existing directory");
    }
  }
  for (const size_t frame : selected) {
    if (frame >= sequence.size()) {
      throw std::out_of_range("Sequence frame out of range");
    }
    if (output_file_name and not destinations.insert(frame).second) {
      throw std::invalid_argument(
          "Repeated sequence frame would overwrite output");
    }
  }
  const auto [first, count] =
      partition_ranks(sequence.resolve(0).num_rays(0), rank, num_ranks);
  RayTracer_detail::checked_rows(count, options.num_output_steps);
  if (output_file_name and count != 0) {
    RayTracer_detail::table_index(first + (count - 1), "RayIndex");
  }
  std::vector<SequenceFrame> result;
  result.reserve(selected.size());
  for (const size_t frame : selected) {
    auto camera = sequence.resolve(frame);
    SequenceFrame row{frame,
                      camera.time_bounds(frame)[1],
                      first,
                      RayResults("sequence results", count),
                      RayStatuses("sequence statuses", count),
                      std::nullopt};
    if (options.num_output_steps != 0) {
      row.history.emplace("sequence history", count, options.num_output_steps);
    }
    trace_frame(row.results, row.statuses, row.history, background,
                make_not_null(&camera), frame, rank, num_ranks, options,
                output_file_name, "Camera/Frame" + std::to_string(frame),
                "RayTraces/Frame" + std::to_string(frame));
    result.push_back(std::move(row));
  }
  return result;
}
}  // namespace ray_tracing
