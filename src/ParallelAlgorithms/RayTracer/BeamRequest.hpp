// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {

/// Version of the beam request files that `read_beam_request` reads
constexpr uint32_t beam_request_version = 1;

/// Identity of a beam sample: (RayIndex, SampleId, OffsetRight, OffsetDown)
/// as stored in the float64 columns of the beam tables
using BeamIdentity = std::array<double, 4>;

/*!
 * \brief A plan to trace the missing samples of a refinement round as a new
 * batch, as written by `spectre.Visualization.BeamRefinement.write_plan`.
 *
 * The request file is an H5 file with the group `BeamRequest`. Its
 * attributes hold `RequestSchema`, `RequestVersion`, `Frame`, `Batch`,
 * `CacheKey` (the text of `beam_cache_key` of the saved beams), `Fingerprint`,
 * `BaselineDigest`, `RequestDigest` and counts. The datasets `Requests` and
 * `Baseline` hold rows (RayIndex, SampleId, OffsetRight, OffsetDown) sorted by
 * (RayIndex, SampleId): the samples to trace and the samples of the baseline
 * files the plan was made from. See the Python module for the full format and
 * the digests (SHA-256, computed and checked in Python). C++ consumers don't
 * recompute the digests; `check_beam_request` instead compares the baseline
 * identities exactly with the baseline files.
 */
struct BeamRequest {
  /// Zero-based camera frame of the baseline and new launches.
  size_t frame = 0;
  /// Batch number of the new samples
  size_t batch = 0;
  /// Canonical propagation configuration of the baseline.
  std::string cache_key{};
  /// Planner fingerprint retained for identity checks.
  std::string fingerprint{};
  /// Python digest of the saved baseline.
  std::string baseline_digest{};
  /// Python digest of the requested refinement.
  std::string request_digest{};
  /// The samples to trace, all with explicit sample IDs
  std::vector<BeamSample> samples{};
  /// Identities of the baseline samples, sorted by (RayIndex, SampleId)
  std::vector<BeamIdentity> baseline{};
  /// Batch numbers of the baseline
  std::vector<size_t> baseline_batches{};
  /// Parents the refinement rule selected, and how many of their central
  /// samples escaped or were captured (for reports)
  std::vector<size_t> eligible_parents{};
  /// Selected parents whose centers escaped.
  size_t num_escaped_parents = 0;
  /// Selected parents whose centers were captured.
  size_t num_captured_parents = 0;
  /// Refinement rule: description, subdivision factor and filter radius
  std::string rule{};
  /// Child divisions along each parent axis.
  size_t subdivision_factor = 3;
  /// Filter support radius in pixels.
  double filter_radius = 2.0;
};

/// Write a request file (see `BeamRequest`). The file must not exist. The
/// digests are written as given.
void write_beam_request(const std::string& file_name,
                        const BeamRequest& request);

/// Read a request file (see `BeamRequest`). Checks the schema and version,
/// that the counts match the tables, and that the indices are exact integers.
BeamRequest read_beam_request(const std::string& file_name);

/*!
 * \brief Read the sample identities of a frame from beam files and check that
 * they form complete batches of one configuration.
 *
 * Every file must hold the table `Beams/Frame<frame>` with the legend of
 * `beam_table_legend()`, schema version `beam_schema_version`, and the
 * `CacheKey` given. The files of each batch must hold each rank in
 * `[0, NumRanks)` exactly once and `NumSamples` rows in total, and keys
 * (RayIndex, SampleId) must not repeat. Returns the identities sorted by key.
 */
std::vector<BeamIdentity> read_beam_identities(
    const std::vector<std::string>& beam_files, size_t frame,
    const std::string& cache_key);

/*!
 * \brief Check a request against the live configuration and the baseline
 * files before tracing.
 *
 * Errors, before anything is integrated, if the live configuration isn't
 * reusable (`beam_cache_reusable`), if `beam_cache_key(live_metadata)`
 * differs from the request's (listing the differing entries), if no baseline
 * files are given, if the baseline files are incomplete or their identities
 * differ from the request's baseline (a stale plan), or if a requested sample
 * is invalid, repeats, or already exists in the baseline.
 */
void check_beam_request(const BeamRequest& request,
                        const BeamMetadata& live_metadata,
                        const std::vector<std::string>& baseline_files);

/*!
 * \brief Trace the samples of a request on this rank as its new batch.
 *
 * Computes the live metadata of the initialized background and camera
 * (`beam_metadata`), checks the request (`check_beam_request`), and calls
 * `trace_beams` with the global list of requested samples, their sample IDs
 * and the request's batch number, so each rank traces the samples of the
 * parents it owns. A request without samples returns an empty table and
 * writes nothing. Use the same `num_ranks` on every rank, and the trace
 * options and target radius that the saved beams were traced with (they are
 * part of the cache key).
 *
 * This is the path for backgrounds that the Python bindings can't construct,
 * e.g. `NumericData`: such a background needs a `background_id` that names
 * the dataset and its version, as for the saved beams. Write the output to
 * `<prefix>_beams_batch<k>.staging/rank<r>.partial.h5` and rename it to
 * `rank<r>.h5` once this function returns; then
 * `spectre render-black-hole --execute-request` (or
 * `BeamRefinement.execute_plan`) with the same `--beam-ranks` validates and
 * publishes the batch without tracing.
 */
BeamFrame execute_beam_request(
    gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    gsl::not_null<Camera*> camera_ptr, size_t rank, size_t num_ranks,
    const TraceOptions& options, const LightBeamOptions& beam_options,
    const BeamRequest& request, const std::vector<std::string>& baseline_files,
    const std::string& background_id = "",
    const std::optional<std::string>& output_file_name = std::nullopt);

}  // namespace ray_tracing
