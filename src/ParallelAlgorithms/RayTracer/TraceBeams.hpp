// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"

namespace ray_tracing {

/// Version of the beam table schema that `trace_beams` writes. Increase it
/// whenever the columns or their meaning change.
constexpr uint32_t beam_schema_version = 1;

/*!
 * \brief A sample of `trace_beams`: the output pixel `ray_index` (the global
 * ray index of `trace_frame`) displaced by a continuous offset.
 *
 * The offset $(\delta_1, \delta_2)$ is (right, down) in units of output pixels,
 * also when the sample is a probe ray or the center of a subpixel. The sample
 * launches at the fractional pixel index
 * $(i_1 + \delta_1, i_2 + \delta_2)$ with $i_1 = \mathrm{ray\_index} \bmod N_1$
 * and $i_2 = \lfloor \mathrm{ray\_index} / N_1 \rfloor$ (see
 * `screen_direction`).
 *
 * `sample_id` is optional. If given, it must be given for all samples of the
 * batch and identifies the sample together with `ray_index`, e.g. for
 * independently traced adaptive refinement batches. Otherwise `trace_beams`
 * assigns it.
 */
struct BeamSample {
  BeamSample() = default;
  /// Copy a parent index and pixel displacement with optional explicit ID.
  BeamSample(size_t ray_index_in, const std::array<double, 2>& pixel_offset_in,
             std::optional<size_t> sample_id_in = std::nullopt)
      : ray_index(ray_index_in),
        pixel_offset(pixel_offset_in),
        sample_id(sample_id_in) {}

  /// Zero-based row-major parent pixel.
  size_t ray_index = 0;
  /// Fractional pixel offsets to the right and down.
  std::array<double, 2> pixel_offset{{0.0, 0.0}};
  /// Identity within the parent, assigned by the tracer if absent.
  std::optional<size_t> sample_id = std::nullopt;
};

/*!
 * \brief Rank-local table of beam samples, one row per sample.
 *
 * All views live in host memory and use `Kokkos::LayoutRight`, so trailing
 * matrix indices are row-major. Unavailable entries are quiet NaNs. The rows
 * follow the order of the samples on this rank. See `trace_beams` for the
 * meaning of each column.
 */
struct BeamTable {
  /// Host view with contiguous trailing index and shared storage on copy.
  template <typename T>
  using View = Kokkos::View<T, Kokkos::LayoutRight, Kokkos::HostSpace>;

  BeamTable() = default;
  /// Allocate storage for this many rank-local samples, including zero.
  explicit BeamTable(size_t num_samples);

  /// Number of rows
  size_t size() const { return ray_index.extent(0); }

  /// Global index of the parent output pixel
  View<size_t*> ray_index;
  /// Ordinal of the sample among the samples of its parent pixel. Together
  /// with `ray_index` it is a globally unique key.
  View<size_t*> sample_id;
  /// Offset (right, down) from the parent pixel in output pixels
  View<double* [2]> pixel_offset;
  /// Why the central ray stopped (unchanged from the tangent solver)
  View<RayStatus*> ray_status;
  /// Validity and reason of the beam. The beam is valid if and only if this
  /// is `LightBeamStatus::Valid`.
  View<LightBeamStatus*> beam_status;
  /// Coordinate time at the dense root on the target sphere
  View<double*> time;
  /// State $(x^1, x^2, x^3, \Pi_1, \Pi_2, \Pi_3, L)$ at the dense root
  View<double* [num_vars]> state;
  /// Eulerian energy $E_c$ of the central ray at launch
  View<double*> launch_energy;
  /// Outward Cartesian source direction $n = -\Pi / |\Pi|$
  View<double* [3]> sky_direction;
  /// $S^i{}_A = \partial n^i / \partial q^A$, indexed as `(row, i, A)`
  View<double* [3][2]> sky_jacobian;
  /// $\mathbf{A}_{Am} = \partial q^A / \partial p^m$ for pixel offsets $p^m$
  /// (right, down), indexed as `(row, A, m)`
  View<double* [2][2]> pixel_jacobian;
  /// Launch direction $\nu$ in camera rest-frame components (right, forward,
  /// up)
  View<double* [3]> launch_direction;
  /// Ordered launch axes $c_A$ in camera rest-frame components, indexed as
  /// `(row, A, k)`, with $c_1 \times c_2 = \nu$
  View<double* [2][3]> launch_axes;
  /// Signed angular determinant $\det J = n \cdot (S_1 \times S_2)$ in the
  /// oriented source basis (see `oriented_source_basis`)
  View<double*> angular_determinant;
};

/*!
 * \brief Metadata of a beam table: text and numeric entries keyed by name.
 *
 * See `trace_beams` for the keys. Both maps are written as attributes of the
 * table.
 */
struct BeamMetadata {
  /// Named string attributes including scene identity.
  std::map<std::string, std::string> text{};
  /// Named numerical configuration and partition attributes.
  std::map<std::string, double> numbers{};
};

/// Rank-local result of `trace_beams`
struct BeamFrame {
  /// Configuration and work partition of this frame.
  BeamMetadata metadata{};
  /// Owned host views in rank-local request order.
  BeamTable table{};
};

/*!
 * \brief Oriented orthonormal basis $(e_1, e_2)$ of the plane orthogonal to
 * the unit vector $n$.
 *
 * Let $b$ be the unit Cartesian axis least aligned with $n$, i.e. the one with
 * the smallest $|n^k|$, choosing the smallest index $k$ on ties. Then
 *
 * \begin{equation}
 *   e_1 = \frac{b - n (n \cdot b)}{|b - n (n \cdot b)|} \text{,} \quad
 *   e_2 = n \times e_1 \text{,}
 * \end{equation}
 *
 * so $e_1 \times e_2 = n$.
 */
std::array<std::array<double, 3>, 2> oriented_source_basis(
    const std::array<double, 3>& n);

/*!
 * \brief Angular Jacobian $J_{aA} = \sum_i e_a^i S^i{}_A$ in the oriented
 * source basis of $n$, indexed as `[a][A]`.
 *
 * `sky_jacobian` holds the columns $S_A$, indexed as `[A][i]` as in
 * `LightBeam::sky_jacobian`. Because $S_A \perp n$ and $e_1 \times e_2 = n$,
 * $\det J = n \cdot (S_1 \times S_2)$.
 */
std::array<std::array<double, 2>, 2> angular_jacobian(
    const std::array<double, 3>& n,
    const std::array<std::array<double, 3>, 2>& sky_jacobian);

/// Names of the columns of the beam table in the H5 file, in order. See
/// `trace_beams`.
std::vector<std::string> beam_table_legend();

/*!
 * \brief Identifier of the background spacetime including its parameters, or
 * `std::nullopt` if the background can't be identified that specifically.
 *
 * The label omits boosts. Use the full metadata key for reuse. Examples are
 * `KerrSchild(Mass=1,Spin=[0,0,0.5],Center=[0,0,0])` and `Minkowski`. Other
 * backgrounds, e.g. `NumericData` whose content depends on the files, give
 * `std::nullopt`.
 */
std::optional<std::string> background_identifier(
    const BackgroundSpacetime& background_spacetime);

/// Whether the metadata identify the configuration specifically enough to
/// reuse cached beams. A positive flag alone is insufficient.
bool beam_cache_reusable(const BeamMetadata& metadata);

/*!
 * \brief Canonical text that identifies the configuration of a beam table,
 * for use as a cache key.
 *
 * Lists every metadata entry as `key=value` in key order, with numbers in
 * 17 significant digits, except the entries that describe how the work was
 * split: `Rank`, `NumRanks`, `NumSamples`, `Batch` and `Batches` (the
 * latter as `read_beams` in Python reports it). So the key covers the
 * camera pose, the sampling convention, the background identifier, the epoch,
 * the escape and target radii and the solver settings. It doesn't depend on
 * anything the renderer does with the beams, e.g. the sky, and text entries
 * named `Sky` or starting with `Sky` are ignored so callers can store sky
 * information alongside without changing the key.
 *
 * The key is only safe to reuse cached beams with if
 * `beam_cache_reusable(metadata)`. The key does not cover the samples, so a
 * cache lookup must also compare the pixel offsets of each
 * (RayIndex, SampleId).
 */
std::string beam_cache_key(const BeamMetadata& metadata);

/*!
 * \brief Trace the beams of a frame on this rank and optionally write them to
 * an H5 file.
 *
 * This is opt-in and leaves `trace_frame`, its output and its H5 tables
 * unchanged. It consumes the terminal data of the tangent solver
 * (`trace_light_beams`) and does no sky or color operations.
 *
 * Samples: if `samples` is `std::nullopt`, every output pixel of the frame is
 * one sample with zero offset. Otherwise `samples` is the same global list on
 * every rank, and each rank traces the samples whose parent pixel lies in its
 * part of `partition_ranks(camera.num_rays(frame), rank, num_ranks)`. The
 * sample ID is the caller-supplied `BeamSample::sample_id` if the samples have
 * one (all or none must), and otherwise the ordinal of the sample among the
 * samples of its parent in the global list. (RayIndex, SampleId) must be
 * unique within the batch. Independently traced batches, e.g. of adaptive
 * refinement, set `batch` and supply sample IDs that don't collide with other
 * batches of the same parent pixel. The launch depends only on the parent pixel
 * and the offset, so the same physical direction gives the same launch on any
 * rank. The pixel matrix $\mathbf A$ is the nominal one of the output grid
 * evaluated at the displaced center, in units of output pixels.
 *
 * Readout at the dense root on the target sphere (see `trace_light_beams`):
 * the state $(x^1, x^2, x^3, \Pi_1, \Pi_2, \Pi_3, L)$ with $L = \ln(E/E_c)$,
 * where $E$ is the Eulerian energy, the outward source direction
 * $n = -\Pi / |\Pi|$, the angular derivative $S^i{}_A = \partial n^i /
 * \partial q^A$ for the camera angles $q^A$ along the launch axes $c_A$, and
 * $\mathbf A_{Am} = \partial q^A / \partial p^m$ for the pixel offsets $p^m$
 * (right, down). The oriented source basis is `oriented_source_basis`, and the
 * signed angular determinant is $\det J$ of `angular_jacobian`. A beam whose
 * central ray reached the target sphere but whose derivatives are unavailable
 * (e.g. `LightBeamStatus::Unavailable`) has a finite time and state and NaN
 * derivatives; a ray that failed or didn't reach the sphere has NaN time and
 * state.
 *
 * H5 output: if `output_file_name` is given, the rows are appended to the
 * `h5::Dat` subfile `Beams/Frame<frame>` with the columns of
 * `beam_table_legend()` (indices as doubles, matrices row-major) and the
 * metadata as attributes of the subfile. Use one file per rank, e.g. with the
 * rank in the file name, as for `trace_frame`; a rank without samples still
 * writes its (empty) table and metadata. The table must not exist yet, so
 * write each batch to its own files.
 *
 * Background and cache reuse: analytic backgrounds are identified
 * automatically with their parameters (`background_identifier`), and a
 * non-empty background_id is stored as BackgroundLabel alongside.
 * Kerr metadata also include BackgroundBoostX, Y and Z. Legacy Kerr
 * tables without all three fields can only be replayed. Opaque backgrounds
 * retain a descriptive label with CacheReusable zero.
 *
 * Integer table fields must be in [0, 2^53). In-memory sample IDs retain
 * their native range. Pixel offsets are continuous.
 *
 * Metadata keys:
 * - Text: `SchemaName`, `Background`, `BackgroundType`, `BackgroundLabel`
 *   (if given), `Projection`, `Units`, `CoordinateFrame`,
 *   `SamplingConvention`, `Solver`, `ArrayOrder`, `Orientation`,
 *   `LaunchBasis`, `SourceBasis`.
 * - Numbers: `SchemaVersion`, `Frame`, `Epoch`, `CameraPosition{X,Y,Z}`,
 *   `CameraVelocity{X,Y,Z}`, `CameraFourVelocity{T,X,Y,Z}`,
 *   `CameraForward{T,X,Y,Z}`, `CameraUp{T,X,Y,Z}`, `CameraRight{T,X,Y,Z}`,
 *   `ResolutionRight`, `ResolutionDown`, `CenterRays`, `OnlyUpperHalf`,
 *   `ProjectionParameter{0,1}`, `NumRays`, `IntegrationTime`,
 *   `TargetRadius`, `EscapeRadius` (NaN if none), `AbsTol`, `RelTol`,
 *   `MaxRedshift`, `LengthScale`, `StencilScale`, `MaxStencilRetries`,
 *   `PoleTolerance`, `GrazingTolerance`, `NumCrossingSamples`,
 *   `CacheReusable` (1 or 0), `Rank`, `NumRanks`, `NumSamples` (global, in
 *   this batch), `Batch`.
 *
 * \param background_spacetime_ptr Background initialized for the frame.
 * \param camera_ptr Camera updated for the selected epoch.
 * \param frame Zero-based camera epoch.
 * \param rank Zero-based partition index.
 * \param num_ranks Number of partitions, including empty partitions.
 * \param options Central solver and stopping settings.
 * \param beam_options Sphere, stencil and crossing settings.
 * \param samples Ordered launches or all parent centers when omitted.
 * \param output_file_name Optional HDF5 destination.
 * \param background_id Label of an analytic background, or the identifier of
 * any other background, e.g. `"NumericData(BBH_v3/Vol*.h5,VolumeData)"`.
 * \param batch Number of the batch of samples, e.g. the refinement level.
 */
BeamFrame trace_beams(
    gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    gsl::not_null<Camera*> camera_ptr, size_t frame, size_t rank,
    size_t num_ranks, const TraceOptions& options,
    const LightBeamOptions& beam_options,
    const std::optional<std::vector<BeamSample>>& samples = std::nullopt,
    const std::string& background_id = "",
    const std::optional<std::string>& output_file_name = std::nullopt,
    size_t batch = 0);

/*!
 * \brief The metadata that `trace_beams` writes for this configuration,
 * without tracing anything.
 *
 * Initializes the background and the camera for the frame as `trace_beams`
 * does, so the camera tetrad and the background identity are those of the
 * live objects. The partition entries are those of a single rank without
 * samples (`Rank` 0, `NumRanks` 1, `NumSamples` 0, `Batch` 0); they are not
 * part of `beam_cache_key`. Use it to check that a live configuration matches
 * saved beams before integrating.
 */
BeamMetadata beam_metadata(
    gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    gsl::not_null<Camera*> camera_ptr, size_t frame,
    const TraceOptions& options, const LightBeamOptions& beam_options,
    const std::string& background_id = "");

/// Write a beam table and its metadata to the `h5::Dat` subfile
/// `Beams/Frame<frame>` of the file (see `trace_beams`)
void write_beams(const std::string& file_name, size_t frame,
                 const BeamFrame& beams);

}  // namespace ray_tracing
