// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <optional>
#include <pup.h>
#include <variant>

#include "DataStructures/Tensor/Tensor.hpp"
#include "Options/Context.hpp"
#include "Options/String.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/RaySource.hpp"
#include "Utilities/Serialization/CharmPupable.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing {

/// A pinhole camera: rays fan out from the camera position.
struct PerspectiveProjection {
  /// Option group that names this projection in the input file
  struct Perspective {
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Pinhole camera. Rays fan out from the camera position.";
  };
  /// Horizontal and vertical fields of view in degrees.
  struct OpeningAngle {
    /// Projection under which the option is parsed.
    using group = Perspective;
    /// Value parsed from the input file for this option.
    using type = std::array<double, 2>;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Opening angles in the two screen directions in degrees, strictly "
        "between 0 and 180. "
        "First dimension is horizontal / right and second dimension is "
        "vertical / up.";
  };
  /// Constructor inputs in parser order.
  using options = tmpl::list<OpeningAngle>;
  /// Description displayed by the options parser.
  static constexpr Options::String help = Perspective::help;

  PerspectiveProjection() = default;
  /// Set both opening angles in degrees.
  explicit PerspectiveProjection(std::array<double, 2> opening_angle_in,
                                 const Options::Context& context = {});

  /// Horizontal then vertical full angle in degrees.
  std::array<double, 2> opening_angle{};

  /// Serialize or restore the object through Charm++.
  // NOLINTNEXTLINE(google-runtime-references)
  void pup(PUP::er& p);
  /// Compare both opening angles.
  bool operator==(const PerspectiveProjection& rhs) const = default;
};

/// An orthographic camera: rays are emitted in parallel from the screen.
struct OrthographicProjection {
  /// Option group that names this projection in the input file
  struct Orthographic {
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Orthographic camera. Rays are emitted parallel to each other from a "
        "screen centered on the camera position. Useful to spawn rays with "
        "specific impact parameters.";
  };
  /// Physical dimensions of the parallel screen.
  struct Extent {
    /// Projection under which the option is parsed.
    using group = Orthographic;
    /// Value parsed from the input file for this option.
    using type = std::array<double, 2>;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Positive finite width of the screen in the two screen directions. "
        "First dimension is horizontal / right and second dimension is "
        "vertical / up.";
  };
  /// Constructor inputs in parser order.
  using options = tmpl::list<Extent>;
  /// Description displayed by the options parser.
  static constexpr Options::String help = Orthographic::help;

  OrthographicProjection() = default;
  /// Set screen width and height in coordinate units.
  explicit OrthographicProjection(std::array<double, 2> extent_in,
                                  const Options::Context& context = {});

  /// Horizontal and vertical lengths in coordinate units.
  std::array<double, 2> extent{};

  /// Serialize or restore the object through Charm++.
  // NOLINTNEXTLINE(google-runtime-references)
  void pup(PUP::er& p);
  /// Compare both screen lengths.
  bool operator==(const OrthographicProjection& rhs) const = default;
};

/*!
 * \brief An equirectangular (panoramic) camera: rays fan out from the camera
 * position over a range of longitudes and latitudes in the camera frame.
 *
 * The screen coordinates $\xi, \eta \in [-1, 1]$ map linearly to the longitude
 * $\lambda = \xi \Delta\lambda / 2$ (positive to the right) and the latitude
 * $\beta = -\eta \Delta\beta / 2$ (positive up), where $\Delta\lambda$ and
 * $\Delta\beta$ are the two components of the angular extent. The camera looks
 * in the direction
 * \begin{equation}
 *   \nu = \cos\beta \, (\cos\lambda \, d + \sin\lambda \, r) + \sin\beta \, u
 *   \text{,}
 * \end{equation}
 * where $d$, $u$, and $r$ are the viewing, up, and right directions of the
 * camera tetrad. An extent of $[360, 180]$ covers the full sky around the
 * camera, with the viewing direction at the center of the image. Use
 * `CenterRays: true` for the full sky so the left and right edges, which both
 * look backwards, don't duplicate each other.
 */
struct SphericalProjection {
  /// Option group that names this projection in the input file
  struct Spherical {
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Equirectangular (panoramic) camera. Rays fan out from the camera "
        "position, uniformly spaced in longitude and latitude in the camera "
        "frame. An angular extent of [360, 180] covers the full sky.";
  };
  /// Longitude and latitude coverage in degrees.
  struct AngularExtent {
    /// Projection under which the option is parsed.
    using group = Spherical;
    /// Value parsed from the input file for this option.
    using type = std::array<double, 2>;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Range of longitudes (horizontal / right, at most 360) and latitudes "
        "(vertical / up, at most 180) in degrees, centered on the viewing "
        "direction.";
  };
  /// Constructor inputs in parser order.
  using options = tmpl::list<AngularExtent>;
  /// Description displayed by the options parser.
  static constexpr Options::String help = Spherical::help;

  SphericalProjection() = default;
  /// Require positive spans up to 360 and 180 degrees respectively.
  explicit SphericalProjection(std::array<double, 2> angular_extent_in,
                               const Options::Context& context = {});

  /// Full longitude and latitude spans in degrees.
  std::array<double, 2> angular_extent{};

  /// Serialize or restore the object through Charm++.
  // NOLINTNEXTLINE(google-runtime-references)
  void pup(PUP::er& p);
  /// Compare both angular spans.
  bool operator==(const SphericalProjection& rhs) const = default;
};

/// The projections a `Camera` supports
using CameraProjection =
    std::variant<PerspectiveProjection, OrthographicProjection,
                 SphericalProjection>;

/*!
 * \brief Outward unit direction of a pixel, an orthonormal tangent basis, and
 * the derivative of the direction per pixel step.
 *
 * All vectors are Euclidean components in an orthonormal frame, e.g. the rest
 * frame of the camera. See `screen_direction`.
 */
struct ScreenDirection {
  /// Outward unit direction $\nu$ (from the camera toward the sky)
  std::array<double, 3> direction{};
  /// Orthonormal tangents $c_1, c_2$ of the unit sphere at $\nu$, with
  /// $c_1 \times c_2 = \nu$. NaN if `degenerate_pole`.
  std::array<std::array<double, 3>, 2> tangents{};
  /// $A_{Am} = c_A \cdot \partial_m \nu$, where $\partial_m$ is the derivative
  /// with respect to the (fractional) pixel index $i_m$. Indexed as
  /// `pixel_jacobian[A][m]`. NaN if `degenerate_pole`.
  std::array<std::array<double, 2>, 2> pixel_jacobian{};
  /// True if $\nu$ is (anti-)parallel to the up direction within the pole
  /// tolerance, so the tangent basis is undefined.
  bool degenerate_pole = false;
};

/*!
 * \brief Continuous screen projection of a perspective or spherical camera at
 * fractional pixel indices, and its derivative per pixel step.
 *
 * For a grid of width and height $N_1, N_2$ (`resolution`) the pixel spacing
 * is set by $M_m = N_m$ for `center_rays` and $M_m = N_m - 1$ otherwise. Grids
 * with $M_m = 0$ are rejected. The zero-based, possibly fractional pixel index
 * $i_m$ (`pixel_index`, increasing to the right and down) maps to the screen
 * coordinate $s_m = 2 (i_m + b) / M_m - 1$, with $b = 1/2$ for `center_rays`
 * and $b = 0$ otherwise. This agrees with `Camera::screen_coordinates` at
 * integer indices.
 *
 * Given the ordered forward, right and up unit vectors $d, r, u$:
 *
 * - Perspective, with $f_m = \tan(\theta_m / 2)$ for opening angles
 *   $\theta_m$:
 *
 *   \begin{align}
 *     w &= d + s_1 f_1 r - s_2 f_2 u \text{,} \quad \nu = w / |w| \text{,} \\
 *     A_{Am} &= c_A \cdot (I - \nu \nu^T) V_m / |w| \text{,} \quad
 *     V_1 = 2 f_1 r / M_1 \text{,} \quad V_2 = -2 f_2 u / M_2 \text{.}
 *   \end{align}
 *
 * - Spherical, with angular extent $\Delta\lambda, \Delta\beta$:
 *   $\lambda = s_1 \Delta\lambda / 2$, $\beta = -s_2 \Delta\beta / 2$,
 *   $h_0 = d \cos\lambda + r \sin\lambda$, $\nu = h_0 \cos\beta + u
 *   \sin\beta$, and
 *
 *   \begin{equation}
 *     A = B \, \mathrm{diag}(\cos\beta \, \Delta\lambda / M_1,
 *       -\Delta\beta / M_2) \text{,} \quad B_{Am} = c_A \cdot b_m \text{,}
 *   \end{equation}
 *
 *   with $b_1 = -d \sin\lambda + r \cos\lambda$ and
 *   $b_2 = -h_0 \sin\beta + u \cos\beta$. For a full panorama
 *   ($\Delta\lambda = 360$ degrees) the longitude is wrapped periodically into
 *   $[-\pi, \pi]$, so $\nu(i_1 + M_1) = \nu(i_1)$.
 *
 * The tangents are $c_1 = \nu \times u / |\nu \times u|$ and
 * $c_2 = \nu \times c_1$, so $c_1 \times c_2 = \nu$. For the triad
 * orientation required below, $c_1 = r$ and $c_2 = -u$ (right and down) at the
 * screen center. Where $|\nu \times u|$ is below `pole_tolerance` the result is
 * flagged as a degenerate pole.
 *
 * The triad must be orthonormal with $r \times u = -d$ in the components it is
 * given in, which is the orientation of the `Camera` tetrad (see
 * `Camera::rest_frame_forward`). Orthographic projections have no angular
 * beam and are rejected with an error.
 */
ScreenDirection screen_direction(
    const CameraProjection& projection, const std::array<size_t, 2>& resolution,
    bool center_rays, const std::array<double, 2>& pixel_index,
    const std::array<double, 3>& forward, const std::array<double, 3>& right,
    const std::array<double, 3>& up, double pole_tolerance = 1.e-10);

/*!
 * \brief A camera that emits rays ("takes pictures") at periodic frames in
 * time.
 *
 * The camera can step through frames in time, emitting rays at each frame.
 * At each frame, it initializes a tetrad at its position using the Gram-Schmidt
 * procedure and then emits rays through a rectangular screen with the given
 * resolution (see Sec. II.B of \cite Bohn:2014xxa). The tetrad is built from
 * the vectors $(1, v^i)$, $(0, d^i)$, and $(0, u^i)$, in this order, where
 * $v^i = dx^i/dt$ is the coordinate velocity of the camera (`Velocity`),
 * $d^i$ points from the camera to the focus, and $u^i$ is the up direction.
 * So the camera has four-velocity $u^a \propto (1, v^i)$, and $v^i = 0$ is a
 * camera that is static with respect to the coordinates. The viewing and up
 * directions are those of the coordinate vectors as seen in the rest frame of
 * the camera. A moving camera sees the sky aberrated toward its direction of
 * motion and Doppler shifted. The velocity must make $(1, v^i)$ timelike at
 * the camera position, e.g. $v^i = -\beta^i$ for the normal (Eulerian)
 * observer. The camera does not move between frames.
 *
 * The `Projection` determines how rays are emitted from the screen. Choose it
 * by name in the input file, e.g.:
 *
 * \code{.yaml}
 * Projection:
 *   Perspective:
 *     OpeningAngle: [60, 40]
 * \endcode
 *
 * - `Perspective`: A pinhole camera. All rays are emitted from the
 *   camera position and fan out over the opening angles.
 * - `Orthographic`: All rays are emitted in parallel along the viewing
 *   direction from a screen of the given extent centered on the camera
 *   position. The screen is spanned by the spatial part of the tetrad, and the
 *   observer and viewing direction are reorthonormalized in the local
 *   metric at each launch. This is a coordinate convention for comparing
 *   directions, not parallel transport. This projection is useful to
 *   spawn rays with specific impact parameters.
 * - `Spherical`: An equirectangular camera. All rays are emitted from the
 *   camera position, uniformly spaced in longitude and latitude in the camera
 *   frame (see `SphericalProjection`). An angular extent of [360, 180] images
 *   the full sky around the camera.
 *
 * The momentum of each ray is normalized as $\Pi_i = p_i / (\alpha p^0)$
 * (see `Tags::Momentum`), as required by `gr::geodesic_equation`.
 */
class Camera : public RaySource {
 public:
  /// Description displayed by the options parser.
  static constexpr Options::String help = "A camera that emits rays.";

  /// Fixed spatial coordinates of the observer.
  struct Position {
    /// Value parsed from the input file for this option.
    using type = std::array<double, 3>;
    /// Description displayed by the options parser.
    static constexpr Options::String help = "Position of the camera.";
  };

  /// Spatial point defining the forward direction.
  struct Focus {
    /// Value parsed from the input file for this option.
    using type = std::array<double, 3>;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Focus point that the camera is looking at.";
  };

  /// Seed direction for the upward screen axis.
  struct Up {
    /// Value parsed from the input file for this option.
    using type = std::array<double, 3>;
    /// Description displayed by the options parser.
    static constexpr Options::String help = "Up direction of the camera.";
  };

  /// Mapping from pixels to initial rays.
  struct Projection {
    /// Value parsed from the input file for this option.
    using type = CameraProjection;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "How rays are emitted from the screen. Specify 'Perspective' for a "
        "pinhole camera, 'Orthographic' for parallel rays, or 'Spherical' for "
        "an equirectangular (panoramic) camera.";
  };

  /// Pixel counts across and down the full screen.
  struct Resolution {
    /// Value parsed from the input file for this option.
    using type = std::array<size_t, 2>;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Number of rays in the two screen directions. "
        "First dimension is horizontal / right and second dimension is "
        "vertical / up.";
  };

  /// Sample pixel centers when true and include edges otherwise.
  struct CenterRays {
    /// Value parsed from the input file for this option.
    using type = bool;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "If true, rays are emitted in the center of each pixel. If false, rays "
        "are distributed from one edge of the screen to the other.";
  };

  /// Coordinate time at frame zero.
  struct StartTime {
    /// Value parsed from the input file for this option.
    using type = double;
    /// Description displayed by the options parser.
    static constexpr Options::String help = "Time of the first frame.";
  };

  /// Signed coordinate time between frames.
  struct Interval {
    /// Value parsed from the input file for this option.
    using type = double;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Time interval between frames. Can be negative to traverse frames "
        "backwards in time.";
  };

  /// Number of camera epochs.
  struct NumFrames {
    /// Value parsed from the input file for this option.
    using type = size_t;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Number of frames. Frames are rendered at times StartTime + n * "
        "Interval for n in [0, NumFrames).";
  };

  /// Maximum coordinate duration of a backward trace.
  struct IntegrationTime {
    /// Value parsed from the input file for this option.
    using type = double;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Maximum time to integrate the geodesics";
  };

  /// Restrict launches to the upper half of the screen.
  struct OnlyUpperHalf {
    /// Value parsed from the input file for this option.
    using type = bool;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Due to symmetry, only emit rays in the upper half of the camera";
  };

  /// Timelike observer velocity in coordinates, held fixed across frames.
  struct Velocity {
    /// Value parsed from the input file for this option.
    using type = std::array<double, 3>;
    /// Description displayed by the options parser.
    static constexpr Options::String help =
        "Coordinate velocity dx^i/dt of the camera, so its four-velocity is "
        "proportional to (1, Velocity). Use [0, 0, 0] for a camera that is "
        "static with respect to the coordinates. Must be timelike at the "
        "camera position. The camera does not move between frames.";
  };

  /// Constructor inputs in parser order.
  using options = tmpl::list<Position, Focus, Up, Projection, Resolution,
                             CenterRays, StartTime, Interval, NumFrames,
                             IntegrationTime, OnlyUpperHalf, Velocity>;

  Camera() = default;
  /// Copy the camera configuration and frame state.
  Camera(const Camera& /*rhs*/) = default;
  /// Replace the destination with a copy of the camera configuration and
  /// frame state.
  Camera& operator=(const Camera& /*rhs*/) = default;
  /// Move the camera configuration and frame state into a new object.
  Camera(Camera&& /*rhs*/) = default;
  /// Move the camera configuration and frame state into the destination.
  Camera& operator=(Camera&& /*rhs*/) = default;
  ~Camera() override = default;

  /// Store the camera settings. Initialize each frame in its background
  /// before borrowing tetrad vectors or launching rays.
  Camera(std::array<double, 3> position, std::array<double, 3> focus,
         std::array<double, 3> up, Projection::type projection,
         std::array<size_t, 2> resolution, bool center_rays, double start_time,
         double interval, size_t num_frames, double integration_time,
         bool only_upper_half = false,
         std::array<double, 3> velocity = {{0.0, 0.0, 0.0}});

  /// Copy one event. Only frames resolving exactly to its epoch may launch.
  /// The optional schedule permits selection by a nonzero frame index.
  static Camera from_observer(const ObserverState& state,
                              Projection::type projection,
                              std::array<size_t, 2> resolution,
                              bool center_rays, double integration_time,
                              bool only_upper_half = false,
                              std::optional<double> start_time = std::nullopt,
                              double interval = 0., size_t num_frames = 1);

  /// Return an owning copy after successful initialization.
  ObserverState observer_state() const;
  /// Whether orientation was supplied directly.
  bool has_supplied_observer() const { return supplied_epoch_.has_value(); }

  /// Borrow the fixed spatial position.
  const auto& position() const { return position_; }
  /// Borrow the three coordinate velocities dx/dt.
  const auto& velocity() const { return velocity_; }
  /// Borrow the normalized observer four-velocity for this frame.
  const auto& four_velocity() const { return four_velocity_; }
  /// Borrow the forward tetrad vector for this frame.
  const auto& direction() const { return direction_; }
  /// Borrow the upward tetrad vector for this frame.
  const auto& up() const { return up_; }
  /// Borrow the rightward tetrad vector for this frame.
  const auto& right() const { return right_; }
  /// Borrow the configured pixel projection.
  const auto& projection() const { return projection_; }
  /// Borrow the full screen width and height in pixels.
  const auto& resolution() const { return resolution_; }
  /// Whether integer indices select pixel centers.
  bool center_rays() const { return center_rays_; }
  /// Coordinate time of frame zero.
  double start_time() const { return start_time_; }
  /// Signed coordinate interval between successive frames.
  double interval() const { return interval_; }
  /// Maximum integration duration in coordinate time.
  double integration_time() const { return integration_time_; }
  /// Whether lower-half launches are omitted.
  bool only_upper_half() const { return only_upper_half_; }
  /// Coordinate time of the initialized frame.
  double time() const { return time_; }

  /// \cond
  explicit Camera(CkMigrateMessage* msg);
  using PUP::able::register_constructor;
  WRAPPED_PUPable_decl_template(Camera);
  /// \endcond

  std::unique_ptr<RaySource> get_clone() const override;

  size_t num_frames() const override { return num_frames_; }

  size_t num_rays(size_t frame) const override;

  std::array<double, 2> time_bounds(size_t frame) const override;

  void initialize(size_t frame,
                  const BackgroundSpacetime& background_spacetime) override;

  /*!
   * \brief Screen coordinates $\{\xi,\eta\} \in \[0,1\]^2$ of the ray. The
   * origin (0,0) is at the top-left of the screen, as is standard in computer
   * graphics.
   */
  std::array<double, 2> screen_coordinates(size_t ray_index) const;

  /// \name Camera rest-frame components
  /// Euclidean components of spatial vectors in the rest frame of the camera
  /// are ordered (right, forward, up). This triad is right-handed in the
  /// orientation of the spacetime, i.e. right $\times$ up = -forward, because
  /// `right()` is the cross product of the four-velocity, `direction()` and
  /// `up()`.
  /// @{

  /// Unit vector along increasing horizontal index.
  static constexpr std::array<double, 3> rest_frame_right{{1.0, 0.0, 0.0}};
  /// Unit vector pointing toward the focus.
  static constexpr std::array<double, 3> rest_frame_forward{{0.0, 1.0, 0.0}};
  /// Unit vector toward the top of the screen.
  static constexpr std::array<double, 3> rest_frame_up{{0.0, 0.0, 1.0}};
  /// @}

  /*!
   * \brief Continuous screen projection at the (possibly fractional) pixel
   * index, in camera rest-frame components.
   *
   * See `ray_tracing::screen_direction`. At integer pixel indices the
   * direction is the one the camera emits the corresponding ray in (see
   * `launch_momentum`). Errors for the orthographic projection. Requires the
   * camera to be initialized.
   */
  ScreenDirection screen_direction(const std::array<double, 2>& pixel_index,
                                   double pole_tolerance = 1.e-10) const;

  /// Lift a spatial vector in camera rest-frame components to a spacetime
  /// vector through the tetrad of the current frame.
  tnsr::A<double, 3> lift(const std::array<double, 3>& rest_frame_vector) const;

  /*!
   * \brief Momentum $\Pi_i = g_{i\mu} k^\mu / (\alpha k^0)$ of a ray launched
   * at the camera with outward unit direction $\nu$ (camera rest-frame
   * components).
   *
   * The future-directed null momentum is $k = u - \nu$ with $\nu$ lifted
   * through the tetrad, so the camera measures unit energy. Rays are traced
   * backward in time, so they move outward along $\nu$.
   */
  tnsr::i<double, 3> launch_momentum(
      const std::array<double, 3>& rest_frame_direction) const;

  /// Energy $E_c = \alpha k^0$ that the normal observer measures for the ray
  /// with momentum `launch_momentum(rest_frame_direction)`, relative to the
  /// unit energy measured by the camera.
  double launch_energy(const std::array<double, 3>& rest_frame_direction) const;

  /*!
   * \brief Variation $Q_i = \delta \Pi_i$ of the launch momentum when the
   * outward direction $\nu$ rotates toward the tangent $c$ (camera rest-frame
   * components), i.e. $\delta \nu = c$ with $c \perp \nu$.
   *
   * With $k = u - \nu$ and both vectors lifted through the tetrad,
   * $\delta k = -c$, so
   *
   * \begin{align}
   *   c_i &= g_{i\mu} c^\mu = \gamma_{ij} (c^j + \beta^j c^0) \text{,} \\
   *   Q_i &= (-c_i + \Pi_i \alpha c^0) / E \text{,}
   * \end{align}
   *
   * where $\Pi_i$ is `launch_momentum(rest_frame_direction)` and
   * $E = \alpha k^0$ is `launch_energy(rest_frame_direction)`. The camera
   * measures unit energy for every direction, so the variation of
   * $\ln(E / E_c)$ vanishes at launch.
   */
  tnsr::i<double, 3> launch_variation(
      const std::array<double, 3>& rest_frame_direction,
      const std::array<double, 3>& rest_frame_tangent) const;

  tuples::tagged_tuple_from_typelist<tags> operator()(
      size_t ray_index,
      const BackgroundSpacetime& background_spacetime) const override;

  /// Serialize or restore the object through Charm++.
  // NOLINTNEXTLINE(google-runtime-references)
  void pup(PUP::er& p) override;

  /// Compare camera configuration and frame state.
  friend bool operator==(const Camera& lhs, const Camera& rhs);

 private:
  // Momentum variable Pi_i for a ray that arrives at the camera from the
  // spatial direction `view_direction` (a unit vector orthogonal to the
  // four-velocity of the camera)
  tnsr::i<double, 3> momentum(const tnsr::A<double, 3>& view_direction) const;

  tnsr::I<double, 3> position_{};
  // Coordinate velocity dx^i/dt of the camera
  std::array<double, 3> velocity_{};
  // Viewing and up directions in coordinate space, from which the tetrad is
  // constructed in each frame
  tnsr::A<double, 3> coordinate_direction_{};
  tnsr::A<double, 3> coordinate_up_{};
  // Tetrad at the camera position, constructed in `initialize`
  tnsr::A<double, 3> four_velocity_{};
  tnsr::A<double, 3> direction_{};
  tnsr::A<double, 3> up_{};
  tnsr::A<double, 3> right_{};
  Projection::type projection_{};
  std::array<size_t, 2> resolution_{};
  bool center_rays_{false};
  double start_time_{};
  double interval_{};
  size_t num_frames_{};
  double integration_time_{};
  bool only_upper_half_{false};
  // State
  double time_{};
  tnsr::aa<double, 3> spacetime_metric_{};
  double lapse_{};
  std::optional<double> supplied_epoch_{};
  friend class CameraSequence;
  // Present only on a single event resolved from an indexed sequence.
  std::optional<size_t> sequence_frame_{};
  bool initialized_{false};
  void require_initialized() const;
  void validate_projection() const;
};

/// Whether camera configuration or frame state differs.
bool operator!=(const Camera& lhs, const Camera& rhs);

}  // namespace ray_tracing
