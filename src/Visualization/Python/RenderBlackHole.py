# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Render a Kerr black hole in front of a textured sky with the ray tracer.

Rays are traced backwards in time from a static camera through the analytic
Kerr-Schild spacetime with `spectre.RayTracer`. Captured rays are black.
Escaped rays are colored by a sky texture at infinity, in the direction the
light came from. All other rays (time limit reached, failed) are mid-gray.
"""

import logging
import os
import time
from dataclasses import dataclass, replace
from typing import Optional, Sequence, Tuple

import click
import numpy as np
from matplotlib.colors import hsv_to_rgb

try:
    import spectre.RayTracer as ray_tracer
except ImportError:
    # The ray tracer is only built with Kokkos (SPECTRE_KOKKOS=ON)
    ray_tracer = None

logger = logging.getLogger(__name__)

PROJECTIONS = ["perspective", "spherical"]
# Observers whose velocity is computed from the black hole and camera position
OBSERVERS = ["zamo", "equatorial-orbit", "retrograde-equatorial-orbit"]


def _require_ray_tracer():
    if ray_tracer is None:
        raise ImportError(
            "The module 'spectre.RayTracer' is not available. It is built "
            "only when SpECTRE is configured with Kokkos (SPECTRE_KOKKOS=ON). "
            "Build the 'PyRayTracer' target."
        )


@dataclass(frozen=True)
class CameraSetup:
    """A camera at radius r and inclination i that looks at the origin.

    The camera sits at the Boyer-Lindquist radius r = `distance` and polar
    angle theta = i (`inclination`) of a Kerr black hole with spin parameter
    a = chi M (`spin_parameter`) along z, in the plane y = 0. Kerr-Schild and
    Boyer-Lindquist coordinates share r and theta, and the Cartesian
    Kerr-Schild coordinates of `gr::Solutions::KerrSchild` are
    x + i y = (r + i a) sin(theta) e^(i phi), z = r cos(theta), so the camera
    is at the Cartesian position (sqrt(r^2 + a^2) sin(i), 0, r cos(i)). Its
    coordinate distance from the origin is sqrt(r^2 + a^2 sin^2(i)), which is
    r for zero spin or on the spin axis. Its `up` direction is perpendicular
    to the viewing direction and tilted toward +z, so the spin axis points up
    in the image, and `right = direction x up` as in `ray_tracing::Camera`.
    The camera moves with the coordinate velocity `velocity` = dx^i/dt, so
    its four-velocity is proportional to (1, velocity). Zero velocity is a
    camera at rest in the coordinates.

    Attributes:
      distance: Boyer-Lindquist (= Kerr-Schild) radius r of the camera.
      inclination: Boyer-Lindquist polar angle i of the camera in degrees.
      resolution: Number of rays (nx, ny) across the screen.
      projection: 'perspective' (pinhole camera with horizontal field of view
        'fov') or 'spherical' (equirectangular panorama covering
        'angular_extent').
      fov: Horizontal field of view of the perspective camera in degrees,
        0 < fov < 180. The vertical field of view follows from the aspect
        ratio so pixels are square.
      angular_extent: Longitudes and latitudes covered by the spherical
        camera in degrees, at most (360, 180).
      velocity: Coordinate velocity of the camera.
      spin_parameter: Spin parameter a = chi M of the black hole, which
        relates r to the Cartesian position. `render_black_hole` sets it
        from the mass and spin.
    """

    distance: float
    inclination: float
    resolution: Tuple[int, int]
    projection: str = "perspective"
    fov: float = 30.0
    angular_extent: Tuple[float, float] = (360.0, 180.0)
    velocity: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    spin_parameter: float = 0.0

    def opening_angles(self) -> Tuple[float, float]:
        """Horizontal and vertical field of view of the perspective camera.

        The perspective camera maps tan(angle) linearly onto the screen, so
        square pixels need tan(fov_y / 2) = tan(fov_x / 2) * ny / nx.
        """
        nx, ny = self.resolution
        tan_half_fov_x = np.tan(np.radians(self.fov) / 2.0)
        fov_y = 2.0 * np.degrees(np.arctan(tan_half_fov_x * ny / nx))
        return (self.fov, fov_y)

    def geometry(self):
        """Position and the (coordinate) direction, up, and right vectors."""
        inclination = np.radians(self.inclination)
        position = np.array(
            [
                np.hypot(self.distance, self.spin_parameter)
                * np.sin(inclination),
                0.0,
                self.distance * np.cos(inclination),
            ]
        )
        direction = -position / np.linalg.norm(position)
        # Polar angle of the Cartesian position, which differs from the
        # Boyer-Lindquist inclination for nonzero spin off the axis and the
        # equatorial plane
        polar_angle = np.arctan2(position[0], position[2])
        up = np.array([-np.cos(polar_angle), 0.0, np.sin(polar_angle)])
        right = np.cross(direction, up)
        return position, direction, up, right

    def screen_coordinates(self):
        """Screen coordinates (xi, eta) in [-1, 1] at the ray positions.

        Rays are ordered i = ix + nx * iy, starting top-left, at pixel centers.
        Eta points down, as in `ray_tracing::Camera` with `CenterRays`.
        """
        nx, ny = self.resolution
        iy, ix = np.divmod(np.arange(nx * ny), nx)
        xi = 2.0 * (ix + 0.5) / nx - 1.0
        eta = 2.0 * (iy + 0.5) / ny - 1.0
        return xi, eta

    def camera_frame_directions(self):
        """Direction each ray looks along in the camera frame (N x 3).

        Components along the camera's (direction, right, up) vectors, as in
        `ray_tracing::Camera`:
        - perspective: ~ (1, xi tan(fov_x/2), -eta tan(fov_y/2)), normalized,
        - spherical: longitude lam = xi LON/2, latitude beta = -eta LAT/2, and
          (cos(beta) cos(lam), cos(beta) sin(lam), sin(beta)).
        """
        xi, eta = self.screen_coordinates()
        if self.projection == "spherical":
            half_extent = np.radians(self.angular_extent) / 2.0
            lam = xi * half_extent[0]
            beta = -eta * half_extent[1]
            return np.stack(
                [
                    np.cos(beta) * np.cos(lam),
                    np.cos(beta) * np.sin(lam),
                    np.sin(beta),
                ],
                axis=-1,
            )
        tan_half_fov = np.tan(np.radians(self.opening_angles()) / 2.0)
        components = np.stack(
            [
                np.ones_like(xi),
                xi * tan_half_fov[0],
                -eta * tan_half_fov[1],
            ],
            axis=-1,
        )
        return components / np.linalg.norm(components, axis=1)[:, None]

    def flat_space_tetrad(self):
        """The camera tetrad (u, direction, up, right) in flat spacetime.

        Four-vectors (t, x, y, z) from Gram-Schmidt orthonormalization of
        (1, velocity), (0, direction), (0, up), and (0, direction x up) with
        respect to the Minkowski metric, as in `ray_tracing::Camera`. For zero
        velocity it is the coordinate frame of `geometry`.
        """
        _, direction, up, right = self.geometry()
        minkowski = np.diag([-1.0, 1.0, 1.0, 1.0])
        tetrad = []
        for vector in [
            np.array([1.0, *self.velocity]),
            np.array([0.0, *direction]),
            np.array([0.0, *up]),
            np.array([0.0, *right]),
        ]:
            for basis_vector in tetrad:
                vector = vector - (
                    (vector @ minkowski @ basis_vector)
                    / (basis_vector @ minkowski @ basis_vector)
                    * basis_vector
                )
            tetrad.append(vector / np.sqrt(abs(vector @ minkowski @ vector)))
        return tetrad

    def flat_space_view_directions(self):
        """Sky direction seen by each ray in flat space (N x 3 unit vectors).

        This is what the ray tracer finds without the black hole: rays are
        straight, so each ray sees the sky in the direction the light comes
        from in the coordinate frame. In the camera frame the ray looks along
        the spatial unit vector nu (`camera_frame_directions`) and has
        four-momentum p = u - nu, as in `ray_tracing::Camera`. The light comes
        from -p^i / p^t. For a moving camera this includes the aberration of
        the sky toward the direction of motion; for zero velocity it is nu.
        """
        four_velocity, direction, up, right = self.flat_space_tetrad()
        components = self.camera_frame_directions()
        nu = (
            components[:, 0:1] * direction[None, :]
            + components[:, 1:2] * right[None, :]
            + components[:, 2:3] * up[None, :]
        )
        p = four_velocity[None, :] - nu
        sky_direction = -p[:, 1:] / p[:, 0:1]
        return sky_direction / np.linalg.norm(sky_direction, axis=1)[:, None]

    def make_camera(self, integration_time: float):
        """The `spectre.RayTracer.Camera` for one frame at t = 0."""
        _require_ray_tracer()
        if self.projection == "spherical":
            projection = ray_tracer.SphericalProjection(
                angular_extent=list(self.angular_extent)
            )
        else:
            projection = ray_tracer.PerspectiveProjection(
                opening_angle=list(self.opening_angles())
            )
        position, _, up, _ = self.geometry()
        return ray_tracer.Camera(
            position=list(position),
            focus=[0.0, 0.0, 0.0],
            up=list(up),
            projection=projection,
            resolution=list(self.resolution),
            center_rays=True,
            start_time=0.0,
            interval=0.0,
            num_frames=1,
            integration_time=integration_time,
            velocity=list(self.velocity),
        )


# Sky texture: "paint swatches", tiles of 22.5 x 22.5 degrees (8 in theta, 16
# in phi), each with its own color, separated by white borders. The borders of
# constant theta (horizontal in the sky map) have a black dashed line along
# their middle
GRID_NUM_THETA = 8
GRID_NUM_PHI = 16
GRID_BORDER_WIDTH = 0.1  # full width of the border between tiles, per tile
GRID_BORDER_COLOR = 1.0  # gray level (1 = white)
GRID_LINE_WIDTH = 0.025  # width of the dashed line, fraction of a tile
GRID_LINE_COLOR = 0.0  # gray level (0 = black)
GRID_DASHES_PER_TILE = 6  # dashes along each horizontal tile edge
GRID_DASH_FRACTION = 0.6  # fraction of each dash period that is drawn


def _grid_tile_colors():
    """RGB colors of the tiles, shape (GRID_NUM_THETA, GRID_NUM_PHI, 3).

    Hue goes once around the color wheel with phi (green at phi = 0, then
    yellow, red, magenta, purple, blue, teal). Tiles near theta = 0 are
    saturated, tiles near theta = 180 deg are grayish. A fixed random jitter
    makes neighboring tiles distinguishable.
    """
    rng = np.random.default_rng(seed=1)
    jitter = rng.uniform(-1.0, 1.0, size=(3, GRID_NUM_THETA, GRID_NUM_PHI))
    theta_frac = (np.arange(GRID_NUM_THETA) + 0.5) / GRID_NUM_THETA
    phi_frac = (np.arange(GRID_NUM_PHI) + 0.5) / GRID_NUM_PHI
    hue = (0.27 - phi_frac[None, :] + 0.025 * jitter[0]) % 1.0
    saturation = np.clip(
        0.85 - 0.65 * theta_frac[:, None] + 0.1 * jitter[1], 0.05, 1.0
    )
    value = np.clip(0.42 + 0.1 * jitter[2], 0.0, 1.0)
    hsv = np.stack(np.broadcast_arrays(hue, saturation, value), axis=-1)
    return hsv_to_rgb(hsv)


GRID_TILE_COLORS = _grid_tile_colors()


def sky_colors_from_angles(theta, phi):
    """RGB color of the sky at polar angle theta in [0, pi] and azimuth phi."""
    # Position in units of tiles
    t = theta / np.pi * GRID_NUM_THETA
    p = (phi % (2.0 * np.pi)) / (2.0 * np.pi) * GRID_NUM_PHI
    i_theta = np.clip(np.floor(t).astype(int), 0, GRID_NUM_THETA - 1)
    i_phi = np.floor(p).astype(int) % GRID_NUM_PHI
    colors = GRID_TILE_COLORS[i_theta, i_phi]
    # Distance to the nearest tile edge of constant theta or phi, in tiles
    frac_t = t - np.floor(t)
    frac_p = p - np.floor(p)
    dist_theta_edge = np.minimum(frac_t, 1.0 - frac_t)
    dist_phi_edge = np.minimum(frac_p, 1.0 - frac_p)
    # White borders around the tiles
    in_border = (dist_theta_edge < GRID_BORDER_WIDTH / 2.0) | (
        dist_phi_edge < GRID_BORDER_WIDTH / 2.0
    )
    colors = np.where(in_border[..., None], GRID_BORDER_COLOR, colors)
    # Black dashed lines along the middle of the borders of constant theta
    # only (horizontal in the sky map), dashed along phi. The borders of
    # constant phi stay plain white.
    dash_along_phi = (p * GRID_DASHES_PER_TILE) % 1.0 < GRID_DASH_FRACTION
    on_line = (dist_theta_edge < GRID_LINE_WIDTH / 2.0) & dash_along_phi
    return np.where(on_line[..., None], GRID_LINE_COLOR, colors)


def sky_colors(directions):
    """Sky color in the given directions (N x 3, need not be normalized).

    The sky is infinitely far away, so only the direction matters.
    """
    norm = np.linalg.norm(directions, axis=1)
    theta = np.arccos(np.clip(directions[:, 2] / norm, -1.0, 1.0))
    phi = np.arctan2(directions[:, 1], directions[:, 0])
    return sky_colors_from_angles(theta, phi)


def render_sky_map(width: int = 1024):
    """Equirectangular map of the sky texture, theta = 0 at the bottom."""
    height = width // 2
    phi = (np.arange(width) + 0.5) / width * 2.0 * np.pi
    theta = np.pi - (np.arange(height) + 0.5) / height * np.pi
    theta, phi = np.meshgrid(theta, phi, indexing="ij")
    return sky_colors_from_angles(theta, phi)


def render_rays(results, statuses, resolution):
    """Image of the traced rays, shape (ny, nx, 3).

    Captured rays are black, escaped rays show the sky, others are mid-gray.
    Forward in time the photon moves along dx/dt = alpha Pi^i - beta^i, which
    far from the black hole is ~Pi, so the light came from the direction -Pi.
    Using the direction of travel instead of the position where the ray
    stopped avoids rings from the integrator's step size: a ray stops anywhere
    within one step beyond the escape radius. The bending that remains beyond
    the escape radius R is ~M/R.
    """
    _require_ray_tracer()
    nx, ny = resolution
    colors = np.full((len(statuses), 3), 0.5)
    captured = statuses == int(ray_tracer.RayStatus.Captured)
    escaped = statuses == int(ray_tracer.RayStatus.Escaped)
    colors[captured] = 0.0
    colors[escaped] = sky_colors(-results[escaped, 3:6])
    return colors.reshape(ny, nx, 3)


def render_flat(camera: CameraSetup):
    """Image of the sky as the camera sees it without the black hole."""
    nx, ny = camera.resolution
    return sky_colors(camera.flat_space_view_directions()).reshape(ny, nx, 3)


def downsample(image, factor: int):
    """Average blocks of factor x factor pixels (box filter)."""
    ny, nx, channels = image.shape
    return image.reshape(
        ny // factor, factor, nx // factor, factor, channels
    ).mean(axis=(1, 3))


def equatorial_orbit_velocity(
    mass: float, spin: float, position: Sequence[float], prograde: bool = True
):
    """Coordinate velocity of a circular equatorial geodesic orbit.

    For a Kerr black hole of mass M at the origin with dimensionless spin
    chi along the z axis, in the Cartesian Kerr-Schild coordinates of
    `gr::Solutions::KerrSchild`. The orbit passes through `position`, which
    must lie in the equatorial plane z = 0. There, the Boyer-Lindquist radius
    r satisfies x^2 + y^2 = r^2 + a^2 with a = chi M.

    A circular equatorial geodesic has the angular velocity (Bardeen, Press &
    Teukolsky 1972)

        Omega = s sqrt(M) / (r^(3/2) + s a sqrt(M)),

    where s = +1 for an orbit counterclockwise about +z and s = -1 for one
    clockwise. Kerr-Schild and Boyer-Lindquist time and azimuth differ only by
    functions of r, so Omega = dphi/dt is the same in both. The Kerr-Schild
    metric is invariant under rotations about z, so the orbit is a rigid
    rotation of (x, y) and the coordinate velocity is
    dx^i/dt = Omega (-y, x, 0).

    The orbit is timelike only outside the circular photon orbit, i.e. if
    r^(3/2) - 3 M sqrt(r) + 2 s a sqrt(M) > 0. Between the photon orbit and
    the innermost stable circular orbit it exists but is unstable, which
    doesn't matter for a snapshot of the camera.

    Arguments:
      mass: Mass M of the black hole.
      spin: Dimensionless spin chi along z, |chi| < 1.
      position: Coordinates (x, y, z) of the observer, with z = 0.
      prograde: Orbit in the same sense as the black hole spins (s = sign of
        chi) or the opposite sense. For zero spin, prograde is
        counterclockwise about +z.

    Returns: The coordinate velocity (vx, vy, vz) = Omega (-y, x, 0).
    """
    x, y, z = position
    cylindrical_radius = np.hypot(x, y)
    if abs(z) > 1e-10 * max(cylindrical_radius, mass):
        raise ValueError(
            "An equatorial orbit needs a position in the equatorial plane"
            f" z = 0, but the position is {tuple(position)}. Use an"
            " inclination of 90 degrees."
        )
    a = spin * mass
    if cylindrical_radius <= abs(a):
        raise ValueError(
            f"The position {tuple(position)} is inside the ring singularity"
            f" of radius |a| = {abs(a):g}."
        )
    r = np.sqrt(cylindrical_radius**2 - a**2)
    sense = (1.0 if spin >= 0.0 else -1.0) * (1.0 if prograde else -1.0)
    if r**1.5 - 3.0 * mass * np.sqrt(r) + 2.0 * sense * a * np.sqrt(mass) <= 0:
        raise ValueError(
            "There is no timelike circular orbit at Boyer-Lindquist radius"
            f" r = {r:g} ({r / mass:g} M): it is inside the"
            f" {'prograde' if prograde else 'retrograde'} circular photon"
            " orbit."
        )
    omega = sense * np.sqrt(mass) / (r**1.5 + sense * a * np.sqrt(mass))
    return (-omega * y, omega * x, 0.0)


def zamo_velocity(mass: float, spin: float, position: Sequence[float]):
    """Coordinate velocity of the zero-angular-momentum observer (ZAMO).

    The ZAMO (Bardeen, Press & Teukolsky 1972), also called the fiducial
    observer (FIDO) of Boyer-Lindquist slices, has a four-velocity orthogonal
    to the surfaces of constant Boyer-Lindquist time. It stays at fixed
    Boyer-Lindquist r and theta and is dragged around the spin axis with the
    angular velocity

        omega = dphi/dt = 2 M a r / A,
        A = (r^2 + a^2)^2 - a^2 Delta sin^2(theta),  Delta = r^2 - 2 M r + a^2,

    for a Kerr black hole of mass M at the origin with dimensionless spin chi
    along z, a = chi M. In the Cartesian Kerr-Schild coordinates of
    `gr::Solutions::KerrSchild`, r is the Boyer-Lindquist radius,
    r^2 = (rho^2 - a^2) / 2 + sqrt((rho^2 - a^2)^2 / 4 + a^2 z^2) for
    rho^2 = x^2 + y^2 + z^2, and cos(theta) = z / r. Kerr-Schild and
    Boyer-Lindquist time and azimuth differ only by functions of r, which is
    constant for the ZAMO, so omega is also dphi/dt in Kerr-Schild
    coordinates. The metric is invariant under rotations about z, so the
    coordinate velocity is

        dx^i/dt = omega (-y, x, 0).

    The ZAMO has zero angular momentum, u_phi = 0, and exists only outside the
    horizon r_+ = M + sqrt(M^2 - a^2), where it needs a diverging thrust to
    hover. For zero spin it is the static observer.

    Arguments:
      mass: Mass M of the black hole.
      spin: Dimensionless spin chi along z, |chi| < 1.
      position: Coordinates (x, y, z) of the observer.

    Returns: The coordinate velocity (vx, vy, vz) = omega (-y, x, 0).
    """
    a = spin * mass
    x, y, z = position
    radius_squared = x**2 + y**2 + z**2
    r_squared = 0.5 * (radius_squared - a**2) + np.sqrt(
        0.25 * (radius_squared - a**2) ** 2 + a**2 * z**2
    )
    r = np.sqrt(r_squared)
    horizon_radius = mass + np.sqrt(mass**2 - a**2)
    if r <= horizon_radius:
        raise ValueError(
            "The ZAMO exists only outside the horizon r_+ ="
            f" {horizon_radius:g}, but the position {tuple(position)} has"
            f" Boyer-Lindquist radius r = {r:g}."
        )
    sin_theta_squared = 1.0 - z**2 / r_squared
    delta = r_squared - 2.0 * mass * r + a**2
    big_a = (r_squared + a**2) ** 2 - a**2 * delta * sin_theta_squared
    omega = 2.0 * mass * a * r / big_a
    return (-omega * y, omega * x, 0.0)


def _fmt(vector):
    # Adding 0.0 turns -0.0 into 0.0
    return "(" + ", ".join(f"{x + 0.0:.6g}" for x in vector) + ")"


def render_black_hole(
    mass: float,
    spin: float,
    camera: CameraSetup,
    integration_time: float = 500.0,
    escape_radius: float = 100.0,
    supersample: int = 1,
    num_threads: Optional[int] = None,
    h5_file: Optional[str] = None,
):
    """Trace the rays of the camera and render the images.

    Arguments:
      mass: Mass M of the Kerr black hole at the origin.
      spin: Dimensionless spin along the z axis, |spin| < 1.
      camera: The camera. Its resolution is that of the output images; the
        rays are traced on a grid 'supersample' times finer in each direction.
        Its 'spin_parameter' is set to 'spin * mass'.
      integration_time: Maximum coordinate time to trace each ray backwards.
      escape_radius: Rays moving outward beyond this radius are 'Escaped'.
      supersample: Trace K x K rays per pixel and average their colors.
      num_threads: Number of threads to trace rays with. Kokkos runs on a
        fixed number of threads per process, see
        'spectre.RayTracer.initialize'. Default: OMP_NUM_THREADS, or all cores.
      h5_file: Optional H5 file to write the ray data to (subfile
        'Camera/Frame0').

    Returns: A dictionary with the final state of each ray 'results' (N x 7:
      X, Y, Z, Pi_x, Pi_y, Pi_z, Redshift), the 'statuses' (N), the 'image'
      and 'flat_image' (ny x nx x 3, the latter without the black hole).
    """
    _require_ray_tracer()
    ray_tracer.initialize(num_threads=num_threads)
    image_resolution = tuple(camera.resolution)
    # Place the camera at the Boyer-Lindquist radius of this black hole
    camera = replace(camera, spin_parameter=spin * mass)
    # The field of view only depends on the aspect ratio, so it doesn't change
    fine_camera = replace(
        camera, resolution=tuple(supersample * n for n in image_resolution)
    )
    position, direction, up, right = camera.geometry()
    if camera.projection == "spherical":
        lon, lat = camera.angular_extent
        view = f"angular extent: {lon:g} x {lat:g} deg (longitude x latitude)"
        if not np.isclose(lon / image_resolution[0], lat / image_resolution[1]):
            logger.warning(
                "Pixels are not square in angle:"
                f" {lon / image_resolution[0]:.4g} deg horizontally vs"
                f" {lat / image_resolution[1]:.4g} deg vertically. Use a"
                f" resolution with NX/NY = {lon / lat:g}, e.g."
                f" {round(2 * lon)} {round(2 * lat)}."
            )
    else:
        fov_x, fov_y = camera.opening_angles()
        view = f"field of view: {fov_x:.4g} x {fov_y:.4g} deg"
    num_rays = int(np.prod(fine_camera.resolution))
    if any(v != 0.0 for v in camera.velocity):
        motion = (
            f"moving with velocity {_fmt(camera.velocity)}, coordinate speed"
            f" {np.linalg.norm(camera.velocity):.4g}"
        )
    else:
        motion = "static"
    logger.info(
        f"Black hole (Kerr-Schild): M = {mass:g},"
        f" spin = {_fmt([0.0, 0.0, spin])}, at the origin"
    )
    logger.info(
        f"Camera ({motion}, {camera.projection}): position {_fmt(position)}"
        f" (Boyer-Lindquist r = {camera.distance / mass:g} M, inclination"
        f" {camera.inclination:g} deg), direction {_fmt(direction)},"
        f" up {_fmt(up)}, right {_fmt(right)}, {view}"
    )
    logger.info(
        f"Image {image_resolution[0]} x {image_resolution[1]} pixels,"
        f" {supersample} x {supersample} rays per pixel: {num_rays} rays on"
        f" {ray_tracer.num_threads()} threads. Integration time"
        f" {integration_time:g}, escape radius {escape_radius:g}."
    )

    start = time.perf_counter()
    results, statuses = ray_tracer.trace_frame(
        ray_tracer.KerrSchild(mass=mass, spin=[0.0, 0.0, spin]),
        fine_camera.make_camera(integration_time=integration_time),
        escape_radius=escape_radius,
        output_file_name=h5_file,
        results_subfile_name="Camera/Frame0" if h5_file else None,
    )
    logger.info(
        f"Traced {num_rays} rays in {time.perf_counter() - start:.1f} s"
    )
    counts = {
        name: int(np.sum(statuses == int(status)))
        for name, status in ray_tracer.RayStatus.__members__.items()
    }
    logger.info(
        "Ray statuses: "
        + ", ".join(f"{name} {count}" for name, count in counts.items())
    )
    if counts["Failed"] > 0 or counts["OutsideBackground"] > 0:
        logger.warning(
            "Some rays failed or left the background; they are mid-gray in"
            " the image."
        )
    if counts["TimeLimitReached"] > 0:
        logger.warning(
            f"{counts['TimeLimitReached']} rays reached the time limit; they"
            " are mid-gray in the image. Consider a longer integration time."
        )

    output = {
        "results": results,
        "statuses": statuses,
        "image": downsample(
            render_rays(results, statuses, fine_camera.resolution),
            supersample,
        ),
        "flat_image": downsample(render_flat(fine_camera), supersample),
    }
    return output


def _check_velocity(ctx, param, value):
    if value is not None and np.linalg.norm(value) >= 1.0:
        raise click.BadParameter(
            "The coordinate speed must be less than 1, but is"
            f" {np.linalg.norm(value):g} for {value}."
        )
    return value


def _check_angular_extent(ctx, param, value):
    lon, lat = value
    if not (0.0 < lon <= 360.0 and 0.0 < lat <= 180.0):
        raise click.BadParameter(
            f"Must satisfy 0 < LON <= 360 and 0 < LAT <= 180, but is {value}."
        )
    return value


@click.command(name="render-black-hole")
@click.option(
    "--mass",
    type=click.FloatRange(min=0.0, min_open=True),
    default=1.0,
    show_default=True,
    help="Mass M of the black hole at the origin.",
)
@click.option(
    "--spin",
    type=click.FloatRange(-1.0, 1.0, min_open=True, max_open=True),
    default=0.0,
    show_default=True,
    help="Dimensionless spin along the z axis.",
)
@click.option(
    "--distance",
    type=click.FloatRange(min=0.0, min_open=True),
    default=50.0,
    show_default=True,
    help=(
        "Boyer-Lindquist radius r of the camera, which is also the "
        "Kerr-Schild radial coordinate. The Cartesian position is "
        "(sqrt(r^2 + a^2) sin(i), 0, r cos(i)) with a = spin * mass, so for "
        "nonzero spin the coordinate distance from the origin is larger than "
        "r off the spin axis."
    ),
)
@click.option(
    "--inclination",
    type=float,
    default=90.0,
    show_default=True,
    help=(
        "Boyer-Lindquist polar angle theta of the camera in degrees, measured "
        "from the spin axis. 90 is edge-on, 0 looks down the spin axis."
    ),
)
@click.option(
    "--velocity",
    type=(float, float, float),
    default=None,
    show_default="0 0 0",
    callback=_check_velocity,
    metavar="VX VY VZ",
    help=(
        "Coordinate velocity dx^i/dt of the camera, so its four-velocity is "
        "proportional to (1, VX, VY, VZ). Zero is a camera at rest in the "
        "coordinates. A moving camera sees the sky aberrated toward its "
        "direction of motion. The velocity must be timelike at the camera, "
        "e.g. minus the shift for the normal observer. The camera is at "
        "D (sin i, 0, cos i), so e.g. '-0.5 0 0' at inclination 90 moves "
        "toward the black hole. Can't be combined with '--observer'."
    ),
)
@click.option(
    "--observer",
    type=click.Choice(OBSERVERS),
    help=(
        "Compute the camera velocity for this observer instead of giving "
        "'--velocity'. 'zamo': the zero-angular-momentum observer, whose "
        "four-velocity is orthogonal to the surfaces of constant "
        "Boyer-Lindquist time (the Boyer-Lindquist FIDO). It hovers at fixed "
        "Boyer-Lindquist radius and is dragged around the spin axis; for zero "
        "spin it is at rest. Needs a camera outside the horizon. "
        "'equatorial-orbit': circular equatorial "
        "geodesic orbit "
        "in the same sense as the black hole spins (counterclockwise about +z "
        "for zero spin). 'retrograde-equatorial-orbit': the opposite sense. "
        "The orbits require '--inclination 90' (the default) and a distance "
        "outside the circular photon orbit."
    ),
)
@click.option(
    "--projection",
    type=click.Choice(PROJECTIONS),
    default="perspective",
    show_default=True,
    help=(
        "'perspective': pinhole camera with field of view '--fov'. "
        "'spherical': equirectangular (panoramic) camera covering "
        "'--angular-extent', e.g. the full sky around the camera."
    ),
)
@click.option(
    "--fov",
    type=click.FloatRange(0.0, 180.0, min_open=True, max_open=True),
    default=30.0,
    show_default=True,
    help=(
        "Perspective only: horizontal field of view in degrees. The vertical "
        "field of view follows from the aspect ratio, so pixels are square."
    ),
)
@click.option(
    "--angular-extent",
    type=(float, float),
    default=(360.0, 180.0),
    show_default=True,
    callback=_check_angular_extent,
    metavar="LON LAT",
    help=(
        "Spherical only: range of longitudes (at most 360) and latitudes (at "
        "most 180) in degrees, centered on the viewing direction. Use a "
        "resolution with NX/NY = LON/LAT for square pixels, e.g. 720 360 for "
        "the full sky."
    ),
)
@click.option(
    "--resolution",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    default=(64, 64),
    show_default=True,
    metavar="NX NY",
    help="Size of the images in pixels.",
)
@click.option(
    "--supersample",
    "-K",
    type=click.IntRange(min=1),
    default=1,
    show_default=True,
    help=(
        "Trace K x K rays per pixel and average their colors (anti-aliasing)."
        " Costs K^2 times as many rays."
    ),
)
@click.option(
    "--integration-time",
    type=click.FloatRange(min=0.0, min_open=True),
    default=500.0,
    show_default=True,
    help="Maximum coordinate time to trace each ray backwards.",
)
@click.option(
    "--escape-radius",
    type=click.FloatRange(min=0.0, min_open=True),
    default=100.0,
    show_default=True,
    help=(
        "Rays moving outward beyond this coordinate distance from the origin "
        "are 'Escaped'. Must be larger than the coordinate distance of the "
        "camera, sqrt(r^2 + a^2 sin^2(i))."
    ),
)
@click.option(
    "--num-threads",
    "-j",
    type=click.IntRange(min=1),
    help=(
        "Number of threads to trace rays with (Kokkos OpenMP backend; the "
        "Serial backend always runs one thread)."
    ),
    show_default="OMP_NUM_THREADS, or all cores",
)
@click.option(
    "--output-prefix",
    "-o",
    default="BlackHole",
    show_default=True,
    help=(
        "Prefix of the output files: the lensed image '<prefix>.png', the "
        "same view without the black hole '<prefix>_flat.png', the sky "
        "texture '<prefix>_sky.png' (theta = 0 at the bottom), and the ray "
        "data '<prefix>.h5' (subfile 'Camera/Frame0', one row per ray)."
    ),
)
@click.option(
    "--force",
    is_flag=True,
    help="Overwrite the H5 file if it exists.",
)
def render_black_hole_command(
    mass,
    spin,
    distance,
    inclination,
    velocity,
    observer,
    projection,
    fov,
    angular_extent,
    resolution,
    output_prefix,
    force,
    **kwargs,
):
    """Render a Kerr black hole in front of a textured sky

    Traces light rays backwards in time from a camera through the analytic
    Kerr-Schild spacetime. The camera is at rest in the coordinates, moves
    with '--velocity', or follows an '--observer' such as a circular
    equatorial orbit. The camera looks at the black hole from
    the given distance and inclination. Captured rays are black, escaped rays
    show the sky texture at infinity, and all other rays (time limit reached,
    failed) are mid-gray.
    """
    import matplotlib.pyplot as plt

    camera = CameraSetup(
        distance=distance,
        inclination=inclination,
        resolution=tuple(resolution),
        projection=projection,
        fov=fov,
        angular_extent=tuple(angular_extent),
        spin_parameter=spin * mass,
    )
    # The escape radius is a coordinate distance from the origin
    camera_coordinate_distance = np.linalg.norm(camera.geometry()[0])
    if kwargs["escape_radius"] <= camera_coordinate_distance:
        raise click.BadParameter(
            "Must be larger than the coordinate distance of the camera from"
            f" the origin ({camera_coordinate_distance:g}), but is"
            f" {kwargs['escape_radius']:g}.",
            param_hint="'--escape-radius'",
        )
    if observer is not None:
        if velocity is not None:
            raise click.UsageError(
                "Give either '--velocity' or '--observer', not both."
            )
        if observer != "zamo" and inclination != 90.0:
            raise click.BadParameter(
                f"The observer '{observer}' orbits in the equatorial plane, so"
                f" the inclination must be 90 degrees, but is {inclination:g}.",
                param_hint="'--inclination'",
            )
        try:
            if observer == "zamo":
                velocity = zamo_velocity(
                    mass=mass, spin=spin, position=camera.geometry()[0]
                )
            else:
                velocity = equatorial_orbit_velocity(
                    mass=mass,
                    spin=spin,
                    position=camera.geometry()[0],
                    prograde=(observer == "equatorial-orbit"),
                )
        except ValueError as error:
            raise click.BadParameter(str(error), param_hint="'--observer'")
        logger.info(
            f"Observer '{observer}': coordinate velocity {_fmt(velocity)}"
        )
    if velocity is not None:
        camera = replace(camera, velocity=tuple(velocity))
    h5_file = output_prefix + ".h5"
    if os.path.exists(h5_file):
        if not force:
            raise click.ClickException(
                f"The file '{h5_file}' already exists. Use '--force' to"
                " overwrite it."
            )
        os.remove(h5_file)
    output = render_black_hole(
        mass=mass, spin=spin, camera=camera, h5_file=h5_file, **kwargs
    )
    plt.imsave(output_prefix + ".png", output["image"])
    plt.imsave(output_prefix + "_flat.png", output["flat_image"])
    plt.imsave(output_prefix + "_sky.png", render_sky_map())
    logger.info(
        f"Wrote {output_prefix}.png (lensed), {output_prefix}_flat.png"
        f" (without the black hole), {output_prefix}_sky.png (sky texture),"
        f" and {h5_file} (ray data)."
    )


if __name__ == "__main__":
    from spectre.support.Logging import configure_logging

    configure_logging(log_level=logging.INFO)
    render_black_hole_command(help_option_names=["-h", "--help"])
