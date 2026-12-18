# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Render a Kerr black hole in front of a textured sky with the ray tracer.

Rays are traced backwards in time from a static camera through the analytic
Kerr-Schild spacetime with `spectre.RayTracer`. Captured rays are black.
Escaped rays are colored by a sky texture at infinity, in the direction the
light came from. All other rays (time limit reached, failed) are mid-gray.

With '--beams' the rays are traced as light beams instead (`trace_beams`) and
each pixel integrates the sky over its footprint (`RenderBeams`), and with
'--replay-beams' saved beams are rendered without tracing.
"""

import logging
import os
import time
from dataclasses import dataclass, replace
from typing import Optional, Sequence, Tuple

import click
import numpy as np
from click.core import ParameterSource

from spectre.Visualization.BeamRefinement import (
    AnalyticBeamTracer,
    BeamSet,
    execute_plan,
    load_beams,
    plan_refinement,
    read_plan,
    resume_refinement,
    summarize_plan,
    trace_and_refine,
    warn_escape_radius,
    write_plan,
)
from spectre.Visualization.RenderBeams import (
    BeamImage,
    check_beam_metadata,
    display_image,
    render_beams,
    srgb_to_linear,
)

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


def kerr_schild_azimuth_offset(mass: float, spin: float, radius: float):
    """Kerr-Schild minus Boyer-Lindquist azimuth at the radius r, in radians.

    Ingoing Kerr-Schild coordinates have d(phi_KS) = d(phi_BL) + a / Delta dr
    with Delta = r^2 - 2 M r + a^2, so ingoing principal null geodesics have
    constant phi_KS. Choosing the two azimuths to agree at infinity gives

        phi_KS - phi_BL = a / (r_+ - r_-) ln|(r - r_+) / (r - r_-)|

    with the horizons r_+- = M +- sqrt(M^2 - a^2). It goes to zero at large r
    and diverges at the horizons, where the Boyer-Lindquist azimuth is
    singular. Between and inside the horizons, the formula continues it with
    the same expression.
    """
    spin_parameter = spin * mass
    if spin_parameter == 0.0:
        return 0.0
    root = np.sqrt(mass**2 - spin_parameter**2)
    outer_horizon = mass + root
    inner_horizon = mass - root
    if np.isclose(radius, outer_horizon) or np.isclose(radius, inner_horizon):
        raise ValueError(
            "The Boyer-Lindquist azimuth is singular at the horizons r ="
            f" {outer_horizon:g} and r = {inner_horizon:g}, but r ="
            f" {radius:g}."
        )
    return (
        spin_parameter
        / (2.0 * root)
        * np.log(abs((radius - outer_horizon) / (radius - inner_horizon)))
    )


@dataclass(frozen=True)
class CameraSetup:
    """A camera at Boyer-Lindquist (r, theta, phi) that looks at the origin.

    The camera sits at the Boyer-Lindquist radius r = `distance`, polar angle
    theta = `inclination`, and azimuth phi = `azimuth` of a Kerr black hole
    with mass M = `mass` and dimensionless spin chi = `spin` along z, so spin
    parameter a = chi M. Kerr-Schild and Boyer-Lindquist coordinates share r
    and theta, and their azimuths differ by a function of r
    (`kerr_schild_azimuth_offset`). The Cartesian Kerr-Schild coordinates of
    `gr::Solutions::KerrSchild` are
    x + i y = (r + i a) sin(theta) e^(i phi_KS), z = r cos(theta). So the
    camera's coordinate distance from the origin is
    sqrt(r^2 + a^2 sin^2(theta)), which is r for zero spin or on the spin
    axis. Without an `azimuth` the camera is in the Cartesian x-z plane at
    (sqrt(r^2 + a^2) sin(theta), 0, r cos(theta)), so its Boyer-Lindquist
    azimuth depends on r and the spin; for zero spin it is at
    r (sin(theta), 0, cos(theta)).

    By default the camera looks at the coordinate origin. Its `up` direction
    is perpendicular to the viewing direction and tilted toward +z, so the
    spin axis points up in the image, and `right = direction x up` as in
    `ray_tracing::Camera`.

    With `bl_radial_direction` the camera's frame instead follows the
    Boyer-Lindquist coordinates, as in James et al., Class. Quantum Grav. 32,
    065001 (2015): it looks along -e_r, the inward Boyer-Lindquist radial unit
    vector, its up direction is -e_theta (toward the north pole), and its
    right direction is e_phi on the equator. `ray_tracing::Camera`
    orthonormalizes its coordinate direction and up vectors against the
    four-velocity u, so `geometry` returns the vectors that it turns into
    exactly -e_r and -e_theta when u is orthogonal to them, as it is for a
    camera at rest, a ZAMO, and circular equatorial orbits. Between the
    horizons, where e_r is timelike, the camera looks along the ingoing
    Kerr-Schild radial direction instead. For zero mass, or a static camera
    of a Schwarzschild black hole, both frames are the same.

    The camera moves with the coordinate velocity `velocity` = dx^i/dt, so
    its four-velocity is proportional to (1, velocity). Zero velocity is a
    camera at rest in the coordinates.

    Attributes:
      distance: Boyer-Lindquist (= Kerr-Schild) radius r of the camera.
      inclination: Boyer-Lindquist polar angle theta of the camera in
        degrees.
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
      azimuth: Boyer-Lindquist azimuth phi of the camera in degrees, or
        None to place the camera in the Cartesian x-z plane (y = 0, x > 0).
        The sky texture is at rest in phi at infinity, where the
        Boyer-Lindquist and Kerr-Schild azimuths agree, so this rotates the
        sky seen by the camera.
      bl_radial_direction: Look along -e_r with up -e_theta of
        Boyer-Lindquist coordinates instead of at the coordinate origin.
      mass: Mass M of the black hole, zero for flat space.
        `render_black_hole` sets it.
      spin: Dimensionless spin chi of the black hole along z.
        `render_black_hole` sets it.
    """

    distance: float
    inclination: float
    resolution: Tuple[int, int]
    projection: str = "perspective"
    fov: float = 30.0
    angular_extent: Tuple[float, float] = (360.0, 180.0)
    velocity: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    azimuth: Optional[float] = None
    bl_radial_direction: bool = False
    mass: float = 0.0
    spin: float = 0.0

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
        """Position and the (coordinate) direction, up, and right vectors.

        The direction and up vectors are the coordinate vectors to give
        `ray_tracing::Camera` (see the class documentation), normalized in
        the Euclidean sense. Right is their Euclidean cross product; the camera
        computes its own from the metric.
        """
        spin_parameter = self.spin * self.mass
        inclination = np.radians(self.inclination)
        if self.azimuth is None:
            # The Kerr-Schild azimuth that puts the camera at y = 0, x > 0
            kerr_schild_azimuth = -np.arctan2(spin_parameter, self.distance)
        else:
            kerr_schild_azimuth = np.radians(
                self.azimuth
            ) + kerr_schild_azimuth_offset(
                mass=self.mass, spin=self.spin, radius=self.distance
            )
        # x + i y = (r + i a) sin(theta) e^(i phi_KS) = rho e^(i phi_cart).
        # Rho is negative for sin(theta) < 0, i.e. inclinations outside
        # [0, 180] degrees.
        rho = np.hypot(self.distance, spin_parameter) * np.sin(inclination)
        cartesian_azimuth = kerr_schild_azimuth + np.arctan2(
            spin_parameter, self.distance
        )
        position = np.array(
            [
                rho * np.cos(cartesian_azimuth),
                rho * np.sin(cartesian_azimuth),
                self.distance * np.cos(inclination),
            ]
        )
        # Coordinate vectors d/dr, d/dtheta, d/dphi at fixed Kerr-Schild
        # (t, theta, phi), (t, r, phi), and (t, r, theta)
        r = self.distance
        e_phi = np.exp(1j * kerr_schild_azimuth)
        d_dr = np.array(
            [
                np.sin(inclination) * e_phi.real,
                np.sin(inclination) * e_phi.imag,
                np.cos(inclination),
            ]
        )
        d_dtheta_complex = (
            (r + 1j * spin_parameter) * np.cos(inclination) * e_phi
        )
        d_dtheta = np.array(
            [
                d_dtheta_complex.real,
                d_dtheta_complex.imag,
                -r * np.sin(inclination),
            ]
        )
        d_dphi_complex = (
            1j * (r + 1j * spin_parameter) * np.sin(inclination) * e_phi
        )
        d_dphi = np.array([d_dphi_complex.real, d_dphi_complex.imag, 0.0])
        delta = r**2 - 2.0 * self.mass * r + spin_parameter**2
        if not self.bl_radial_direction:
            direction = -position / np.linalg.norm(position)
            # Polar angle of the Cartesian position, which differs from the
            # Boyer-Lindquist inclination for nonzero spin off the axis and
            # the equatorial plane
            polar_angle = np.arctan2(rho, position[2])
            up = np.array(
                [
                    -np.cos(polar_angle) * np.cos(cartesian_azimuth),
                    -np.cos(polar_angle) * np.sin(cartesian_azimuth),
                    np.sin(polar_angle),
                ]
            )
            return position, direction, up, np.cross(direction, up)
        if self.mass == 0.0:
            direction = -position
        elif delta > 0.0:
            # Boyer-Lindquist d/dr in Kerr-Schild coordinates: t_KS - t_BL
            # and phi_KS - phi_BL have r-derivatives 2 M r / Delta and
            # a / Delta. The direction is the spatial part of
            # -e_r + (e_r^t / u^t) u, which is orthogonal to u minus a
            # multiple of u.
            e_r_time = 2.0 * self.mass * r / delta
            e_r_space = d_dr + spin_parameter / delta * d_dphi
            direction = -e_r_space + e_r_time * np.asarray(self.velocity)
        else:
            direction = -d_dr
        direction = direction / np.linalg.norm(direction)
        up = -d_dtheta / np.linalg.norm(d_dtheta)
        right = np.cross(direction, up)
        right = right / np.linalg.norm(right)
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
        position, direction, up, _ = self.geometry()
        return ray_tracer.Camera(
            position=list(position),
            focus=list(position + direction),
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
# their middle. The layout and colors follow the paint-swatch celestial sphere
# of James et al., Class. Quantum Grav. 32, 065001 (2015), Fig. 10a.
GRID_NUM_THETA = 8
GRID_NUM_PHI = 16
GRID_BORDER_WIDTH = 0.075  # full width of the border between tiles, per tile
GRID_BORDER_COLOR = 1.0  # gray level (1 = white)
GRID_LINE_WIDTH = 0.025  # width of the dashed line, fraction of a tile
GRID_LINE_COLOR = 0.0  # gray level (0 = black)
GRID_DASHES_PER_TILE = 4  # dashes along each horizontal tile edge
GRID_DASH_FRACTION = 0.5  # fraction of each dash period that is drawn


# Tile colors (hex RGB), one row per band of theta starting at theta = 0, and
# phi increasing along each row from phi = 0. They are the median colors of the
# tiles in Fig. 10a of James et al. (2015). Hue goes once around the color
# wheel with phi (green at phi = 0, then yellow, red, magenta, purple, blue,
# teal); tiles near theta = 0 are saturated, tiles near theta = 180 deg are
# grayish.
_GRID_TILE_HEX = [
    "3d721a 958025 957e16 863718 651820 852066 5c1e69 5a1b84",
    "3f1d96 18339a 12366a 188985 12774d 13945b 257212 2f8d13",
    "4d691e 666c26 705828 76290f 6b162b 66184a 7e2672 82318e",
    "663b97 15156b 113c80 147169 329497 287b5f 137520 3a8212",
    "426930 879631 8c6f29 882a1e 8f1d3f 7f1c4b 643674 764690",
    "37266c 203e7e 2f5771 23547c 306366 217a42 2c7434 33832a",
    "768a35 7b8a53 796533 6e3432 993b53 774560 683464 7f5692",
    "4e2f6a 27216b 46597a 407899 409574 347d52 467759 2b6d23",
    "617039 666640 9b865c 977b54 89556b 6b3050 7b5270 5b4283",
    "61577c 4c5572 324c71 3e6769 548a7c 4f9068 44774e 587652",
    "62774e 7e794f 887c66 935b4e 714657 83617c 844d87 6c627d",
    "656392 756e8f 4d6a78 728b8f 49705d 4f7661 4c7549 5e7056",
    "787f56 938d5b 8b7f65 7a6b64 8e6f7f 856e78 856690 715480",
    "6b6c8b 585568 646d7e 69707a 667b76 647467 608564 879886",
    "626a5f 797569 968b75 95928b 8f6c70 96858f 836e81 837c84",
    "5e5e78 666988 545a68 647d84 77837f 64736c 537658 6b8265",
]
GRID_TILE_COLORS = (
    np.array(
        [
            [int(color[i : i + 2], 16) for i in (0, 2, 4)]
            for line in _GRID_TILE_HEX
            for color in line.split()
        ]
    ).reshape(GRID_NUM_THETA, GRID_NUM_PHI, 3)
    / 255.0
)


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
    # Each dash ends at the end of its period, so a gap starts each tile
    dash_along_phi = (
        p * GRID_DASHES_PER_TILE
    ) % 1.0 >= 1.0 - GRID_DASH_FRACTION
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


# Width of the dashed lines of the sky texture in radians, its finest feature
SKY_TEXTURE_RESOLUTION = GRID_LINE_WIDTH * np.pi / GRID_NUM_THETA


def linear_sky_colors(directions):
    """Linear RGB intensity of the sky texture in the given directions.

    The texture colors are sRGB encoded, so this decodes them. The beam
    renderer averages linear intensities and encodes the display copy again.
    """
    return srgb_to_linear(sky_colors(directions))


def render_sky_map(width: int = 1024):
    """Equirectangular map of the sky texture, theta = 0 at the bottom."""
    height = width // 2
    phi = (np.arange(width) + 0.5) / width * 2.0 * np.pi
    theta = np.pi - (np.arange(height) + 0.5) / height * np.pi
    theta, phi = np.meshgrid(theta, phi, indexing="ij")
    return sky_colors_from_angles(theta, phi)


def rotate_about_z(vectors, angle: float):
    """Rotate vectors (N x 3) counterclockwise about the z axis by 'angle'."""
    cos, sin = np.cos(angle), np.sin(angle)
    return np.stack(
        [
            cos * vectors[:, 0] - sin * vectors[:, 1],
            sin * vectors[:, 0] + cos * vectors[:, 1],
            vectors[:, 2],
        ],
        axis=-1,
    )


def render_rays(results, statuses, resolution, sky_rotation: float = 0.0):
    """Image of the traced rays, shape (ny, nx, 3).

    Captured rays are black, escaped rays show the sky, others are mid-gray.
    Forward in time the photon moves along dx/dt = alpha Pi^i - beta^i, which
    far from the black hole is ~Pi, so the light came from the direction -Pi.
    Using the direction of travel instead of the position where the ray
    stopped avoids rings from the integrator's step size: a ray stops anywhere
    within one step beyond the escape radius. The bending that remains beyond
    the escape radius R is ~M/R.

    The escape directions are rotated about z by 'sky_rotation' (radians)
    before looking up the sky. That is the image of the camera rotated by
    the same angle about the spin axis (see `render_frame`).
    """
    _require_ray_tracer()
    nx, ny = resolution
    colors = np.full((len(statuses), 3), 0.5)
    captured = statuses == int(ray_tracer.RayStatus.Captured)
    escaped = statuses == int(ray_tracer.RayStatus.Escaped)
    colors[captured] = 0.0
    colors[escaped] = sky_colors(
        rotate_about_z(-results[escaped, 3:6], sky_rotation)
    )
    return colors.reshape(ny, nx, 3)


def render_flat(camera: CameraSetup, sky_rotation: float = 0.0):
    """Image of the sky as the camera sees it without the black hole.

    The view directions are rotated about z by 'sky_rotation' (radians), as in
    `render_rays`.
    """
    nx, ny = camera.resolution
    directions = rotate_about_z(
        camera.flat_space_view_directions(), sky_rotation
    )
    return sky_colors(directions).reshape(ny, nx, 3)


def render_frame(
    results,
    statuses,
    camera: CameraSetup,
    supersample: int = 1,
    sky_rotation: float = 0.0,
):
    """The lensed and flat images from traced rays, with the sky rotated.

    Kerr spacetime is invariant under time translations combined with
    rotations about the spin axis. So a camera whose four-velocity is
    proportional to d/dt + Omega d/dphi, i.e. that moves with the coordinate
    velocity Omega (-y, x, 0) (a circular equatorial orbit, a ZAMO, or a
    camera at rest), sees at coordinate time t the image at t = 0 mapped by
    that symmetry: every ray is rotated about z by Omega t, keeps its status
    and redshift, and leaves toward the sky at the azimuth shifted by
    Omega t. The sky is fixed at infinity, so the image at time t is the one
    at t = 0 with the escape directions rotated by 'sky_rotation' = Omega t.
    The camera frames of `CameraSetup` rotate with the camera, so this holds
    for both.

    Arguments:
      results, statuses: The traced rays of the camera at t = 0 on the grid
        'supersample' times finer than the camera's resolution.
      camera: The camera at t = 0 at the output resolution, with its mass and
        spin set.
      supersample: Rays per pixel in each direction.
      sky_rotation: Rotation angle of the sky directions about z in radians.

    Returns: The 'image' and 'flat_image' (ny x nx x 3).
    """
    fine_camera = replace(
        camera, resolution=tuple(supersample * n for n in camera.resolution)
    )
    return {
        "image": downsample(
            render_rays(
                results, statuses, fine_camera.resolution, sky_rotation
            ),
            supersample,
        ),
        "flat_image": downsample(
            render_flat(fine_camera, sky_rotation), supersample
        ),
    }


def rigid_rotation_angular_velocity(
    position: Sequence[float], velocity: Sequence[float]
) -> Optional[float]:
    """Angular velocity Omega if velocity = Omega (-y, x, 0), else None.

    A camera at rest (zero velocity) has Omega = 0, also on the z axis.
    """
    position = np.asarray(position, dtype=float)
    velocity = np.asarray(velocity, dtype=float)
    rotation_direction = np.array([-position[1], position[0], 0.0])
    norm_squared = rotation_direction @ rotation_direction
    if norm_squared == 0.0:
        return 0.0 if np.all(velocity == 0.0) else None
    omega = (velocity @ rotation_direction) / norm_squared
    tolerance = 1e-10 * max(1.0, np.linalg.norm(velocity))
    if np.linalg.norm(velocity - omega * rotation_direction) > tolerance:
        return None
    return omega


def four_velocity_time_component(
    mass: float,
    spin: float,
    position: Sequence[float],
    velocity: Sequence[float],
) -> float:
    """u^t = dt/dtau of a camera with the given coordinate velocity.

    The four-velocity is u = u^t (1, velocity) with g(u, u) = -1, where g is
    the Kerr-Schild metric g_ab = eta_ab + 2 H l_a l_b of
    `gr::Solutions::KerrSchild` with spin chi along z. Kerr-Schild and
    Boyer-Lindquist time differ by a function of r, so for a camera at fixed
    r this is also dt_BL/dtau.
    """
    a = spin * mass
    x, y, z = position
    velocity = np.asarray(velocity, dtype=float)
    radius_squared = x**2 + y**2 + z**2
    r_squared = 0.5 * (radius_squared - a**2) + np.sqrt(
        0.25 * (radius_squared - a**2) ** 2 + a**2 * z**2
    )
    r = np.sqrt(r_squared)
    h = mass * r**3 / (r**4 + a**2 * z**2)
    l_spatial = np.array(
        [
            (r * x + a * y) / (r_squared + a**2),
            (r * y - a * x) / (r_squared + a**2),
            z / r,
        ]
    )
    norm = (
        -1.0 + velocity @ velocity + 2.0 * h * (1.0 + l_spatial @ velocity) ** 2
    )
    if norm >= 0.0:
        raise ValueError(
            f"The camera velocity {_fmt(velocity)} at {_fmt(position)} is not"
            " timelike."
        )
    return 1.0 / np.sqrt(-norm)


def downsample(image, factor: int):
    """Average blocks of factor x factor pixels (box filter)."""
    ny, nx, channels = image.shape
    return image.reshape(
        ny // factor, factor, nx // factor, factor, channels
    ).mean(axis=(1, 3))


def save_angle_map(
    file_name: str,
    image,
    extent: Tuple[float, float, float, float],
    labels: Tuple[str, str],
    first_row_at_bottom: bool,
):
    """Save an image whose axes are angles, with labeled axes.

    The axes follow James et al., Class. Quantum Grav. 32, 065001 (2015):
    the azimuthal angle increases to the right and the polar angle upward,
    with ticks at 0, 180, and 360 degrees. The image is drawn pixel for pixel,
    inside the axes frame.

    Arguments:
      file_name: Output file.
      image: RGB image (ny x nx x 3), rows from the top as stored.
      extent: Angles at the image edges in degrees (left, right, bottom, top).
      labels: Axis labels (horizontal, vertical).
      first_row_at_bottom: Whether row 0 of 'image' belongs at the bottom
        (polar angle 'extent[2]') rather than at the top.
    """
    from matplotlib.figure import Figure

    ny, nx = image.shape[:2]
    dpi = 100
    scale = max(1.0, ny / 400.0)
    left, bottom, right, top = (int(m * scale) for m in (70, 55, 25, 15))
    width, height = nx + left + right, ny + bottom + top
    fig = Figure(figsize=(width / dpi, height / dpi), dpi=dpi)
    # Draw the pixels unresampled at a fixed offset, and a transparent axes
    # frame with the angles on top of them
    fig.figimage(
        image,
        xo=left,
        yo=bottom,
        origin="lower" if first_row_at_bottom else "upper",
    )
    ax = fig.add_axes([left / width, bottom / height, nx / width, ny / height])
    ax.patch.set_visible(False)
    ax.set_xlim(extent[:2])
    ax.set_ylim(extent[2:])
    fontsize = 12.0 * scale
    for axis, (low, high) in [
        (ax.xaxis, sorted(extent[:2])),
        (ax.yaxis, sorted(extent[2:])),
    ]:
        ticks = [
            t for t in [0.0, 180.0, 360.0] if low - 1e-9 <= t <= high + 1e-9
        ]
        axis.set_ticks(ticks, labels=[f"{t:g}°" for t in ticks])
    ax.tick_params(labelsize=fontsize)
    ax.set_xlabel(labels[0], fontsize=fontsize, labelpad=0)
    ax.set_ylabel(labels[1], fontsize=fontsize, labelpad=0)
    fig.savefig(file_name, dpi=dpi)


def save_camera_sky(file_name: str, image, camera: CameraSetup):
    """Save an image of the spherical camera in camera-sky angles.

    The camera-sky angles of James et al. (2015) are
    phi_cs = 180 deg + longitude, so the view direction is at 180 deg and
    phi_cs grows to the right, and theta_cs = 90 deg - latitude, so the
    camera's up direction is at theta_cs = 0, at the bottom.
    """
    lon, lat = camera.angular_extent
    save_angle_map(
        file_name,
        image,
        extent=(
            180.0 - lon / 2,
            180.0 + lon / 2,
            90.0 - lat / 2,
            90.0 + lat / 2,
        ),
        labels=(r"$\phi_{cs}$", r"$\theta_{cs}$"),
        # Row 0 is the top latitude, so the smallest theta_cs
        first_row_at_bottom=True,
    )


def save_sky_map(file_name: str, width: int = 1024):
    """Save the sky texture with axes phi' and theta' as in James et al."""
    save_angle_map(
        file_name,
        render_sky_map(width),
        extent=(0.0, 360.0, 0.0, 180.0),
        labels=(r"$\phi'$", r"$\theta'$"),
        # Row 0 of the sky map is theta = 180 deg
        first_row_at_bottom=False,
    )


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


def _log_scene(mass: float, spin: float, camera: CameraSetup):
    # The black hole and the camera, as both tracing paths report them. The
    # camera must already be placed at this black hole.
    resolution = tuple(camera.resolution)
    position, direction, up, right = camera.geometry()
    if camera.projection == "spherical":
        lon, lat = camera.angular_extent
        view = f"angular extent: {lon:g} x {lat:g} deg (longitude x latitude)"
        if not np.isclose(lon / resolution[0], lat / resolution[1]):
            logger.warning(
                "Pixels are not square in angle:"
                f" {lon / resolution[0]:.4g} deg horizontally vs"
                f" {lat / resolution[1]:.4g} deg vertically. Use a"
                f" resolution with NX/NY = {lon / lat:g}, e.g."
                f" {round(2 * lon)} {round(2 * lat)}."
            )
    else:
        fov_x, fov_y = camera.opening_angles()
        view = f"field of view: {fov_x:.4g} x {fov_y:.4g} deg"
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
        f" {camera.inclination:g} deg, "
        + (
            "in the x-z plane"
            if camera.azimuth is None
            else f"azimuth {camera.azimuth:g} deg"
        )
        + "),"
        f" direction {_fmt(direction)},"
        f" up {_fmt(up)}, right {_fmt(right)}, {view}"
    )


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
        Its 'mass' and 'spin' are set to those of the black hole.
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
    camera = replace(camera, mass=mass, spin=spin)
    # The field of view only depends on the aspect ratio, so it doesn't change
    fine_camera = replace(
        camera, resolution=tuple(supersample * n for n in image_resolution)
    )
    num_rays = int(np.prod(fine_camera.resolution))
    _log_scene(mass, spin, camera)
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

    output = {"results": results, "statuses": statuses}
    output.update(render_frame(results, statuses, camera, supersample))
    return output


def render_black_hole_beams(
    mass: float,
    spin: float,
    camera: CameraSetup,
    integration_time: float = 500.0,
    escape_radius: float = 100.0,
    num_threads: Optional[int] = None,
    beam_file_prefix: Optional[str] = None,
    refinements: int = 1,
    quadrature: Tuple[int, int] = (8, 16),
    subdivision_factor: int = 3,
):
    """Trace the light beams of the camera and render their footprints.

    The beams are read out where the rays cross the sphere of radius
    'escape_radius' outward, which makes them 'Escaped'
    (`trace_beams(..., target_radius=escape_radius)`). Each pixel integrates
    the linear sky texture over its footprint (`render_beams`). Pixels on a
    shadow edge request subdivision; each of up to 'refinements' rounds plans
    the missing samples (`BeamRefinement.plan_refinement`, the same rule and
    sample IDs as '--resume-refinement') and traces them as a new batch.

    Arguments:
      mass, spin, camera, integration_time, escape_radius, num_threads: As in
        `render_black_hole`. The camera's resolution is that of the image.
      beam_file_prefix: If given, write batch 0 to '<prefix>.h5' and
        refinement batch k to '<prefix>_batch<k>.h5'.
      refinements: Maximum number of refinement rounds.
      quadrature: (N_r, N_phi) of the footprint quadrature.
      subdivision_factor: Subdivide pixels into factor x factor samples.

    Returns: The `BeamImage` and the list of beam files written.
    """
    tracer = kerr_beam_tracer_factory(
        mass=mass,
        spin=spin,
        camera=camera,
        integration_time=integration_time,
        escape_radius=escape_radius,
        num_threads=num_threads,
    )()
    # Same summary as the default path, before the first (long) trace
    _log_scene(mass, spin, replace(camera, mass=mass, spin=spin))
    resolution = tuple(camera.resolution)
    logger.info(
        f"Image {resolution[0]} x {resolution[1]} pixels, one beam per pixel:"
        f" {resolution[0] * resolution[1]} beams on"
        f" {ray_tracer.num_threads()} threads. Integration time"
        f" {integration_time:g}, beams read out at radius {escape_radius:g}."
    )
    logger.info(
        f"Footprint quadrature {quadrature[0]} x {quadrature[1]} nodes; up to"
        f" {refinements} refinement round{'' if refinements == 1 else 's'}"
        f" of {subdivision_factor} x {subdivision_factor} samples on shadow"
        " edges. Each batch is reported when it finishes."
    )
    beam_set, file_names = trace_and_refine(
        tracer,
        refinements,
        beam_file_prefix=beam_file_prefix,
        factor=subdivision_factor,
        log=logger,
    )
    image = render_beam_set(beam_set, quadrature)
    _log_beam_image(image)
    return image, file_names


def kerr_beam_tracer_factory(
    mass: float,
    spin: float,
    camera: CameraSetup,
    integration_time: float,
    escape_radius: float,
    num_threads: Optional[int] = None,
):
    """A callable that constructs the `AnalyticBeamTracer` of '--beams'.

    The beams are read out on the sphere of radius 'escape_radius'
    (`trace_beams(..., target_radius=escape_radius)` without a separate
    escape radius). Nothing is constructed until the callable is called, so
    plans that need no tracing never initialize Kokkos or the background.
    """

    def make_tracer():
        _require_ray_tracer()
        ray_tracer.initialize(num_threads=num_threads)
        background = ray_tracer.KerrSchild(mass=mass, spin=[0.0, 0.0, spin])
        tracer_camera = replace(camera, mass=mass, spin=spin).make_camera(
            integration_time=integration_time
        )
        return AnalyticBeamTracer(
            background, tracer_camera, target_radius=escape_radius
        )

    return make_tracer


def render_beam_set(
    beam_set: BeamSet,
    quadrature: Tuple[int, int] = (8, 16),
    expected_fingerprint: Optional[str] = None,
) -> BeamImage:
    """Render beams against the linear sky texture without tracing."""
    return render_beams(
        beam_set.arrays,
        beam_set.metadata,
        sky=linear_sky_colors,
        num_radial=quadrature[0],
        num_azimuthal=quadrature[1],
        expected_fingerprint=expected_fingerprint,
        sky_resolution=SKY_TEXTURE_RESOLUTION,
    )


def _log_beam_image(image: BeamImage):
    counts = {name: int(np.sum(mask)) for name, mask in image.masks.items()}
    logger.info(
        "Pixels: "
        + ", ".join(
            f"{name.replace('_', ' ')} {count}"
            for name, count in counts.items()
            if name != "masked"
        )
    )
    if counts["needs_subdivision"] > 0:
        logger.warning(
            f"{counts['needs_subdivision']} pixels on shadow edges still need"
            " subdivision; they are mid-gray. Increase '--beam-refinements'."
        )
    unrendered = counts["masked"] - counts["needs_subdivision"]
    if unrendered > 0:
        logger.warning(
            f"{unrendered} pixels have failed, time-limited or unavailable"
            " samples; they are mid-gray."
        )


def save_beam_image(output_prefix: str, image: BeamImage, exposure: float):
    """Save the display copy '<prefix>.png' and the linear image, solid angles,
    masks and subdivision requests '<prefix>_linear.npz'."""
    import matplotlib.pyplot as plt

    display = display_image(image, exposure=exposure)
    metadata = image.metadata
    if str(metadata.get("Projection", "")).startswith("Spherical"):
        ny, nx = display.shape[:2]
        save_camera_sky(
            output_prefix + ".png",
            display,
            CameraSetup(
                distance=1.0,
                inclination=0.0,
                resolution=(nx, ny),
                projection="spherical",
                angular_extent=(
                    metadata["ProjectionParameter0"],
                    metadata["ProjectionParameter1"],
                ),
            ),
        )
    else:
        plt.imsave(output_prefix + ".png", display)
    np.savez(
        output_prefix + "_linear.npz",
        linear=image.linear,
        pixel_solid_angle=image.pixel_solid_angle,
        subdivision_requests=image.subdivision_requests,
        **{f"mask_{name}": mask for name, mask in image.masks.items()},
    )


def _replay_command_line(replay_files, manifests) -> str:
    return "spectre render-black-hole " + " ".join(
        [f"--replay-beams {name}" for name in replay_files]
        + [f"--beam-batch {name}" for name in manifests]
    )


def _resume_command(
    baseline: BeamSet,
    make_tracer,
    output_prefix: str,
    rounds: int,
    num_ranks: int,
    quadrature: Tuple[int, int],
    exposure: float,
    replay_files: Sequence[str],
    manifests: Sequence[str],
):
    """'--resume-refinement': additional rounds, then render the union."""
    for suffix in (".png", "_linear.npz"):
        if os.path.exists(output_prefix + suffix):
            raise click.ClickException(
                f"The file '{output_prefix + suffix}' already exists. Resume"
                " with a fresh '-o' so the earlier images stay available."
            )
    logger.info(
        f"Resuming refinement: {rounds} additional round(s) on"
        f" {baseline.num_rows} saved rows in batches {list(baseline.batches)},"
        f" new batches under '{output_prefix}_beams_batch<k>' with"
        f" {num_ranks} rank(s)"
    )
    warn_escape_radius(baseline.metadata, logger)
    start = time.perf_counter()
    try:
        report = resume_refinement(
            baseline,
            rounds,
            make_tracer,
            output_prefix,
            num_ranks=num_ranks,
            log=logger,
        )
    except ValueError as error:
        raise click.ClickException(str(error))
    logger.info(
        f"Stopped: {report.stopping_reason}. Traced"
        f" {report.num_traced_samples} new samples in"
        f" {report.num_trace_calls} rank-local 'trace_beams' calls"
        f" ({report.num_probes} configuration checks without samples) in"
        f" {time.perf_counter() - start:.1f} s. The merged frame has"
        f" {report.final.num_rows} rows in batches"
        f" {list(report.final.batches)}; {len(report.remaining_requests)}"
        " parents still request subdivision."
    )
    image = render_beam_set(report.final, quadrature)
    _log_beam_image(image)
    save_beam_image(output_prefix, image, exposure)
    save_sky_map(output_prefix + "_sky.png")
    all_manifests = list(manifests) + list(report.manifests)
    logger.info(
        f"Wrote {output_prefix}.png (display), {output_prefix}_linear.npz"
        f" (linear image and masks), {output_prefix}_sky.png (sky texture)"
        + (
            f" and the manifests {', '.join(report.manifests)}"
            if report.manifests
            else ""
        )
        + ". Replay with '"
        + _replay_command_line(replay_files, all_manifests)
        + "'."
    )


def _execute_request_command(
    request_file: str,
    baseline: BeamSet,
    make_tracer,
    output_prefix: str,
    num_ranks: int,
    rank: Optional[int],
    replay_files: Sequence[str],
    manifests: Sequence[str],
):
    """'--execute-request': trace a saved plan as a new batch."""
    try:
        plan = read_plan(request_file)
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    logger.info(
        f"Request {request_file}: batch {plan.batch}, frame {plan.frame},"
        f" {plan.num_requests} samples of {len(plan.eligible_parents)}"
        f" parents, baseline batches {list(plan.baseline_batches)}"
    )
    warn_escape_radius(baseline.metadata, logger)
    tracers = []

    def counting_factory():
        tracers.append(make_tracer())
        return tracers[-1]

    start = time.perf_counter()
    try:
        result = execute_plan(
            plan,
            baseline,
            counting_factory,
            output_prefix,
            num_ranks=num_ranks,
            ranks=None if rank is None else [rank],
            log=logger,
        )
    except ValueError as error:
        raise click.ClickException(str(error))
    num_traced = sum(tracer.num_traced_samples for tracer in tracers)
    num_calls = sum(tracer.num_trace_calls for tracer in tracers)
    logger.info(
        f"Status: {result.status}. Traced {num_traced} samples in {num_calls}"
        " rank-local 'trace_beams' calls in"
        f" {time.perf_counter() - start:.1f} s (traced ranks"
        f" {list(result.traced_ranks)}, reused ranks"
        f" {list(result.reused_ranks)}, missing ranks"
        f" {list(result.missing_ranks)})."
    )
    if result.manifest is not None:
        logger.info(
            "Replay the union with '"
            + _replay_command_line(
                replay_files, list(manifests) + [result.manifest]
            )
            + "'."
        )


def _orbit_sky_rotations(
    mass: float,
    spin: float,
    camera: CameraSetup,
    num_frames: int,
    frame_interval: Optional[float],
):
    """Sky rotation angles Omega t_n of the frames of a rotating camera."""
    position = replace(camera, mass=mass, spin=spin).geometry()[0]
    omega = rigid_rotation_angular_velocity(position, camera.velocity)
    if omega is None:
        raise click.BadParameter(
            "More than one frame needs a camera that moves along the rotation"
            " symmetry of the black hole, with coordinate velocity"
            f" Omega (-y, x, 0) at its position {_fmt(position)}, e.g. an"
            f" '--observer', but its velocity is {_fmt(camera.velocity)}.",
            param_hint="'--num-frames'",
        )
    if omega == 0.0:
        raise click.BadParameter(
            "The camera does not rotate about the spin axis, so all frames"
            " would be the same.",
            param_hint="'--num-frames'",
        )
    try:
        u_t = four_velocity_time_component(
            mass, spin, position, camera.velocity
        )
    except ValueError as error:
        raise click.BadParameter(str(error), param_hint="'--velocity'")
    period = 2.0 * np.pi / abs(omega)
    if frame_interval is None:
        coordinate_interval = period / num_frames
    else:
        coordinate_interval = u_t * frame_interval
    logger.info(
        "Camera rotates about the spin axis with Omega = d(phi)/dt ="
        f" {omega:.6g}, u^t = dt/d(tau) = {u_t:.6g}: period"
        f" {period:.6g} in coordinate time, {period / u_t:.6g} in proper"
        f" time. {num_frames} frames {coordinate_interval / u_t:.6g} apart in"
        f" proper time ({coordinate_interval:.6g} in coordinate time,"
        f" {np.degrees(omega * coordinate_interval):.4g} deg of azimuth)."
    )
    return [omega * coordinate_interval * n for n in range(num_frames)]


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


def scene_camera(
    mass: float,
    spin: float,
    distance: float,
    inclination: float,
    azimuth: Optional[float],
    bl_radial_direction: bool,
    velocity: Optional[Sequence[float]],
    observer: Optional[str],
    projection: str,
    fov: float,
    angular_extent: Sequence[float],
    resolution: Sequence[int],
    escape_radius: Optional[float] = None,
) -> CameraSetup:
    """The camera of the scene options of 'render-black-hole'.

    Checks the options like the command does (raising `click` errors), and
    computes the velocity of an '--observer'. The escape radius is checked
    against the camera distance unless it is None.
    """
    camera = CameraSetup(
        distance=distance,
        inclination=inclination,
        resolution=tuple(resolution),
        projection=projection,
        fov=fov,
        angular_extent=tuple(angular_extent),
        azimuth=azimuth,
        bl_radial_direction=bl_radial_direction,
        mass=mass,
        spin=spin,
    )
    try:
        camera.geometry()
    except ValueError as error:
        raise click.BadParameter(str(error), param_hint="'--distance'")
    # The escape radius is a coordinate distance from the origin
    camera_coordinate_distance = np.linalg.norm(camera.geometry()[0])
    if (
        escape_radius is not None
        and escape_radius <= camera_coordinate_distance
    ):
        raise click.BadParameter(
            "Must be larger than the coordinate distance of the camera from"
            f" the origin ({camera_coordinate_distance:g}), but is"
            f" {escape_radius:g}.",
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
    return camera


# Options that the beam files fix in '--replay-beams'
_REPLAY_CONFLICTS = [
    "mass",
    "spin",
    "distance",
    "inclination",
    "azimuth",
    "bl_radial_direction",
    "velocity",
    "observer",
    "projection",
    "fov",
    "angular_extent",
    "resolution",
    "supersample",
    "integration_time",
    "escape_radius",
    "num_frames",
    "frame_interval",
    "beam_refinements",
]
# Options of the offline and resume workflows (see `BeamRefinement`)
_RESUME_OPTIONS = [
    "beam_batch",
    "request_file",
    "resume_rounds",
    "beam_ranks",
    "beam_rank",
]
# Options each beam mode can't be combined with. Modes are mutually
# exclusive: '--beams' traces a fresh frame, '--replay-beams' alone renders
# saved beams, and the other three read saved beams with '--replay-beams'.
_MODE_CONFLICTS = {
    "--beams": ["beam_fingerprint"] + _RESUME_OPTIONS,
    "--replay-beams": (
        _REPLAY_CONFLICTS
        + ["request_file", "resume_rounds", "beam_ranks", "beam_rank"]
    ),
    "--plan-refinement": (
        _REPLAY_CONFLICTS
        + [
            "force",
            "quadrature",
            "exposure",
            "output_prefix",
            "resume_rounds",
            "beam_ranks",
            "beam_rank",
        ]
    ),
    "--resume-refinement": [
        "supersample",
        "num_frames",
        "frame_interval",
        "beam_refinements",
        "force",
        "request_file",
        "beam_rank",
    ],
    "--execute-request": [
        "supersample",
        "num_frames",
        "frame_interval",
        "beam_refinements",
        "force",
        "request_file",
        "resume_rounds",
        "quadrature",
        "exposure",
    ],
}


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
        "Kerr-Schild radial coordinate. The Cartesian Kerr-Schild position "
        "satisfies x + iy = (r + ia) sin(theta) e^(i phi_KS) and "
        "z = r cos(theta) with a = spin * mass, so for nonzero spin the "
        "coordinate distance from the origin is larger than r off the spin "
        "axis."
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
    "--bl-azimuth",
    "azimuth",
    type=float,
    default=None,
    help=(
        "Boyer-Lindquist azimuth phi of the camera in degrees. The sky "
        "texture is fixed at infinity, so this rotates the sky the camera "
        "sees. For nonzero spin the camera's Cartesian azimuth differs from "
        "it by a function of r. If not given, the camera is in the "
        "Cartesian x-z plane at (sqrt(r^2 + a^2) sin(theta), 0, "
        "r cos(theta)), whose Boyer-Lindquist azimuth depends on r and the "
        "spin."
    ),
)
@click.option(
    "--bl-radial-direction",
    is_flag=True,
    help=(
        "Look along the inward Boyer-Lindquist radial direction -e_r, with "
        "up -e_theta (toward the north pole), instead of at the coordinate "
        "origin. This is the camera frame of James et al., Class. Quantum "
        "Grav. 32, 065001 (2015). It differs from the default for nonzero "
        "spin or a moving camera."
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
        "data '<prefix>.h5' (subfile 'Camera/Frame0', one row per ray). "
        "Angle maps have labeled axes as in James et al. (2015): the sky "
        "texture in (phi', theta'), and spherical images in camera-sky "
        "angles phi_cs = 180 deg + longitude (increasing to the right, view "
        "direction at 180 deg) and theta_cs = 90 deg - latitude (increasing "
        "upward, so the camera's up direction is at the bottom). Perspective "
        "images are plain pictures."
    ),
)
@click.option(
    "--num-frames",
    "-N",
    type=click.IntRange(min=1),
    default=1,
    show_default=True,
    help=(
        "Number of frames of a camera moving along the rotation symmetry of "
        "the black hole, i.e. with coordinate velocity Omega (-y, x, 0): an "
        "'--observer' or a matching '--velocity'. The rays are traced once; "
        "frame n shows the sky rotated by Omega t_n about the spin axis, "
        "which is exact for such a camera. With more than one frame the "
        "images are '<prefix>_frame<n>.png' and '<prefix>_flat_frame<n>.png' "
        "instead of '<prefix>.png' and '<prefix>_flat.png'."
    ),
)
@click.option(
    "--frame-interval",
    type=click.FloatRange(min=0.0, min_open=True),
    show_default="one period / num-frames",
    help=(
        "Proper time of the camera between frames. The default spreads the "
        "frames over one period 2 pi / |Omega|, so the frames loop."
    ),
)
@click.option(
    "--force",
    is_flag=True,
    help="Overwrite the H5 files if they exist.",
)
@click.option(
    "--beams",
    is_flag=True,
    help=(
        "Opt-in: trace light beams ('trace_beams') instead of single rays "
        "and integrate the linear sky over each pixel's footprint. Writes "
        "the display image '<prefix>.png', the linear image and masks "
        "'<prefix>_linear.npz', and the beams '<prefix>_beams.h5' and "
        "'<prefix>_beams_batch<k>.h5' for refinement batches. Shadow edges "
        "are subdivided. Can't be combined with '--supersample' or "
        "'--num-frames'."
    ),
)
@click.option(
    "--replay-beams",
    type=click.Path(exists=True, dir_okay=False),
    multiple=True,
    metavar="H5FILE",
    help=(
        "Render saved beam tables (all ranks and batches of a frame, repeat "
        "the option for each file) without tracing. The camera, black hole "
        "and tracing parameters come from the files, so the options that "
        "set them can't be given. Writes '<prefix>.png' and "
        "'<prefix>_linear.npz'. Also names the baseline files of "
        "'--plan-refinement', '--resume-refinement' and '--execute-request'. "
        "Changing only the sky, '--exposure', '--quadrature' or '-o' never "
        "traces a ray."
    ),
)
@click.option(
    "--beam-batch",
    type=click.Path(exists=True, dir_okay=False),
    multiple=True,
    metavar="MANIFEST",
    help=(
        "Add a completed refinement batch to the files of '--replay-beams' "
        "by its manifest '<prefix>_beams_batch<k>.json' (written by "
        "'--resume-refinement' or '--execute-request'). Its rank files are "
        "checked against the SHA-256 in the manifest. Repeat for each batch. "
        "Leave it out to render the original files alone."
    ),
)
@click.option(
    "--beam-refinements",
    type=click.IntRange(min=0),
    default=1,
    show_default=True,
    help=(
        "With '--beams' only: maximum number of rounds of a fresh run. Each "
        "round subdivides the single-sample pixels on shadow edges into 3 x 3 "
        "samples. To add rounds to saved beams, use '--resume-refinement' "
        "with '--resume-rounds' instead."
    ),
)
@click.option(
    "--plan-refinement",
    "plan_only",
    is_flag=True,
    help=(
        "Dry run on the saved beams of '--replay-beams' (and '--beam-batch'):"
        " validate them, evaluate the shadow-edge rule once, and report the "
        "eligible parents, reused samples and missing launches. Doesn't "
        "construct a background, trace or render. With '--request-file', "
        "also write the plan for '--execute-request'."
    ),
)
@click.option(
    "--request-file",
    type=click.Path(dir_okay=False),
    help=(
        "With '--plan-refinement': write the plan to this new H5 request file "
        "(see 'spectre.Visualization.BeamRefinement' for the format)."
    ),
)
@click.option(
    "--resume-refinement",
    "resume",
    is_flag=True,
    help=(
        "Opt-in: run '--resume-rounds' additional rounds of shadow-edge "
        "refinement on the saved beams of '--replay-beams' (and "
        "'--beam-batch'), tracing only the missing samples, then render the "
        "union. Give the same black hole, camera and tracing options as the "
        "original '--beams' run: their configuration must reproduce the saved "
        "fingerprint before anything is traced. New batches go to "
        "'<prefix>_beams_batch<k>_rank<r>.h5' with the manifest "
        "'<prefix>_beams_batch<k>.json'; the input files aren't modified. "
        "Use a fresh '-o'."
    ),
)
@click.option(
    "--resume-rounds",
    type=click.IntRange(min=0),
    default=1,
    show_default=True,
    help=(
        "With '--resume-refinement': number of additional rounds. Each round "
        "evaluates the shadow-edge rule once on the merged frame and traces "
        "its missing samples; it doesn't subdivide refined pixels again. "
        "Zero only validates and renders."
    ),
)
@click.option(
    "--execute-request",
    type=click.Path(exists=True, dir_okay=False),
    metavar="H5FILE",
    help=(
        "Opt-in: trace the samples of a request file from "
        "'--plan-refinement --request-file' as a new batch, after checking "
        "it against the baseline files of '--replay-beams' (and "
        "'--beam-batch') and the live configuration of the black hole, "
        "camera and tracing options. Writes the batch like "
        "'--resume-refinement' and doesn't render. A completed request does "
        "nothing."
    ),
)
@click.option(
    "--beam-ranks",
    type=click.IntRange(min=1),
    default=1,
    show_default=True,
    help=(
        "With '--resume-refinement' or '--execute-request': number of ranks "
        "to split new batches into (one file per rank)."
    ),
)
@click.option(
    "--beam-rank",
    type=click.IntRange(min=0),
    help=(
        "With '--execute-request': trace only this rank and stage it. "
        "Execute again without '--beam-rank' to publish the batch once all "
        "ranks are staged."
    ),
)
@click.option(
    "--quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    default=(8, 16),
    show_default=True,
    metavar="NR NPHI",
    help=(
        "With '--beams' or '--replay-beams': radial and azimuthal node counts "
        "of the footprint quadrature."
    ),
)
@click.option(
    "--exposure",
    type=click.FloatRange(min=0.0, min_open=True),
    default=1.0,
    show_default=True,
    help=(
        "With '--beams' or '--replay-beams': scale of the mean sky intensity "
        "before tone mapping. Only the display image changes."
    ),
)
@click.option(
    "--beam-fingerprint",
    help=(
        "With '--replay-beams': the cache fingerprint the beams must have "
        "('spectre.RayTracer.ReadBeams.fingerprint')."
    ),
)
def render_black_hole_command(
    mass,
    spin,
    distance,
    inclination,
    azimuth,
    bl_radial_direction,
    velocity,
    observer,
    projection,
    fov,
    angular_extent,
    resolution,
    output_prefix,
    num_frames,
    frame_interval,
    force,
    beams,
    replay_beams,
    beam_refinements,
    quadrature,
    exposure,
    beam_fingerprint,
    beam_batch,
    plan_only,
    request_file,
    resume,
    resume_rounds,
    execute_request,
    beam_ranks,
    beam_rank,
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

    With '--beams' each pixel integrates the sky over its light-beam
    footprint instead, and '--replay-beams' renders saved beams without
    tracing.

    Beam modes (mutually exclusive): '--beams' traces a fresh frame with up
    to '--beam-refinements' rounds. '--replay-beams' alone renders saved
    beams. With '--replay-beams', '--plan-refinement' reports the next round
    without tracing (and writes it with '--request-file'),
    '--resume-refinement' traces '--resume-rounds' more rounds and renders,
    and '--execute-request' traces a saved plan. Only '--beams',
    '--resume-refinement' and '--execute-request' can integrate rays.
    """
    import matplotlib.pyplot as plt

    context = click.get_current_context()
    given = [
        parameter
        for parameter in context.command.params
        if context.get_parameter_source(parameter.name)
        not in (None, ParameterSource.DEFAULT)
    ]

    def given_options(names):
        return [
            parameter.opts[0] for parameter in given if parameter.name in names
        ]

    if replay_beams and beams:
        raise click.UsageError(
            "Give either '--beams' or '--replay-beams', not both."
        )
    modes = [
        name
        for name, selected in (
            ("--beams", beams),
            ("--plan-refinement", plan_only),
            ("--resume-refinement", resume),
            ("--execute-request", execute_request is not None),
        )
        if selected
    ]
    if len(modes) > 1:
        raise click.UsageError(
            "Give only one of " + ", ".join(f"'{mode}'" for mode in modes) + "."
        )
    if modes and modes[0] != "--beams" and not replay_beams:
        raise click.UsageError(
            f"'{modes[0]}' needs the saved beam files of the frame with"
            " '--replay-beams'."
        )
    if beam_batch and not replay_beams:
        raise click.UsageError(
            "'--beam-batch' adds batches to the files of '--replay-beams'."
        )
    mode = modes[0] if modes else ("--replay-beams" if replay_beams else None)
    if mode is not None:
        conflicting = given_options(_MODE_CONFLICTS[mode])
        if conflicting:
            if mode == "--replay-beams":
                reason = (
                    "The beam files fix the camera, black hole and tracing"
                    " parameters, so"
                )
            else:
                reason = "These options don't apply:"
            raise click.UsageError(
                f"{reason} '{mode}' can't be combined with "
                + ", ".join(f"'{option}'" for option in conflicting)
                + "."
            )
    if beam_rank is not None and beam_rank >= beam_ranks:
        raise click.BadParameter(
            f"Must be less than '--beam-ranks' ({beam_ranks}).",
            param_hint="'--beam-rank'",
        )

    def load_baseline():
        try:
            beam_set = load_beams(replay_beams, manifests=beam_batch)
            check_beam_metadata(
                beam_set.metadata, expected_fingerprint=beam_fingerprint
            )
        except ValueError as error:
            raise click.ClickException(str(error))
        for provenance in beam_set.provenance:
            logger.info(
                f"Input {provenance.path}: batch {provenance.batch}, rank"
                f" {provenance.rank} of {provenance.num_ranks},"
                f" {provenance.num_rows} rows"
            )
        return beam_set

    if mode == "--plan-refinement":
        baseline = load_baseline()
        warn_escape_radius(baseline.metadata, logger)
        try:
            plan = plan_refinement(baseline)
        except ValueError as error:
            raise click.ClickException(str(error))
        for line in summarize_plan(plan, baseline):
            logger.info(line)
        if plan.fingerprint is None:
            logger.warning(
                "The beams aren't reusable (CacheReusable 0), so they can"
                " only be replayed, not refined."
            )
        if request_file is not None:
            try:
                write_plan(plan, request_file)
            except ValueError as error:
                raise click.ClickException(str(error))
            logger.info(f"Wrote the request file {request_file}.")
        logger.info("Dry run: nothing was traced or rendered.")
        return
    if mode == "--replay-beams":
        baseline = load_baseline()
        image = render_beam_set(baseline, quadrature)
        _log_beam_image(image)
        save_beam_image(output_prefix, image, exposure)
        save_sky_map(output_prefix + "_sky.png")
        logger.info(
            f"Wrote {output_prefix}.png (display), {output_prefix}_linear.npz"
            f" (linear image and masks) and {output_prefix}_sky.png (sky"
            " texture)."
        )
        return
    beam_only = given_options(
        [
            "beam_refinements",
            "quadrature",
            "exposure",
            "beam_fingerprint",
            "beam_batch",
            "request_file",
            "resume_rounds",
            "beam_ranks",
            "beam_rank",
        ]
    )
    if mode is None and beam_only:
        raise click.UsageError(
            ", ".join(f"'{option}'" for option in beam_only)
            + " need '--beams' or '--replay-beams'."
        )
    if beams:
        if beam_fingerprint is not None:
            raise click.UsageError(
                "'--beam-fingerprint' needs '--replay-beams'."
            )
        if kwargs["supersample"] != 1:
            raise click.BadParameter(
                "Beams integrate each pixel's footprint, so they don't"
                " supersample. Use '--quadrature' instead.",
                param_hint="'--supersample'",
            )
        if num_frames != 1:
            raise click.BadParameter(
                "'--beams' renders a single frame.",
                param_hint="'--num-frames'",
            )

    camera = scene_camera(
        mass=mass,
        spin=spin,
        distance=distance,
        inclination=inclination,
        azimuth=azimuth,
        bl_radial_direction=bl_radial_direction,
        velocity=velocity,
        observer=observer,
        projection=projection,
        fov=fov,
        angular_extent=angular_extent,
        resolution=resolution,
        escape_radius=kwargs["escape_radius"],
    )
    if mode in ("--resume-refinement", "--execute-request"):
        # Constructed only if a sample must be traced. Its configuration is
        # compared with the saved fingerprint before integrating.
        make_tracer = kerr_beam_tracer_factory(
            mass=mass,
            spin=spin,
            camera=camera,
            integration_time=kwargs["integration_time"],
            escape_radius=kwargs["escape_radius"],
            num_threads=kwargs["num_threads"],
        )
        if mode == "--execute-request":
            _execute_request_command(
                execute_request,
                load_baseline(),
                make_tracer,
                output_prefix,
                beam_ranks,
                beam_rank,
                replay_beams,
                beam_batch,
            )
            return
        _resume_command(
            load_baseline(),
            make_tracer,
            output_prefix,
            resume_rounds,
            beam_ranks,
            quadrature,
            exposure,
            replay_beams,
            beam_batch,
        )
        return
    if beams:
        beam_file_prefix = output_prefix + "_beams"
        for batch in range(beam_refinements + 1):
            file_name = beam_file_prefix + (
                ".h5" if batch == 0 else f"_batch{batch}.h5"
            )
            if os.path.exists(file_name):
                if not force:
                    raise click.ClickException(
                        f"The file '{file_name}' already exists. Use"
                        " '--force' to overwrite it."
                    )
                os.remove(file_name)
        image, file_names = render_black_hole_beams(
            mass=mass,
            spin=spin,
            camera=camera,
            integration_time=kwargs["integration_time"],
            escape_radius=kwargs["escape_radius"],
            num_threads=kwargs["num_threads"],
            beam_file_prefix=beam_file_prefix,
            refinements=beam_refinements,
            quadrature=tuple(quadrature),
        )
        save_beam_image(output_prefix, image, exposure)
        save_sky_map(output_prefix + "_sky.png")
        logger.info(
            f"Wrote {output_prefix}.png (display), {output_prefix}_linear.npz"
            f" (linear image and masks), {output_prefix}_sky.png (sky"
            f" texture) and {', '.join(file_names)} (beams). Replay with"
            " 'spectre render-black-hole "
            + " ".join(f"--replay-beams {name}" for name in file_names)
            + "'."
        )
        return
    if num_frames > 1:
        sky_rotations = _orbit_sky_rotations(
            mass, spin, camera, num_frames, frame_interval
        )
    elif frame_interval is not None:
        raise click.UsageError(
            "'--frame-interval' needs '--num-frames' larger than 1."
        )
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

    def save(file_name, image):
        if projection == "spherical":
            save_camera_sky(file_name, image, camera)
        else:
            plt.imsave(file_name, image)

    if num_frames == 1:
        save(output_prefix + ".png", output["image"])
        save(output_prefix + "_flat.png", output["flat_image"])
        written = [
            f"{output_prefix}.png (lensed)",
            f"{output_prefix}_flat.png (without the black hole)",
        ]
    else:
        camera = replace(camera, mass=mass, spin=spin)
        digits = max(4, len(str(num_frames - 1)))
        start = time.perf_counter()
        for frame, sky_rotation in enumerate(sky_rotations):
            images = (
                output
                if frame == 0
                else render_frame(
                    output["results"],
                    output["statuses"],
                    camera,
                    supersample=kwargs["supersample"],
                    sky_rotation=sky_rotation,
                )
            )
            save(
                f"{output_prefix}_frame{frame:0{digits}d}.png", images["image"]
            )
            save(
                f"{output_prefix}_flat_frame{frame:0{digits}d}.png",
                images["flat_image"],
            )
        logger.info(
            f"Rendered {num_frames} frames in"
            f" {time.perf_counter() - start:.1f} s"
        )
        last = f"{num_frames - 1:0{digits}d}"
        written = [
            (
                f"{output_prefix}_frame{0:0{digits}d}.png ..."
                f" {output_prefix}_frame{last}.png (lensed)"
            ),
            (
                f"{output_prefix}_flat_frame{0:0{digits}d}.png ..."
                f" {output_prefix}_flat_frame{last}.png (without the black"
                " hole)"
            ),
        ]
    save_sky_map(output_prefix + "_sky.png")
    written.append(f"{output_prefix}_sky.png (sky texture)")
    logger.info(f"Wrote {', '.join(written)}, and {h5_file} (ray data).")


if __name__ == "__main__":
    from spectre.support.Logging import configure_logging

    configure_logging(log_level=logging.INFO)
    render_black_hole_command(help_option_names=["-h", "--help"])
