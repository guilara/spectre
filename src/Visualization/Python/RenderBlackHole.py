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
from dataclasses import dataclass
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


def _require_ray_tracer():
    if ray_tracer is None:
        raise ImportError(
            "The module 'spectre.RayTracer' is not available. It is built "
            "only when SpECTRE is configured with Kokkos (SPECTRE_KOKKOS=ON). "
            "Build the 'PyRayTracer' target."
        )


@dataclass(frozen=True)
class CameraSetup:
    """A static camera at distance D and inclination i that looks at the origin.

    The camera sits at `D * (sin i, 0, cos i)`. Its `up` direction is
    perpendicular to the viewing direction and tilted toward +z, so the spin
    axis points up in the image, and `right = direction x up` as in
    `ray_tracing::Camera`.

    Attributes:
      distance: Coordinate distance D from the origin.
      inclination: Angle i between +z and the camera position in degrees.
      resolution: Number of rays (nx, ny) across the screen.
      projection: 'perspective' (pinhole camera with horizontal field of view
        'fov') or 'spherical' (equirectangular panorama covering
        'angular_extent').
      fov: Horizontal field of view of the perspective camera in degrees,
        0 < fov < 180. The vertical field of view follows from the aspect
        ratio so pixels are square.
      angular_extent: Longitudes and latitudes covered by the spherical
        camera in degrees, at most (360, 180).
    """

    distance: float
    inclination: float
    resolution: Tuple[int, int]
    projection: str = "perspective"
    fov: float = 30.0
    angular_extent: Tuple[float, float] = (360.0, 180.0)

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
        position = self.distance * np.array(
            [np.sin(inclination), 0.0, np.cos(inclination)]
        )
        direction = -position / np.linalg.norm(position)
        up = np.array([-np.cos(inclination), 0.0, np.sin(inclination)])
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

    def flat_space_view_directions(self):
        """Sky direction seen by each ray in flat space (N x 3 unit vectors).

        This is what the ray tracer finds without the black hole: rays are
        straight, so each ray sees the sky in its view direction nu. It uses
        the same camera geometry as `ray_tracing::Camera` in flat space:
        - perspective: nu ~ direction + xi tan(fov_x/2) right
          - eta tan(fov_y/2) up,
        - spherical: longitude lam = xi LON/2, latitude beta = -eta LAT/2, and
          nu = cos(beta) (cos(lam) direction + sin(lam) right) + sin(beta) up.
        """
        _, direction, up, right = self.geometry()
        xi, eta = self.screen_coordinates()
        if self.projection == "spherical":
            half_extent = np.radians(self.angular_extent) / 2.0
            lam = (xi * half_extent[0])[:, None]
            beta = (-eta * half_extent[1])[:, None]
            return (
                np.cos(beta)
                * (
                    np.cos(lam) * direction[None, :]
                    + np.sin(lam) * right[None, :]
                )
                + np.sin(beta) * up[None, :]
            )
        tan_half_fov = np.tan(np.radians(self.opening_angles()) / 2.0)
        nu = (
            direction[None, :]
            + (xi * tan_half_fov[0])[:, None] * right[None, :]
            - (eta * tan_half_fov[1])[:, None] * up[None, :]
        )
        return nu / np.linalg.norm(nu, axis=1)[:, None]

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
        )


# Sky texture: "paint swatches", tiles of 22.5 x 22.5 degrees (8 in theta, 16 in phi),
# each with its own color, separated by white borders. The borders of constant
# theta (horizontal in the sky map) have a black dashed line along their middle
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
    # The field of view only depends on the aspect ratio, so it doesn't change
    fine_camera = CameraSetup(
        distance=camera.distance,
        inclination=camera.inclination,
        resolution=tuple(supersample * n for n in image_resolution),
        projection=camera.projection,
        fov=camera.fov,
        angular_extent=camera.angular_extent,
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
    logger.info(
        f"Black hole (Kerr-Schild): M = {mass:g},"
        f" spin = {_fmt([0.0, 0.0, spin])}, at the origin"
    )
    logger.info(
        f"Camera (static, {camera.projection}): position {_fmt(position)}"
        f" ({camera.distance / mass:g} M, inclination"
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
    help="Coordinate distance of the camera from the black hole.",
)
@click.option(
    "--inclination",
    type=float,
    default=90.0,
    show_default=True,
    help=(
        "Angle between the spin axis and the camera position in degrees. "
        "90 is edge-on, 0 looks down the spin axis."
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
        "Rays moving outward beyond this radius are 'Escaped'. Must be larger "
        "than the distance."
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
    projection,
    fov,
    angular_extent,
    resolution,
    output_prefix,
    force,
    **kwargs,
):
    """Render a Kerr black hole in front of a textured sky

    Traces light rays backwards in time from a static camera through the
    analytic Kerr-Schild spacetime. The camera looks at the black hole from
    the given distance and inclination. Captured rays are black, escaped rays
    show the sky texture at infinity, and all other rays (time limit reached,
    failed) are mid-gray.
    """
    import matplotlib.pyplot as plt

    if kwargs["escape_radius"] <= distance:
        raise click.BadParameter(
            f"Must be larger than the distance ({distance:g}), but is"
            f" {kwargs['escape_radius']:g}.",
            param_hint="'--escape-radius'",
        )
    h5_file = output_prefix + ".h5"
    if os.path.exists(h5_file):
        if not force:
            raise click.ClickException(
                f"The file '{h5_file}' already exists. Use '--force' to"
                " overwrite it."
            )
        os.remove(h5_file)
    camera = CameraSetup(
        distance=distance,
        inclination=inclination,
        resolution=tuple(resolution),
        projection=projection,
        fov=fov,
        angular_extent=tuple(angular_extent),
    )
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
