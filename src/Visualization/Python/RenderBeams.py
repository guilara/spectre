# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Render images from light beams by integrating pixel footprints on the sky.

This opt-in renderer replays the beam tables that
`spectre.RayTracer.trace_beams` writes, or equivalent in-memory arrays, without
tracing rays. It needs only numpy; reading H5 files and checking fingerprints
import `spectre.RayTracer.ReadBeams`.

Input. Arrays keyed by the global pixel index `RayIndex` and the `SampleId`,
one row per sample (see `REQUIRED_ARRAYS`):

- RayStatus (n,): why the central ray stopped (`RayStatus` values)
- BeamValid (n,): the derivatives are available
- SkyDirection (n, 3): outward Cartesian source unit vector n
- SkyJacobian (n, 3, 2): Cartesian angular derivative S, S[i][A] = dn^i / dq^A
- PixelJacobian (n, 2, 2): pixel-to-angle matrix A, A[A][m] = dq^A / dp^m for
  pixel displacements p = (right, down)
- PixelOffset (n, 2), optional: offset of the sample from the center of its
  pixel in output pixels, zero by default

and metadata with at least `SchemaVersion`, `ResolutionRight`,
`ResolutionDown` and `NumRays`. Pixel g = i_x + N_x i_y is at row i_y and
column i_x of an image with its origin at the top left.

Footprint of an escaped sample with a valid beam. The oriented tangent basis
(e_1, e_2) at n projects the Cartesian axis least aligned with n (ties to the
lowest index) onto the tangent plane, normalizes it to e_1 and sets
e_2 = n x e_1. Then J_aA = e_a . S_A and T = J A map pixel displacements to
tangent displacements d = T p on the sky. With the singular value
decomposition T = U diag(s_1, s_2) V^T, s_1 >= s_2, the filter disk of radius
R maps to an ellipse with semiaxes R s_i along the columns of U. Degenerate
maps (s_2 <= s_1 / max_condition_number) and narrow axes R s_2 below the sky
resolution are flagged before T is inverted, and flagged samples have no
inverse.

Pixel flux. With nodes p_jk = r_j (cos phi_k, sin phi_k) in (right, down)
pixels, r_j = R sqrt((j + 1/2) / N_r), phi_k = 2 pi (k + 1/2) / N_phi for
j = 0, ..., N_r - 1 and k = 0, ..., N_phi - 1, weights
w_jk = exp(-4 |p_jk|^2 / R^2) and R = 2, the linear flux of a pixel is

    F = |det A| sum_jk w_jk I(x_jk) / sum_jk w_jk,

where I is the linear sky intensity and x = n cos|d| + e_a d_a sin|d| / |d|
(the ratio is one at d = 0) for d = T (p - o). Each node takes n, T and the
offset o of the nearest sample of its pixel, so a pixel with one central sample
uses its own linear map. There is no extra magnification factor: lensing
conserves the surface brightness, and |det A| is the solid angle of the pixel
at the camera.

Classification:

- Nodes of captured samples contribute zero flux, so a fully captured pixel
  has zero flux.
- A pixel with a failed, time-limited or outside-background sample, or an
  escaped sample without derivatives, is masked, with NaN flux.
- A pixel with a single sample whose filter disk contains both captured and
  escaped samples (of it or its neighbors) lies on a shadow edge. It is not
  classified. Instead it requests subdivision (`subdivision_samples`), and
  once subdivided its nodes are split between its samples.
  `subdivision_requests` evaluates this rule without rendering, and
  `BeamRefinement` uses it to resume refinement of saved beams.

The linear image stays unmodified for later additions such as stars;
`display_image` makes a separate tone-mapped and sRGB-encoded copy.

Example: replay saved beams, refine shadow edges and display:

    from spectre.Visualization.RenderBeams import (
        display_image, read_beam_files, render_beams, subdivision_samples)

    arrays, metadata = read_beam_files(["Beams.h5", "Beams_batch1.h5"])
    image = render_beams(arrays, metadata, sky=lambda x: 1.0 + x[:, 2],
                         expected_fingerprint=cached_fingerprint)
    if len(image.subdivision_requests) > 0:
        ray_indices, pixel_offsets, sample_ids = subdivision_samples(
            arrays, image.subdivision_requests)
        # Trace these as a new batch with `trace_beams` and replay again
    flux = image.linear  # unmodified, e.g. to add stars later
    picture = display_image(image, exposure=1.0)

or from the command line:

    spectre render-black-hole --replay-beams Beams_beams.h5 \\
        --replay-beams Beams_beams_batch1.h5 -o Replay
"""

from dataclasses import dataclass
from typing import Callable, Dict, Iterable, Optional, Sequence, Tuple

import numpy as np

SCHEMA_VERSION = 1

# `RayStatus` values
TIME_LIMIT_REACHED = 0
ESCAPED = 1
CAPTURED = 2
OUTSIDE_BACKGROUND = 3
FAILED = 4
# `LightBeamStatus` values used by the synthetic fixtures
VALID_BEAM_REASON = 0
MISSING_BEAM_REASON = 2
UNAVAILABLE_BEAM_REASON = 5

FILTER_RADIUS = 2.0
NUM_RADIAL = 8
NUM_AZIMUTHAL = 16
SUBDIVISION_FACTOR = 3
MAX_CONDITION_NUMBER = 1e8

# Required arrays and their trailing shapes
REQUIRED_ARRAYS = {
    "RayIndex": (),
    "SampleId": (),
    "RayStatus": (),
    "BeamValid": (),
    "SkyDirection": (3,),
    "SkyJacobian": (3, 2),
    "PixelJacobian": (2, 2),
}
REQUIRED_METADATA = (
    "SchemaVersion",
    "ResolutionRight",
    "ResolutionDown",
    "NumRays",
)
# Metadata entries that describe how the work was split, not what was traced
PARTITION_METADATA = (
    "Rank",
    "NumRanks",
    "NumSamples",
    "Batch",
    "Batches",
    "CacheKey",
)

# Image masks of `render_beams`
MASKS = (
    "escaped",
    "captured",
    "mixed",
    "failed",
    "time_limit_reached",
    "unavailable",
    "missing",
    "needs_subdivision",
    "degenerate",
    "unresolved",
    "masked",
)

# Sample classes
_ESCAPED = 0
_CAPTURED = 1
_FAILED = 2
_TIME_LIMIT = 3
_UNAVAILABLE = 4


@dataclass(frozen=True)
class BeamImage:
    """Linear image rendered from beams, with masks kept apart from color.

    Attributes:
      linear: Linear pixel flux (ny, nx, C), read-only. NaN where masked.
      pixel_solid_angle: |det A| of each pixel (ny, nx), NaN if unknown.
      masks: Boolean images (ny, nx) named in `MASKS`. 'masked' is the union
        of the pixels without flux: failed, time_limit_reached, unavailable,
        missing and needs_subdivision.
      subdivision_requests: Global pixel indices that need subdivision.
      footprints: Per-row footprints (see `pixel_footprints`) of `rows`.
      rows: The checked sample arrays, sorted by (RayIndex, SampleId).
      metadata: The beam metadata.
      quadrature: (N_r, N_phi, R).
    """

    linear: np.ndarray
    pixel_solid_angle: np.ndarray
    masks: Dict[str, np.ndarray]
    subdivision_requests: np.ndarray
    footprints: Dict[str, np.ndarray]
    rows: Dict[str, np.ndarray]
    metadata: Dict
    quadrature: Tuple[int, int, float]


def oriented_source_basis(n) -> Tuple[np.ndarray, np.ndarray]:
    """Oriented tangent basis (e_1, e_2) at the unit vectors n (..., 3).

    b is the unit Cartesian axis with the smallest |n^k| (ties to the lowest
    k), e_1 = (b - n (n . b)) / |b - n (n . b)| and e_2 = n x e_1. Same as
    `spectre.RayTracer.ReadBeams.oriented_source_basis`.
    """
    n = np.asarray(n, dtype=float)
    # np.argmin returns the first index on ties
    axis = np.argmin(np.abs(n), axis=-1)[..., np.newaxis]
    b = np.zeros_like(n)
    np.put_along_axis(b, axis, 1.0, axis=-1)
    e1 = b - n * np.take_along_axis(n, axis, axis=-1)
    e1 = e1 / np.linalg.norm(e1, axis=-1, keepdims=True)
    return e1, np.cross(n, e1)


def pixel_footprints(
    sky_direction,
    sky_jacobian,
    pixel_jacobian,
    filter_radius: float = FILTER_RADIUS,
    max_condition_number: float = MAX_CONDITION_NUMBER,
    sky_resolution: Optional[float] = None,
) -> Dict[str, np.ndarray]:
    """Sky footprints of the pixel filter of each sample.

    Arguments:
      sky_direction: Source unit vectors n (m, 3).
      sky_jacobian: Cartesian angular derivatives S (m, 3, 2).
      pixel_jacobian: Pixel-to-angle matrices A (m, 2, 2).
      filter_radius: Radius R of the filter disk in pixels.
      max_condition_number: Flag maps with s_1 / s_2 at least this large as
        degenerate.
      sky_resolution: Flag narrow axes R s_2 below this angle (radians) as
        unresolved. None disables the check.

    Returns: A dictionary of per-row arrays:
      - Basis (m, 2, 3): e_1 and e_2
      - AngularJacobian (m, 2, 2): J
      - SkyMap (m, 2, 2): T = J A
      - SingularValues (m, 2): s_1 >= s_2
      - Semiaxes (m, 2): R s_1 and R s_2 in radians
      - SkyAxes (m, 2, 2): U, whose columns are the semiaxes in the basis e_a
      - PixelAxes (m, 2, 2): V, whose columns are the matching pixel
        directions
      - SemiaxisDirections (m, 2, 3): Cartesian unit vectors of the semiaxes
      - Parity (m,): sign of det T
      - Degenerate (m,): non-finite, zero or ill-conditioned T
      - Unresolved (m,): R s_2 below the sky resolution
      - InverseSkyMap (m, 2, 2): T^-1, NaN where Degenerate or Unresolved
    """
    n = np.asarray(sky_direction, dtype=float).reshape(-1, 3)
    sky_jacobian = np.asarray(sky_jacobian, dtype=float).reshape(-1, 3, 2)
    pixel_jacobian = np.asarray(pixel_jacobian, dtype=float).reshape(-1, 2, 2)
    if not len(n) == len(sky_jacobian) == len(pixel_jacobian):
        raise ValueError(
            f"Got {len(n)} source directions, {len(sky_jacobian)} sky "
            f"Jacobians and {len(pixel_jacobian)} pixel Jacobians."
        )
    num_rows = len(n)
    e1, e2 = oriented_source_basis(n)
    basis = np.stack([e1, e2], axis=-2)
    angular_jacobian = np.einsum("rai,riA->raA", basis, sky_jacobian)
    sky_map = angular_jacobian @ pixel_jacobian
    finite = np.all(np.isfinite(sky_map), axis=(1, 2)) & np.all(
        np.isfinite(basis), axis=(1, 2)
    )
    sky_axes = np.full((num_rows, 2, 2), np.nan)
    singular_values = np.full((num_rows, 2), np.nan)
    pixel_axes_transposed = np.full((num_rows, 2, 2), np.nan)
    if np.any(finite):
        (
            sky_axes[finite],
            singular_values[finite],
            pixel_axes_transposed[finite],
        ) = np.linalg.svd(sky_map[finite])
    degenerate = ~finite
    degenerate[finite] = ~(singular_values[finite, 0] > 0.0) | (
        singular_values[finite, 1] * max_condition_number
        <= singular_values[finite, 0]
    )
    semiaxes = filter_radius * singular_values
    unresolved = np.zeros(num_rows, dtype=bool)
    if sky_resolution is not None:
        unresolved[finite] = semiaxes[finite, 1] < sky_resolution
    invertible = ~degenerate & ~unresolved
    inverse = np.full((num_rows, 2, 2), np.nan)
    if np.any(invertible):
        inverse[invertible] = np.linalg.inv(sky_map[invertible])
    parity = np.full(num_rows, np.nan)
    parity[finite] = np.sign(np.linalg.det(sky_map[finite]))
    return {
        "Basis": basis,
        "AngularJacobian": angular_jacobian,
        "SkyMap": sky_map,
        "SingularValues": singular_values,
        "Semiaxes": semiaxes,
        "SkyAxes": sky_axes,
        "PixelAxes": np.swapaxes(pixel_axes_transposed, -1, -2),
        "SemiaxisDirections": np.einsum("rai,raA->rAi", basis, sky_axes),
        "Parity": parity,
        "Degenerate": degenerate,
        "Unresolved": unresolved,
        "InverseSkyMap": inverse,
    }


def quadrature_nodes(
    num_radial: int = NUM_RADIAL,
    num_azimuthal: int = NUM_AZIMUTHAL,
    radius: float = FILTER_RADIUS,
) -> Tuple[np.ndarray, np.ndarray]:
    """Nodes p_jk (N_r N_phi, 2) in (right, down) pixels and the weights
    w_jk = exp(-4 |p_jk|^2 / R^2) of the pixel filter, radial index outer."""
    if int(num_radial) != num_radial or num_radial < 1:
        raise ValueError(f"Need N_r >= 1 radial nodes, got {num_radial}.")
    if int(num_azimuthal) != num_azimuthal or num_azimuthal < 1:
        raise ValueError(
            f"Need N_phi >= 1 azimuthal nodes, got {num_azimuthal}."
        )
    if not radius > 0.0:
        raise ValueError(f"The filter radius must be positive, got {radius}.")
    r = radius * np.sqrt((np.arange(num_radial) + 0.5) / num_radial)
    phi = 2.0 * np.pi * (np.arange(num_azimuthal) + 0.5) / num_azimuthal
    nodes = np.stack(
        [np.outer(r, np.cos(phi)), np.outer(r, np.sin(phi))], axis=-1
    ).reshape(-1, 2)
    weights = np.exp(-4.0 * np.sum(nodes**2, axis=-1) / radius**2)
    return nodes, weights


def sky_point(n, basis, d) -> np.ndarray:
    """The sky direction n cos|d| + e_a d_a sin|d| / |d| at the tangent
    displacement d (..., 2) from n (..., 3) in the basis (..., 2, 3)."""
    n = np.asarray(n, dtype=float)
    d = np.asarray(d, dtype=float)
    norm = np.linalg.norm(d, axis=-1)
    # np.sinc(x) = sin(pi x) / (pi x) is one at zero
    ratio = np.sinc(norm / np.pi)
    tangent = np.einsum("...a,...ai->...i", d, basis)
    return n * np.cos(norm)[..., np.newaxis] + tangent * ratio[..., np.newaxis]


def _same_value(lhs, rhs) -> bool:
    if isinstance(lhs, str) or isinstance(rhs, str):
        return lhs == rhs
    try:
        lhs, rhs = float(lhs), float(rhs)
    except (TypeError, ValueError):
        return bool(np.all(np.asarray(lhs) == np.asarray(rhs)))
    return lhs == rhs or (np.isnan(lhs) and np.isnan(rhs))


def check_beam_metadata(
    metadata: Dict,
    expected_fingerprint: Optional[str] = None,
    expected_metadata: Optional[Dict] = None,
) -> Tuple[int, int]:
    """Check beam metadata before reusing the beams. Returns (N_x, N_y).

    Arguments:
      metadata: The beam metadata.
      expected_fingerprint: If given, the cache fingerprint
        (`spectre.RayTracer.ReadBeams.fingerprint`) the beams must have.
      expected_metadata: Entries the metadata must have, e.g. a projection.

    Raises `ValueError` if an entry is missing or inconsistent, if the schema
    version differs, if the image covers only the upper half, or if the
    expected entries or fingerprint differ.
    """
    missing = [key for key in REQUIRED_METADATA if key not in metadata]
    if missing:
        raise ValueError(f"The beam metadata lacks the entries {missing}.")
    if metadata["SchemaVersion"] != SCHEMA_VERSION:
        raise ValueError(
            f"The beams have schema version {metadata['SchemaVersion']}, "
            f"expected {SCHEMA_VERSION}."
        )
    resolution = []
    for key in ("ResolutionRight", "ResolutionDown"):
        value = metadata[key]
        if not (
            np.isfinite(value) and float(value) == int(value) and value >= 1
        ):
            raise ValueError(f"The beam metadata has {key} = {value}.")
        resolution.append(int(value))
    nx, ny = resolution
    if metadata.get("OnlyUpperHalf", 0) != 0:
        raise ValueError(
            "The beams cover only the upper half of the image, which the "
            "renderer doesn't support."
        )
    if metadata["NumRays"] != nx * ny:
        raise ValueError(
            f"The beam metadata has NumRays = {metadata['NumRays']}, but the "
            f"resolution {nx} x {ny} has {nx * ny} pixels."
        )
    for key, value in (expected_metadata or {}).items():
        if key not in metadata or not _same_value(metadata[key], value):
            raise ValueError(
                f"The beam metadata has {key} = {metadata.get(key)}, "
                f"expected {value}."
            )
    if expected_fingerprint is not None:
        from spectre.RayTracer.ReadBeams import fingerprint

        actual = fingerprint(metadata)
        if actual is None:
            raise ValueError(
                "Cache reuse is unavailable for these beams: the background "
                f"'{metadata.get('Background')}' isn't identified "
                "specifically."
            )
        if actual != expected_fingerprint:
            raise ValueError(
                f"The beams have a different fingerprint ({actual}) than "
                f"expected ({expected_fingerprint})."
            )
    return nx, ny


def wraps_horizontally(metadata: Dict) -> bool:
    """Whether the left and right edges of the image meet: a spherical
    projection over 360 degrees of longitude."""
    if metadata.get("Projection") != "Spherical(AngularExtent)":
        return False
    longitude = metadata.get("ProjectionParameter0", np.nan)
    if not 0 < longitude <= 360:
        raise ValueError(f"Longitude {longitude} outside (0, 360] degrees")
    # Camera::screen_direction compares the original degrees before conversion.
    return longitude == 360.0


def check_beam_arrays(
    arrays: Dict[str, np.ndarray], num_rays: int
) -> Dict[str, np.ndarray]:
    """Check the sample arrays and return the fields the renderer uses,
    sorted by (RayIndex, SampleId). PixelOffset defaults to zero.

    Raises `ValueError` if a required field is missing or has the wrong shape,
    if a ray index is out of range, or if a key (RayIndex, SampleId) repeats.
    """
    missing = [name for name in REQUIRED_ARRAYS if name not in arrays]
    if missing:
        raise ValueError(f"The beam arrays lack the required fields {missing}.")
    num_rows = len(np.asarray(arrays["RayIndex"]).reshape(-1))
    fields = dict(REQUIRED_ARRAYS, PixelOffset=(2,))
    rows = {}
    for name, shape in fields.items():
        if name == "PixelOffset" and name not in arrays:
            rows[name] = np.zeros((num_rows, 2))
            continue
        values = np.asarray(arrays[name])
        if values.shape != (num_rows,) + shape:
            raise ValueError(
                f"The beam array '{name}' has shape {values.shape}, expected "
                f"{(num_rows,) + shape}."
            )
        rows[name] = values
    for name in ("RayIndex", "SampleId"):
        values = rows[name]
        if not np.all(
            np.isfinite(values)
            & (values >= 0)
            & (values < 2**63)
            & (np.round(values) == values)
        ):
            raise ValueError(f"The beam array '{name}' must hold indices.")
        rows[name] = values.astype(np.int64)
    if not np.all(np.isfinite(rows["PixelOffset"])):
        raise ValueError("The pixel offsets must be finite.")
    out_of_range = rows["RayIndex"] >= num_rays
    if np.any(out_of_range):
        raise ValueError(
            f"Ray indices {np.unique(rows['RayIndex'][out_of_range])} exceed "
            f"the {num_rays} pixels of the image."
        )
    if not np.all(np.isin(rows["BeamValid"], [0, 1])):
        raise ValueError("BeamValid must contain only zero or one.")
    if not np.all(
        np.isin(
            rows["RayStatus"],
            [TIME_LIMIT_REACHED, ESCAPED, CAPTURED, OUTSIDE_BACKGROUND, FAILED],
        )
    ):
        raise ValueError("Unknown RayStatus.")
    rows["RayStatus"] = rows["RayStatus"].astype(np.int64)
    rows["BeamValid"] = rows["BeamValid"].astype(bool)
    for name in ("SkyDirection", "SkyJacobian", "PixelJacobian", "PixelOffset"):
        rows[name] = rows[name].astype(float)
    valid = (rows["RayStatus"] == ESCAPED) & rows["BeamValid"]
    norms = np.linalg.norm(rows["SkyDirection"][valid], axis=-1)
    if not np.allclose(norms, 1.0, rtol=1e-7, atol=0.0):
        raise ValueError("Valid escapes require unit SkyDirection vectors.")
    order = np.lexsort((rows["SampleId"], rows["RayIndex"]))
    rows = {name: values[order] for name, values in rows.items()}
    repeated = (rows["RayIndex"][1:] == rows["RayIndex"][:-1]) & (
        rows["SampleId"][1:] == rows["SampleId"][:-1]
    )
    if np.any(repeated):
        row = np.nonzero(repeated)[0][0]
        raise ValueError(
            "The composite keys (RayIndex, SampleId) repeat: "
            f"({rows['RayIndex'][row]}, {rows['SampleId'][row]})."
        )
    return rows


def _sample_classes(rows, footprints) -> np.ndarray:
    status = rows["RayStatus"]
    has_footprint = np.all(np.isfinite(footprints["SkyMap"]), axis=(1, 2)) & (
        np.all(np.isfinite(rows["SkyDirection"]), axis=1)
    )
    classes = np.full(len(status), _FAILED)
    classes[status == TIME_LIMIT_REACHED] = _TIME_LIMIT
    classes[status == CAPTURED] = _CAPTURED
    escaped = status == ESCAPED
    classes[escaped] = _UNAVAILABLE
    classes[escaped & rows["BeamValid"] & has_footprint] = _ESCAPED
    return classes


def _disk_contains(rows, selected, resolution, radius, wrap) -> np.ndarray:
    """Whether a selected sample lies in the filter disk of each pixel."""
    nx, ny = resolution
    result = np.zeros((ny, nx), dtype=bool)
    if not np.any(selected):
        return result
    ray_index = rows["RayIndex"][selected]
    offset = rows["PixelOffset"][selected]
    column = ray_index % nx
    row = ray_index // nx
    reach = int(np.ceil(radius + np.max(np.abs(offset))))
    for dy in range(-reach, reach + 1):
        for dx in range(-reach, reach + 1):
            # Distance from the center of pixel (column + dx, row + dy)
            inside = (offset[:, 0] - dx) ** 2 + (
                offset[:, 1] - dy
            ) ** 2 <= radius**2 * (1.0 + 1e-12)
            target_column = column + dx
            target_row = row + dy
            if wrap:
                target_column = target_column % nx
            else:
                inside &= (target_column >= 0) & (target_column < nx)
            inside &= (target_row >= 0) & (target_row < ny)
            result[target_row[inside], target_column[inside]] = True
    return result


def _pixel_groups(rows) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pixels with samples, the first row of each and its number of rows."""
    return np.unique(rows["RayIndex"], return_index=True, return_counts=True)


def _invalid_pixels(classes, first) -> Dict[str, np.ndarray]:
    """Pixels with a failed, time-limited or unavailable sample. A coarse
    quadrature can miss such a sample, so every sample counts."""

    def any_sample(flag):
        return np.logical_or.reduceat(flag, first)

    return {
        "failed": any_sample(classes == _FAILED),
        "time_limit_reached": any_sample(classes == _TIME_LIMIT),
        "unavailable": any_sample(classes == _UNAVAILABLE),
    }


def _needs_subdivision(
    rows, classes, pixels, counts, masked, resolution, filter_radius, wrap
) -> np.ndarray:
    """The shadow-edge rule: a pixel with a single sample whose filter disk
    contains captured and escaped samples, and without invalid samples."""
    shadow_edge = _disk_contains(
        rows, classes == _CAPTURED, resolution, filter_radius, wrap
    ) & _disk_contains(
        rows, classes == _ESCAPED, resolution, filter_radius, wrap
    )
    return (counts == 1) & shadow_edge.reshape(-1)[pixels] & ~masked


def subdivision_requests(
    arrays: Dict[str, np.ndarray],
    metadata: Dict,
    filter_radius: float = FILTER_RADIUS,
) -> np.ndarray:
    """Global pixel indices that need subdivision, without rendering.

    This is the rule `render_beams` reports as `subdivision_requests` (see the
    module documentation): a pixel with a single sample whose filter disk
    contains captured and escaped samples of it or its neighbors (wrapping at
    a 360-degree spherical seam), unless it has a failed, time-limited,
    outside-background or unavailable sample. It needs neither a sky nor a
    quadrature, so it is the same for every '--quadrature', and it doesn't
    depend on whether the image masks the pixel. Captured and escaped central
    samples can both need subdivision.
    """
    nx, ny = check_beam_metadata(metadata)
    rows = check_beam_arrays(arrays, nx * ny)
    if len(rows["RayIndex"]) == 0:
        return np.zeros(0, dtype=np.int64)
    footprints = pixel_footprints(
        rows["SkyDirection"],
        rows["SkyJacobian"],
        rows["PixelJacobian"],
        filter_radius=filter_radius,
    )
    classes = _sample_classes(rows, footprints)
    pixels, first, counts = _pixel_groups(rows)
    invalid = _invalid_pixels(classes, first)
    masked = (
        invalid["failed"]
        | invalid["time_limit_reached"]
        | invalid["unavailable"]
    )
    return pixels[
        _needs_subdivision(
            rows,
            classes,
            pixels,
            counts,
            masked,
            (nx, ny),
            filter_radius,
            wraps_horizontally(metadata),
        )
    ]


def _node_owners(rows, first, counts, nodes) -> np.ndarray:
    """The row (pixels, nodes) whose sample is nearest to each node of each
    pixel group (`_pixel_groups`). Ties go to the lowest SampleId."""
    owner = np.repeat(first[:, np.newaxis], len(nodes), axis=1)
    for pixel in np.nonzero(counts > 1)[0]:
        group = slice(first[pixel], first[pixel] + counts[pixel])
        distance = np.sum(
            (nodes[np.newaxis] - rows["PixelOffset"][group, np.newaxis]) ** 2,
            axis=-1,
        )
        owner[pixel] = first[pixel] + np.argmin(distance, axis=0)
    return owner


def _solid_angle_rows(rows, classes) -> np.ndarray:
    """The row of each pixel group whose |det A| is the pixel's solid angle:
    the sample nearest to the pixel center, preferring escaped samples and
    finite A."""
    pixel_jacobian_finite = np.all(
        np.isfinite(rows["PixelJacobian"]), axis=(1, 2)
    )
    preference = np.lexsort(
        (
            np.arange(len(classes)),
            np.sum(rows["PixelOffset"] ** 2, axis=-1),
            ~pixel_jacobian_finite,
            classes != _ESCAPED,
            rows["RayIndex"],
        )
    )
    _, chosen = np.unique(rows["RayIndex"][preference], return_index=True)
    return preference[chosen]


def _evaluate_sky(sky: Callable, directions: np.ndarray) -> np.ndarray:
    values = np.asarray(sky(directions.copy()), dtype=float)
    if values.ndim == 1:
        values = values[:, np.newaxis]
    if values.ndim != 2 or values.shape[0] != len(directions):
        raise ValueError(
            "The sky must return one intensity or one row of channels per "
            f"direction, i.e. shape ({len(directions)},) or "
            f"({len(directions)}, C), but returned shape {values.shape}."
        )
    if not np.all(np.isfinite(values)):
        raise ValueError("The sky returned non-finite intensities.")
    return values


def render_beams(
    arrays: Dict[str, np.ndarray],
    metadata: Dict,
    sky: Callable[[np.ndarray], np.ndarray],
    num_radial: int = NUM_RADIAL,
    num_azimuthal: int = NUM_AZIMUTHAL,
    filter_radius: float = FILTER_RADIUS,
    expected_fingerprint: Optional[str] = None,
    expected_metadata: Optional[Dict] = None,
    max_condition_number: float = MAX_CONDITION_NUMBER,
    sky_resolution: Optional[float] = None,
) -> BeamImage:
    """Render the linear image of the beams against a sky.

    Arguments:
      arrays, metadata: Saved geometry, e.g. from `read_beam_files`,
        `spectre.RayTracer.trace_beams` or `synthetic_beams`.
      sky: Linear sky intensity I(x) at the unit directions x (m, 3), with
        shape (m,) or (m, C). It is called once with all directions,
        possibly none.
      num_radial, num_azimuthal: Quadrature counts N_r and N_phi.
      filter_radius: Radius R of the filter disk in pixels.
      expected_fingerprint, expected_metadata: Checked before the beams are
        reused (see `check_beam_metadata`).
      max_condition_number, sky_resolution: Footprint flags (see
        `pixel_footprints`).

    Returns: A `BeamImage`. See the module documentation for the flux and the
    classification.
    """
    nx, ny = check_beam_metadata(
        metadata,
        expected_fingerprint=expected_fingerprint,
        expected_metadata=expected_metadata,
    )
    nodes, weights = quadrature_nodes(num_radial, num_azimuthal, filter_radius)
    rows = check_beam_arrays(arrays, nx * ny)
    footprints = pixel_footprints(
        rows["SkyDirection"],
        rows["SkyJacobian"],
        rows["PixelJacobian"],
        filter_radius=filter_radius,
        max_condition_number=max_condition_number,
        sky_resolution=sky_resolution,
    )
    classes = _sample_classes(rows, footprints)
    num_pixels = nx * ny
    num_nodes = len(nodes)

    pixels, first, counts = _pixel_groups(rows)
    owner = _node_owners(rows, first, counts, nodes)
    node_class = classes[owner]

    # Linear sky at the escaped nodes
    pixel_index, node_index = np.nonzero(node_class == _ESCAPED)
    row = owner[pixel_index, node_index]
    displacement = np.einsum(
        "rab,rb->ra",
        footprints["SkyMap"][row],
        nodes[node_index] - rows["PixelOffset"][row],
    )
    intensity = _evaluate_sky(
        sky,
        sky_point(
            rows["SkyDirection"][row], footprints["Basis"][row], displacement
        ),
    )
    num_channels = intensity.shape[1]
    node_values = np.zeros((len(pixels), num_nodes, num_channels))
    node_values[pixel_index, node_index] = intensity
    average = np.einsum("n,pnc->pc", weights, node_values) / np.sum(weights)

    solid_angle = np.abs(
        np.linalg.det(rows["PixelJacobian"][_solid_angle_rows(rows, classes)])
    )

    def any_node(sample_class):
        return np.any(node_class == sample_class, axis=1)

    escaped = any_node(_ESCAPED)
    captured = any_node(_CAPTURED)

    def any_sample(flag):
        return np.logical_or.reduceat(flag, first)

    invalid = _invalid_pixels(classes, first)
    failed = invalid["failed"]
    time_limit = invalid["time_limit_reached"]
    unavailable = invalid["unavailable"]
    masked = failed | time_limit | unavailable
    # Same rule as `subdivision_requests`
    needs_subdivision = _needs_subdivision(
        rows,
        classes,
        pixels,
        counts,
        masked,
        (nx, ny),
        filter_radius,
        wraps_horizontally(metadata),
    )
    classified = ~masked & ~needs_subdivision
    flux = np.where(
        escaped[:, np.newaxis], solid_angle[:, np.newaxis] * average, 0.0
    )
    flux[~classified] = np.nan

    def row_flag(flag):
        return any_sample(flag & (classes == _ESCAPED))

    def image(values, fill):
        result = np.full((num_pixels,) + values.shape[1:], fill, values.dtype)
        result[pixels] = values
        return result.reshape((ny, nx) + values.shape[1:])

    masks = {
        "escaped": image(classified & escaped & ~captured, False),
        "captured": image(classified & captured & ~escaped, False),
        "mixed": image(classified & captured & escaped, False),
        "failed": image(failed, False),
        "time_limit_reached": image(time_limit, False),
        "unavailable": image(unavailable, False),
        "missing": image(np.zeros(len(pixels), dtype=bool), True),
        "needs_subdivision": image(needs_subdivision, False),
        "degenerate": image(row_flag(footprints["Degenerate"]), False),
        "unresolved": image(row_flag(footprints["Unresolved"]), False),
    }
    masks["masked"] = (
        masks["failed"]
        | masks["time_limit_reached"]
        | masks["unavailable"]
        | masks["missing"]
        | masks["needs_subdivision"]
    )
    linear = image(flux, np.nan)
    linear.flags.writeable = False
    return BeamImage(
        linear=linear,
        pixel_solid_angle=image(solid_angle, np.nan),
        masks=masks,
        subdivision_requests=pixels[needs_subdivision],
        footprints=footprints,
        rows=rows,
        metadata=dict(metadata),
        quadrature=(int(num_radial), int(num_azimuthal), float(filter_radius)),
    )


# Names of the sample classes, indexed by the class codes of
# `NodeDiagnostics.node_class`
SAMPLE_CLASSES = (
    "escaped",
    "captured",
    "failed",
    "time_limit_reached",
    "unavailable",
)
# Class code of nodes of pixels without samples
MISSING_CLASS = len(SAMPLE_CLASSES)


@dataclass(frozen=True)
class NodeDiagnostics:
    """What `render_beams` does at each quadrature node of selected pixels.

    Attributes (p selected pixels, q nodes):
      ray_indices: Global pixel indices (p,).
      nodes, weights: Node offsets p_q (q, 2) in (right, down) pixels and
        weights w_q (q,) of `quadrature_nodes`.
      owner_row: Row of `BeamImage.rows` whose sample the node takes (p, q),
        -1 for pixels without samples.
      sample_id, owner_offset, ray_status: SampleId (p, q), PixelOffset o_s
        (p, q, 2) and RayStatus (p, q) of that sample (-1 or NaN if missing).
      node_class: Class code (p, q), an index into `SAMPLE_CLASSES`, or
        `MISSING_CLASS`.
      displacement: Tangent displacement d_q = T_s (p_q - o_s) (p, q, 2) of
        the nodes of escaped samples, NaN otherwise.
      extent: D_q = |d_q| (p, q) before the exponential map, NaN unless
        escaped.
      direction: Reconstructed sky direction n_b (p, q, 3) that the sky is
        evaluated at, NaN unless escaped.
      degenerate, unresolved: Footprint flags of the owning sample (p, q).
      solid_angle: Representative solid angle |det A| of each pixel (p,).
    """

    ray_indices: np.ndarray
    nodes: np.ndarray
    weights: np.ndarray
    owner_row: np.ndarray
    sample_id: np.ndarray
    owner_offset: np.ndarray
    ray_status: np.ndarray
    node_class: np.ndarray
    displacement: np.ndarray
    extent: np.ndarray
    direction: np.ndarray
    degenerate: np.ndarray
    unresolved: np.ndarray
    solid_angle: np.ndarray


def beam_node_diagnostics(image: BeamImage, ray_indices) -> NodeDiagnostics:
    """Per-node diagnostics of `render_beams` at the given pixels.

    Uses the checked rows and footprints stored in the rendered image and the
    same helpers as `render_beams` (nearest sample of the pixel, ties to the
    lowest SampleId, d = T (p - o) and `sky_point`), so the flux of a pixel
    is reproduced as |det A| sum_q w_q I(n_b,q) / sum_q w_q over its escaped
    nodes. Collecting diagnostics doesn't change the image.
    """
    num_radial, num_azimuthal, filter_radius = image.quadrature
    nodes, weights = quadrature_nodes(num_radial, num_azimuthal, filter_radius)
    rows = image.rows
    footprints = image.footprints
    ray_indices = np.asarray(ray_indices, dtype=np.int64).reshape(-1)
    num_selected = len(ray_indices)
    num_nodes = len(nodes)
    owner_row = np.full((num_selected, num_nodes), -1, dtype=np.int64)
    if len(rows["RayIndex"]) > 0 and num_selected > 0:
        classes = _sample_classes(rows, footprints)
        pixels, first, counts = _pixel_groups(rows)
        group = np.searchsorted(pixels, ray_indices)
        present = (group < len(pixels)) & (
            pixels[np.minimum(group, len(pixels) - 1)] == ray_indices
        )
        if np.any(present):
            owner_row[present] = _node_owners(
                rows, first[group[present]], counts[group[present]], nodes
            )
    else:
        classes = np.zeros(0, dtype=np.int64)
    has_owner = owner_row >= 0
    safe_row = np.where(has_owner, owner_row, 0)

    def take(values, fill):
        if len(values) == 0:
            return np.full(owner_row.shape + values.shape[1:], fill)
        result = values[safe_row].astype(
            float if isinstance(fill, float) else values.dtype
        )
        result[~has_owner] = fill
        return result

    node_class = np.where(
        has_owner, classes[safe_row] if len(classes) else 0, MISSING_CLASS
    )
    escaped = node_class == _ESCAPED
    owner_offset = take(rows["PixelOffset"], np.nan)
    displacement = np.full((num_selected, num_nodes, 2), np.nan)
    direction = np.full((num_selected, num_nodes, 3), np.nan)
    if np.any(escaped):
        row = owner_row[escaped]
        node_index = np.nonzero(escaped)[1]
        displacement[escaped] = np.einsum(
            "rab,rb->ra",
            footprints["SkyMap"][row],
            nodes[node_index] - rows["PixelOffset"][row],
        )
        direction[escaped] = sky_point(
            rows["SkyDirection"][row],
            footprints["Basis"][row],
            displacement[escaped],
        )
    solid_angle = np.full(num_selected, np.nan)
    num_pixels = image.pixel_solid_angle.size
    in_image = (ray_indices >= 0) & (ray_indices < num_pixels)
    solid_angle[in_image] = image.pixel_solid_angle.reshape(-1)[
        ray_indices[in_image]
    ]
    return NodeDiagnostics(
        ray_indices=ray_indices,
        nodes=nodes,
        weights=weights,
        owner_row=owner_row,
        sample_id=np.where(has_owner, take(rows["SampleId"], -1), -1),
        owner_offset=owner_offset,
        ray_status=np.where(has_owner, take(rows["RayStatus"], -1), -1),
        node_class=node_class,
        displacement=displacement,
        extent=np.linalg.norm(displacement, axis=-1),
        direction=direction,
        degenerate=take(footprints["Degenerate"], False).astype(bool),
        unresolved=take(footprints["Unresolved"], False).astype(bool),
        solid_angle=solid_angle,
    )


def subdivision_grid(factor: int = SUBDIVISION_FACTOR) -> np.ndarray:
    """Offsets (factor^2, 2) of a regular factor x factor grid of subpixel
    centers, ((a + 1/2) / factor - 1/2, (b + 1/2) / factor - 1/2), with the
    right index a varying fastest. This is the order in which
    `subdivision_samples` allocates sample IDs."""
    if int(factor) != factor or factor < 1:
        raise ValueError(f"The subdivision factor must be >= 1, got {factor}.")
    grid = (np.arange(factor) + 0.5) / factor - 0.5
    offsets = np.stack(np.meshgrid(grid, grid, indexing="xy"), axis=-1)
    return offsets.reshape(-1, 2)


def subdivision_samples(
    arrays: Dict[str, np.ndarray],
    ray_indices: Iterable[int],
    factor: int = SUBDIVISION_FACTOR,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Samples that subdivide pixels on a regular grid of offsets.

    The offsets are ((a + 1/2) / factor - 1/2, (b + 1/2) / factor - 1/2) for
    a, b = 0, ..., factor - 1. Offsets that a pixel already has are skipped,
    so an odd factor reuses the central sample. New sample IDs continue after
    the largest ID of each pixel, so the samples can be traced as a separate
    batch with `trace_beams(..., ray_indices=..., pixel_offsets=...,
    sample_ids=..., batch=...)`.

    Returns: ray_indices (m,), pixel_offsets (m, 2) and sample_ids (m,).
    """
    offsets = subdivision_grid(factor)
    from spectre.RayTracer.ReadBeams import _indices

    existing_rays = _indices(arrays["RayIndex"], "RayIndex")
    existing_ids = _indices(arrays["SampleId"], "SampleId")
    existing_offsets = np.asarray(
        arrays.get("PixelOffset", np.zeros((len(existing_rays), 2))),
        dtype=float,
    )
    new_rays, new_offsets, new_ids = [], [], []
    for ray in np.unique(_indices(list(ray_indices), "RayIndex")):
        own = existing_rays == ray
        next_id = int(existing_ids[own].max()) + 1 if np.any(own) else 0
        for offset in offsets:
            if np.any(
                np.all(np.abs(existing_offsets[own] - offset) <= 1e-12, axis=1)
            ):
                continue
            if next_id >= 2**53:
                raise ValueError(f"SampleId={next_id} outside [0, 2^53)")
            new_rays.append(ray)
            new_offsets.append(offset)
            new_ids.append(next_id)
            next_id += 1
    return (
        np.asarray(new_rays, dtype=np.uint64),
        np.asarray(new_offsets, dtype=float).reshape(-1, 2),
        np.asarray(new_ids, dtype=np.uint64),
    )


def _configuration(metadata: Dict) -> Dict:
    return {
        key: value
        for key, value in metadata.items()
        if key not in PARTITION_METADATA and not key.startswith("Sky")
    }


def merge_beams(*tables: Tuple[Dict, Dict]) -> Tuple[Dict, Dict]:
    """Combine in-memory (arrays, metadata) of the same configuration, e.g. a
    frame and its refinement batches from `trace_beams`.

    The metadata must agree except for the partition entries
    (`PARTITION_METADATA`) and the sky. Returns the arrays sorted by
    (RayIndex, SampleId) and the metadata of the first table without Rank and
    Batch, with Batches and the total NumSamples.
    """
    if not tables:
        raise ValueError("No beam tables to merge.")
    from spectre.RayTracer.ReadBeams import _indices, cache_reusable

    reference = _configuration(tables[0][1])
    batches = set()
    for arrays, metadata in tables:
        configuration = _configuration(metadata)
        differing = sorted(
            key
            for key in set(reference) | set(configuration)
            if key not in reference
            or key not in configuration
            or not _same_value(reference[key], configuration[key])
        )
        if differing:
            raise ValueError(
                "The beam tables belong to different configurations: they "
                f"differ in {differing}."
            )
        if not cache_reusable(metadata):
            raise ValueError(
                "Cannot merge without verified background identity"
            )
        for field in ("RayIndex", "SampleId"):
            _indices(arrays[field], field)
        _indices(metadata.get("Batches", []), "Batches")
        _indices(metadata.get("Batch", 0), "Batch")
        batches.update(int(batch) for batch in metadata.get("Batches", []))
        if "Batch" in metadata:
            batches.add(int(metadata["Batch"]))
    names = set.intersection(*(set(arrays) for arrays, _ in tables))
    merged = {
        name: np.concatenate([np.asarray(arrays[name]) for arrays, _ in tables])
        for name in names
    }
    order = np.lexsort((merged["SampleId"], merged["RayIndex"]))
    merged = {name: values[order] for name, values in merged.items()}
    repeated = (merged["RayIndex"][1:] == merged["RayIndex"][:-1]) & (
        merged["SampleId"][1:] == merged["SampleId"][:-1]
    )
    if np.any(repeated):
        row = np.nonzero(repeated)[0][0]
        raise ValueError(
            "The composite keys (RayIndex, SampleId) repeat across the "
            f"tables: ({merged['RayIndex'][row]}, {merged['SampleId'][row]})."
        )
    metadata = dict(tables[0][1])
    metadata.pop("Rank", None)
    metadata.pop("Batch", None)
    metadata["Batches"] = sorted(batches)
    metadata["NumSamples"] = len(merged["RayIndex"])
    return merged, metadata


def read_beam_files(h5files, frame: int = 0) -> Tuple[Dict, Dict]:
    """Read and validate saved beams with
    `spectre.RayTracer.ReadBeams.read_beams`, without tracing."""
    from spectre.RayTracer.ReadBeams import read_beams

    return read_beams(h5files, frame=frame)


def render_beam_files(
    h5files, sky: Callable, frame: int = 0, **kwargs
) -> BeamImage:
    """Read saved beams (`read_beam_files`) and render them (`render_beams`)."""
    arrays, metadata = read_beam_files(h5files, frame=frame)
    return render_beams(arrays, metadata, sky, **kwargs)


def linear_to_srgb(values) -> np.ndarray:
    """sRGB encoding of linear values, clipped to [0, 1]."""
    values = np.clip(np.asarray(values, dtype=float), 0.0, 1.0)
    return np.where(
        values <= 0.0031308,
        12.92 * values,
        1.055 * values ** (1.0 / 2.4) - 0.055,
    )


def srgb_to_linear(values) -> np.ndarray:
    """Linear values of sRGB-encoded values in [0, 1]."""
    values = np.clip(np.asarray(values, dtype=float), 0.0, 1.0)
    return np.where(
        values <= 0.04045, values / 12.92, ((values + 0.055) / 1.055) ** 2.4
    )


def display_image(
    image: BeamImage,
    exposure: float = 1.0,
    tone_mapping: str = "clip",
    captured_color: float = 0.0,
    masked_color: float = 0.5,
) -> np.ndarray:
    """A display copy (ny, nx, 3 or C) of the linear image in [0, 1].

    The flux of each pixel is divided by its solid angle |det A| to get the
    mean sky intensity, scaled by the exposure, tone mapped ('clip' to
    [0, 1], or 'reinhard': x / (1 + x)) and sRGB encoded. Captured pixels get
    'captured_color' and masked pixels 'masked_color'. The linear image is
    not modified.
    """
    flux = np.array(image.linear, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        radiance = flux / image.pixel_solid_angle[..., np.newaxis]
    scaled = exposure * radiance
    if tone_mapping == "clip":
        mapped = np.clip(scaled, 0.0, 1.0)
    elif tone_mapping == "reinhard":
        positive = np.maximum(scaled, 0.0)
        mapped = positive / (1.0 + positive)
    else:
        raise ValueError(
            f"Unknown tone mapping '{tone_mapping}', use 'clip' or 'reinhard'."
        )
    display = linear_to_srgb(mapped)
    if display.shape[-1] == 1:
        display = np.repeat(display, 3, axis=-1)
    display[image.masks["captured"]] = captured_color
    display[image.masks["masked"]] = masked_color
    return display


def synthetic_beams(
    resolution: Sequence[int],
    sky_direction,
    sky_jacobian,
    pixel_jacobian,
    ray_index=None,
    sample_id=None,
    pixel_offset=None,
    ray_status=None,
    beam_valid=None,
    projection: str = "Perspective(OpeningAngle)",
    projection_parameters: Sequence[float] = (np.nan, np.nan),
    background_id: str = "Synthetic",
) -> Tuple[Dict, Dict]:
    """In-memory beams in the layout of `trace_beams`, for tests and replay
    without a solver.

    Arguments:
      resolution: Image size (N_x, N_y).
      sky_direction, sky_jacobian, pixel_jacobian: n (m, 3), S (m, 3, 2) and
        A (m, 2, 2) of each sample.
      ray_index: Global pixel index of each sample, default 0, ..., m - 1.
      sample_id: Sample IDs, default the ordinal of each sample in its pixel.
      pixel_offset: Offsets (m, 2), default zero.
      ray_status: `RayStatus` values, default all escaped.
      beam_valid: Default: the escaped samples. S is NaN where the beam is
        invalid and n is NaN where the ray didn't escape, as in the tables.
      projection, projection_parameters, background_id: Metadata entries.

    Returns: The arrays and metadata.
    """
    nx, ny = (int(size) for size in resolution)
    n = np.asarray(sky_direction, dtype=float).reshape(-1, 3)
    num_rows = len(n)
    sky_jacobian = np.asarray(sky_jacobian, dtype=float).reshape(-1, 3, 2)
    pixel_jacobian = np.asarray(pixel_jacobian, dtype=float).reshape(-1, 2, 2)
    ray_index = (
        np.arange(num_rows)
        if ray_index is None
        else np.asarray(ray_index).reshape(-1)
    ).astype(np.uint64)
    if sample_id is None:
        seen = {}
        sample_id = []
        for ray in ray_index:
            sample_id.append(seen.get(int(ray), 0))
            seen[int(ray)] = sample_id[-1] + 1
    sample_id = np.asarray(sample_id).reshape(-1).astype(np.uint64)
    pixel_offset = (
        np.zeros((num_rows, 2))
        if pixel_offset is None
        else np.asarray(pixel_offset, dtype=float).reshape(-1, 2)
    )
    ray_status = (
        np.full(num_rows, ESCAPED)
        if ray_status is None
        else np.asarray(ray_status).reshape(-1)
    ).astype(np.int32)
    beam_valid = (
        ray_status == ESCAPED
        if beam_valid is None
        else np.asarray(beam_valid, dtype=bool).reshape(-1)
    )
    escaped = ray_status == ESCAPED
    arrays = {
        "RayIndex": ray_index,
        "SampleId": sample_id,
        "PixelOffset": pixel_offset,
        "RayStatus": ray_status,
        "BeamValid": beam_valid,
        "BeamReason": (
            np.where(
                beam_valid,
                VALID_BEAM_REASON,
                np.where(escaped, UNAVAILABLE_BEAM_REASON, MISSING_BEAM_REASON),
            ).astype(np.int32)
        ),
        "SkyDirection": np.where(escaped[:, np.newaxis], n, np.nan),
        "SkyJacobian": np.where(
            beam_valid[:, np.newaxis, np.newaxis], sky_jacobian, np.nan
        ),
        "PixelJacobian": pixel_jacobian,
    }
    metadata = {
        "SchemaName": "SpECTRE RayTracer beams",
        "SchemaVersion": float(SCHEMA_VERSION),
        "Frame": 0.0,
        "ResolutionRight": float(nx),
        "ResolutionDown": float(ny),
        "NumRays": float(nx * ny),
        "CenterRays": 1.0,
        "OnlyUpperHalf": 0.0,
        "Projection": projection,
        "ProjectionParameter0": float(projection_parameters[0]),
        "ProjectionParameter1": float(projection_parameters[1]),
        "Background": background_id,
        "CacheReusable": 1.0,
        "NumSamples": float(num_rows),
        "Batch": 0.0,
    }
    return arrays, metadata


def flat_space_beams(
    resolution: Sequence[int],
    projection: str = "perspective",
    extent: Sequence[float] = (60.0, 40.0),
    forward: Sequence[float] = (1.0, 0.0, 0.0),
    up: Sequence[float] = (0.0, 0.0, 1.0),
    ray_index=None,
    pixel_offset=None,
    sample_id=None,
    ray_status=None,
    beam_valid=None,
) -> Tuple[Dict, Dict]:
    """Synthetic beams of a static camera in flat space.

    Rays are straight, so the source direction is the launch direction nu at
    the sample's continuous pixel position (i_x + 1/2 + o_right,
    i_y + 1/2 + o_down), the launch axes are c_1 = d nu / d p^right
    normalized and c_2 = nu x c_1, S = (c_1, c_2) and A_Am = c_A . d nu / d p^m.
    The camera looks along 'forward', with 'up' up and right = forward x up,
    as `ray_tracing::Camera`.

    Arguments:
      resolution: Image size (N_x, N_y).
      projection: 'perspective' with full opening angles 'extent' in degrees,
        or 'spherical' with the longitudes and latitudes 'extent' in degrees.
      ray_index, pixel_offset, sample_id, ray_status, beam_valid: Samples, as
        in `synthetic_beams`. By default one central sample per pixel.
    """
    nx, ny = (int(size) for size in resolution)
    ray_index = (
        np.arange(nx * ny)
        if ray_index is None
        else np.asarray(ray_index).reshape(-1)
    ).astype(np.int64)
    offset = (
        np.zeros((len(ray_index), 2))
        if pixel_offset is None
        else np.asarray(pixel_offset, dtype=float).reshape(-1, 2)
    )
    forward = np.asarray(forward, dtype=float)
    forward = forward / np.linalg.norm(forward)
    up = np.asarray(up, dtype=float)
    up = up - forward * (forward @ up)
    up = up / np.linalg.norm(up)
    right = np.cross(forward, up)
    xi = 2.0 * (ray_index % nx + 0.5 + offset[:, 0]) / nx - 1.0
    eta = 2.0 * (ray_index // nx + 0.5 + offset[:, 1]) / ny - 1.0
    half_extent = np.radians(np.asarray(extent, dtype=float)) / 2.0
    if projection == "perspective":
        tan_half = np.tan(half_extent)
        vector = (
            forward
            + (xi * tan_half[0])[:, np.newaxis] * right
            + (-eta * tan_half[1])[:, np.newaxis] * up
        )
        norm = np.linalg.norm(vector, axis=-1, keepdims=True)
        nu = vector / norm

        def tangential(axis):
            return (axis - nu * (nu @ axis)[:, np.newaxis]) / norm

        d_right = tangential(right) * 2.0 * tan_half[0] / nx
        d_down = tangential(up) * (-2.0 * tan_half[1] / ny)
        projection_name = "Perspective(OpeningAngle)"
    elif projection == "spherical":
        longitude = (xi * half_extent[0])[:, np.newaxis]
        latitude = (-eta * half_extent[1])[:, np.newaxis]
        nu = (
            np.cos(latitude)
            * (np.cos(longitude) * forward + np.sin(longitude) * right)
            + np.sin(latitude) * up
        )
        d_longitude = np.cos(latitude) * (
            -np.sin(longitude) * forward + np.cos(longitude) * right
        )
        d_latitude = (
            -np.sin(latitude)
            * (np.cos(longitude) * forward + np.sin(longitude) * right)
            + np.cos(latitude) * up
        )
        d_right = d_longitude * 2.0 * half_extent[0] / nx
        d_down = d_latitude * (-2.0 * half_extent[1] / ny)
        projection_name = "Spherical(AngularExtent)"
    else:
        raise ValueError(
            f"Unknown projection '{projection}', use 'perspective' or "
            "'spherical'."
        )
    c1 = d_right / np.linalg.norm(d_right, axis=-1, keepdims=True)
    c2 = np.cross(nu, c1)
    axes = np.stack([c1, c2], axis=-2)
    derivatives = np.stack([d_right, d_down], axis=-1)
    return synthetic_beams(
        (nx, ny),
        nu,
        np.swapaxes(axes, -1, -2),
        np.einsum("rAi,rim->rAm", axes, derivatives),
        ray_index=ray_index,
        sample_id=sample_id,
        pixel_offset=offset,
        ray_status=ray_status,
        beam_valid=beam_valid,
        projection=projection_name,
        projection_parameters=tuple(extent),
        background_id="Minkowski",
    )
