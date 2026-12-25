# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Read the beam tables that `trace_beams` writes.

This module only needs `h5py` and `numpy`, so it can read beam files without
the compiled ray tracer.

Schema (version 1). Each rank writes the `h5::Dat` table `Beams/Frame<N>` (the
dataset `Beams/Frame<N>.dat`) to its own H5 file, with one row per sample and
the columns in `LEGEND`. All entries are doubles, unavailable entries are quiet
NaNs, and matrices are flattened row-major. The metadata are attributes of the
dataset (see `trace_beams` in `TraceBeams.hpp` for the keys).

Independently traced batches (e.g. adaptive refinement levels) carry their
number in the `Batch` metadata entry and are written to their own files.
`read_beams` assembles the tables of all ranks and batches into the named
arrays in `ARRAYS`, sorted by the composite key (RayIndex, SampleId):

- RayIndex (n,): global index of the parent output pixel
- SampleId (n,): caller-supplied ID, or by default the ordinal of the sample
  among the samples of its parent in its batch
- PixelOffset (n, 2): offset (right, down) from the parent in output pixels
- RayStatus (n,): why the central ray stopped (`RayStatus` values)
- CentralValid (n,): the central ray reached the target sphere, so Time and
  State are available
- BeamValid (n,): the derivatives are available
- BeamReason (n,): validity and reason (`LightBeamStatus` values)
- Time (n,): coordinate time at the dense root on the target sphere
- State (n, 7): (x^1, x^2, x^3, Pi_1, Pi_2, Pi_3, L) at the root, with
  L = ln(E / E_c) for the Eulerian energy E
- LaunchEnergy (n,): Eulerian energy E_c at launch
- SkyDirection (n, 3): outward Cartesian source direction n = -Pi / |Pi|
- SkyJacobian (n, 3, 2): S[i][A] = dn^i / dq^A
- PixelJacobian (n, 2, 2): A[A][m] = dq^A / dp^m for pixel offsets p^m
  (right, down)
- LaunchDirection (n, 3): launch direction nu in the camera rest frame
  (right, forward, up)
- LaunchAxes (n, 2, 3): launch axes c_A in the camera rest frame, with
  c_1 x c_2 = nu
- AngularDeterminant (n,): det J = n . (S_1 x S_2) in the oriented source
  basis (see `oriented_source_basis`)

Example:

    from spectre.RayTracer import trace_beams
    from spectre.RayTracer.ReadBeams import fingerprint, read_beams

    for rank in range(num_ranks):
        trace_beams(background, camera, target_radius=100.0, rank=rank,
                    num_ranks=num_ranks, output_file_name=f"Beams{rank}.h5")
    arrays, metadata = read_beams(
        [f"Beams{rank}.h5" for rank in range(num_ranks)], frame=0)
    cache_id = fingerprint(metadata)  # None if cache reuse is unavailable
    rows = lookup_samples(arrays, metadata, parents, sample_ids, offsets,
                          expected_fingerprint=cache_id)
"""

import hashlib
import re as _re
from pathlib import Path
from typing import Dict, Iterable, Optional, Tuple, Union

import h5py
import numpy as np

SCHEMA_VERSION = 1

LEGEND = [
    "RayIndex",
    "SampleId",
    "OffsetRight",
    "OffsetDown",
    "RayStatus",
    "CentralValid",
    "BeamValid",
    "BeamReason",
    "Time",
    "X",
    "Y",
    "Z",
    "Px",
    "Py",
    "Pz",
    "L",
    "LaunchEnergy",
    "Nx",
    "Ny",
    "Nz",
    "Sx1",
    "Sx2",
    "Sy1",
    "Sy2",
    "Sz1",
    "Sz2",
    "A11",
    "A12",
    "A21",
    "A22",
    "NuRight",
    "NuForward",
    "NuUp",
    "C1Right",
    "C1Forward",
    "C1Up",
    "C2Right",
    "C2Forward",
    "C2Up",
    "AngularDeterminant",
]

# Named array -> (first column, trailing shape, dtype)
ARRAYS = {
    "RayIndex": ("RayIndex", (), np.uint64),
    "SampleId": ("SampleId", (), np.uint64),
    "PixelOffset": ("OffsetRight", (2,), np.float64),
    "RayStatus": ("RayStatus", (), np.int32),
    "CentralValid": ("CentralValid", (), np.bool_),
    "BeamValid": ("BeamValid", (), np.bool_),
    "BeamReason": ("BeamReason", (), np.int32),
    "Time": ("Time", (), np.float64),
    "State": ("X", (7,), np.float64),
    "LaunchEnergy": ("LaunchEnergy", (), np.float64),
    "SkyDirection": ("Nx", (3,), np.float64),
    "SkyJacobian": ("Sx1", (3, 2), np.float64),
    "PixelJacobian": ("A11", (2, 2), np.float64),
    "LaunchDirection": ("NuRight", (3,), np.float64),
    "LaunchAxes": ("C1Right", (2, 3), np.float64),
    "AngularDeterminant": ("AngularDeterminant", (), np.float64),
}

# Metadata entries that describe how the work was split, not what was traced
EXCLUDED_FROM_CACHE_KEY = (
    "Rank",
    "NumRanks",
    "NumSamples",
    "Batch",
    "Batches",
    "CacheKey",
)

# `RayStatus` and `LightBeamStatus` values
ESCAPED_RAY_STATUS = 1
VALID_BEAM_REASON = 0
NUM_BEAM_REASONS = 6


def cache_key(metadata: Dict) -> str:
    """Canonical text that identifies the beam configuration.

    Same as `beam_cache_key` in C++: every entry as `key=value` in key order,
    numbers with 17 significant digits, except the entries in
    `EXCLUDED_FROM_CACHE_KEY` and entries starting with "Sky".
    """
    entries = {}
    for key, value in metadata.items():
        if key in EXCLUDED_FROM_CACHE_KEY or key.startswith("Sky"):
            continue
        if isinstance(value, str):
            entries[key] = value
        elif isinstance(value, (bool, int, float, np.number)):
            entries[key] = format(float(value), ".17g")
        else:
            entries[key] = str(value)
    return "".join(f"{key}={entries[key]}\n" for key in sorted(entries))


def _indices(values, field, maximum=2**53 - 1):
    """Check before promotion, including mixed Python integers and floats."""
    data = np.asarray(
        values, dtype=None if isinstance(values, np.ndarray) else object
    )
    if data.dtype.kind in "iu":
        valid = (data >= 0) & (data <= maximum)
    elif data.dtype.kind == "f":
        valid = (
            np.isfinite(data)
            & (data >= 0)
            & (data < maximum + 1)
            & (data == np.floor(data))
        )
    else:
        valid = np.array(
            [
                isinstance(x, (int, float, np.integer, np.floating))
                and not isinstance(x, (bool, np.bool_))
                and (isinstance(x, (int, np.integer)) or np.isfinite(x))
                and int(x) == x
                and 0 <= int(x) <= maximum
                for x in data.flat
            ],
            dtype=bool,
        ).reshape(data.shape)
    if not np.all(valid):
        bad = data[~valid].flat[0]
        raise ValueError(
            f"{field}={bad!r} must hold integer indices in [0, {maximum + 1})"
        )
    return data.astype(np.uint64, copy=False)


def _valid_solver(metadata):
    """Check the versioned identity before accepting a cache or HDF5 row."""
    solver = metadata.get("Solver", "")
    fields = {
        "RateBackend",
        "DerivativeMethod",
        "ErrorNorm",
        "Startup",
        "PhysicalLength",
        "AngularAbsTol",
        "AngularRelTol",
    }
    if not str(solver).startswith("Bohn21/v2"):
        return fields.isdisjoint(metadata)
    if not fields.issubset(metadata):
        return False
    backend = metadata["RateBackend"]
    norm = metadata["ErrorNorm"]
    compact = backend == "CompactKerr"
    physical = norm == "PhysicalRowsSqrt2"
    if (
        backend not in ("Legacy", "CompactKerr")
        or norm not in ("PhysicalRowsSqrt2", "StoredComponents")
        or not (physical or compact)
    ):
        return False
    if (
        solver != f"Bohn21/v2/{backend}/{norm}"
        or metadata["DerivativeMethod"]
        not in (
            ("DirectionalAD", "InternalF1") if compact else ("CenteredStencil",)
        )
        or metadata["Startup"]
        != ("LengthScaled/v1" if physical else "Legacy/v1")
    ):
        return False
    for key in (
        "AbsTol",
        "RelTol",
        "AngularAbsTol",
        "AngularRelTol",
        "LengthScale",
        "PhysicalLength",
    ):
        v = metadata.get(key)
        if (
            not isinstance(v, (int, float, np.number))
            or not np.isfinite(v)
            or v <= 0
        ):
            return False
    if compact and metadata.get("Background") != "Minkowski":
        if not str(metadata.get("Background")).startswith(
            "KerrSchild(Mass="
        ) or any(metadata.get("BackgroundBoost" + a) != 0 for a in "XYZ"):
            return False
    return physical or (
        metadata["AbsTol"] == metadata["AngularAbsTol"]
        and metadata["RelTol"] == metadata["AngularRelTol"]
        and metadata["PhysicalLength"] == 1
    )


def cache_reusable(metadata: Dict) -> bool:
    """Authorize identified analytic geometry only, with a consistent key."""
    if not _valid_solver(metadata):
        return False
    if metadata.get("CacheReusable") != 1 or (
        "CacheKey" in metadata and metadata["CacheKey"] != cache_key(metadata)
    ):
        return False
    name = metadata.get("Background")
    kind = metadata.get("BackgroundType")
    if not isinstance(name, str):
        return False
    if name == "Minkowski":
        # The in-memory flat-space oracle predates BackgroundType.
        if kind is None:
            return (
                "ResolutionRight" in metadata
                and "CameraPositionX" not in metadata
            )
        return bool(
            _re.fullmatch(
                r"ray_tracing::WrappedGr<gr::Solutions::"
                r"Minkowski<3(?:ul|ull|u)?> ?>",
                str(kind),
            )
        )
    if kind != "ray_tracing::WrappedGr<gr::Solutions::KerrSchild>":
        return False
    number = r"([-+0-9.eE]+)"
    vector = r"\[" + ",".join([number] * 3) + r"\]"
    match = _re.fullmatch(
        rf"KerrSchild\(Mass={number},Spin={vector},Center={vector}\)", name
    )
    if not match:
        return False
    try:
        params = np.array(match.groups(), dtype=float)
        boost = [metadata["BackgroundBoost" + axis] for axis in "XYZ"]
    except (KeyError, ValueError):
        return False
    return bool(
        np.all(np.isfinite(params))
        and params[0] > 0
        and all(
            isinstance(b, (float, int, np.number)) and abs(b) < 1 for b in boost
        )
        and sum(b * b for b in boost) < 1
    )


def fingerprint(metadata: Dict) -> Optional[str]:
    """SHA-256 hex digest of `cache_key(metadata)`, or None if cache reuse is
    unavailable (see `cache_reusable`).

    Covers the camera pose, sampling convention, background identifier and
    parameters, epoch, escape and target radii and solver settings, but not
    the sky and not the samples (see `lookup_samples`).
    """
    if not cache_reusable(metadata):
        return None
    return hashlib.sha256(cache_key(metadata).encode("utf-8")).hexdigest()


def oriented_source_basis(n: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Oriented basis (e_1, e_2) orthogonal to the unit vectors n (shape
    (..., 3)).

    b is the unit Cartesian axis with the smallest |n^k| (ties to the lowest
    k), e_1 = (b - n (n . b)) / |b - n (n . b)| and e_2 = n x e_1.
    """
    n = np.asarray(n, dtype=float)
    # np.argmin returns the first index on ties
    axis = np.argmin(np.abs(n), axis=-1)
    b = np.zeros_like(n)
    np.put_along_axis(b, axis[..., np.newaxis], 1.0, axis=-1)
    e1 = b - n * np.take_along_axis(n, axis[..., np.newaxis], axis=-1)
    e1 /= np.linalg.norm(e1, axis=-1, keepdims=True)
    return e1, np.cross(n, e1)


def angular_jacobian(arrays: Dict[str, np.ndarray]) -> np.ndarray:
    """J[a][A] = sum_i e_a^i S[i][A] in the oriented source basis, shape
    (n, 2, 2)."""
    e1, e2 = oriented_source_basis(arrays["SkyDirection"])
    basis = np.stack([e1, e2], axis=-2)
    return np.einsum("rai,riA->raA", basis, arrays["SkyJacobian"])


def sort_by_key(arrays: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    """Sort the rows by the composite key (RayIndex, SampleId)."""
    order = np.lexsort((arrays["SampleId"], arrays["RayIndex"]))
    return {name: values[order] for name, values in arrays.items()}


def lookup_samples(
    arrays: Dict[str, np.ndarray],
    metadata: Dict,
    ray_indices,
    sample_ids,
    pixel_offsets,
    expected_fingerprint: Optional[str] = None,
    atol: float = 0.0,
) -> np.ndarray:
    """Find cached rows for requested samples.

    Arguments:
      arrays, metadata: A cached beam table, e.g. from `read_beams`.
      ray_indices, sample_ids: Keys of the requested samples, shape (m,).
      pixel_offsets: Offsets of the requested samples, shape (m, 2).
      expected_fingerprint: Fingerprint of the requested configuration. If
        given, it must match the cache.
      atol: Absolute tolerance when comparing offsets.

    Returns: The row of each requested sample, or -1 if it isn't cached.

    Raises `ValueError` if the cache can't be reused (see `cache_reusable`),
    if its fingerprint differs from `expected_fingerprint`, or if a cached
    sample has the requested key but a different offset.
    """
    cached_fingerprint = fingerprint(metadata)
    if cached_fingerprint is None:
        raise ValueError(
            "Cache reuse is unavailable for these beams: the background "
            f"'{metadata.get('Background')}' isn't identified specifically. "
            "Regenerate with a verifiable analytic background."
        )
    if (
        expected_fingerprint is not None
        and expected_fingerprint != cached_fingerprint
    ):
        raise ValueError("The cached beams have a different fingerprint.")
    for name in ("RayIndex", "SampleId"):
        _indices(arrays[name], name)
    _check_unique_keys(arrays)
    ray_indices = _indices(ray_indices, "RayIndex").reshape(-1)
    sample_ids = _indices(sample_ids, "SampleId").reshape(-1)
    pixel_offsets = np.asarray(pixel_offsets, dtype=float).reshape(-1, 2)
    if not (len(ray_indices) == len(sample_ids) == len(pixel_offsets)):
        raise ValueError(
            "ray_indices, sample_ids and pixel_offsets must have the same "
            "number of samples."
        )
    rows_by_key = {
        (int(ray_index), int(sample_id)): row
        for row, (ray_index, sample_id) in enumerate(
            zip(arrays["RayIndex"], arrays["SampleId"])
        )
    }
    result = np.full(len(ray_indices), -1, dtype=np.int64)
    for request, key in enumerate(zip(ray_indices, sample_ids)):
        row = rows_by_key.get((int(key[0]), int(key[1])))
        if row is None:
            continue
        cached_offset = arrays["PixelOffset"][row]
        if not np.all(np.abs(cached_offset - pixel_offsets[request]) <= atol):
            raise ValueError(
                f"The cached sample (RayIndex {key[0]}, SampleId {key[1]}) "
                f"has inconsistent offsets: cached {cached_offset}, "
                f"requested {pixel_offsets[request]}."
            )
        result[request] = row
    return result


def _decode(value):
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.ndarray) and value.shape == ():
        value = value[()]
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.number):
        return float(value)
    return value


def _rows_to_arrays(rows: np.ndarray) -> Dict[str, np.ndarray]:
    arrays = {}
    for name, (first_column, shape, dtype) in ARRAYS.items():
        start = LEGEND.index(first_column)
        size = int(np.prod(shape, dtype=int))
        values = rows[:, start : start + size].reshape((len(rows),) + shape)
        # Check the on-disk representation before lossy casts can merge
        # sample identities or turn arbitrary flags into valid ones.
        if dtype == np.bool_:
            if not np.all((values == 0) | (values == 1)):
                raise ValueError(f"Invalid boolean column {name}.")
            arrays[name] = values != 0.0
        else:
            if name in ("RayIndex", "SampleId"):
                _indices(values, "Invalid integer column " + name)
            elif np.issubdtype(dtype, np.integer):
                if not np.all(
                    np.isfinite(values)
                    & (values >= 0)
                    & (values < int(np.iinfo(dtype).max) + 1)
                    & (values == np.floor(values))
                ):
                    raise ValueError(f"Invalid integer column {name}.")
            arrays[name] = values.astype(dtype)
    return arrays


def _read_table(h5file: h5py.File, subfile_name: str):
    if subfile_name not in h5file:
        raise ValueError(
            f"The file '{h5file.filename}' has no beam table '{subfile_name}'."
        )
    dataset = h5file[subfile_name]
    legend = [_decode(column) for column in dataset.attrs["Legend"]]
    missing = [column for column in LEGEND if column not in legend]
    if missing:
        raise ValueError(
            f"The beam table in '{h5file.filename}' lacks the required "
            f"columns {missing}."
        )
    if legend != LEGEND:
        raise ValueError(
            f"The beam table in '{h5file.filename}' has columns {legend}, "
            f"expected {LEGEND}."
        )
    metadata = {
        key: _decode(value)
        for key, value in dataset.attrs.items()
        if key != "Legend" and not key.endswith(".ver")
    }
    if dataset.dtype.kind != "f" or dataset.dtype.itemsize != 8:
        raise ValueError("Expected float64 beam table")
    if dataset.ndim != 2 or dataset.shape[1] != len(LEGEND):
        raise ValueError("Invalid beam table shape")
    rows = np.asarray(dataset[()], dtype=float).reshape(-1, len(LEGEND))
    return rows, metadata


def _check_unique_keys(arrays: Dict[str, np.ndarray]):
    order = np.lexsort((arrays["SampleId"], arrays["RayIndex"]))
    ray_index = arrays["RayIndex"][order]
    sample_id = arrays["SampleId"][order]
    offsets = arrays["PixelOffset"][order]
    repeated = np.nonzero(
        (ray_index[1:] == ray_index[:-1]) & (sample_id[1:] == sample_id[:-1])
    )[0]
    for row in repeated:
        key = f"(RayIndex {ray_index[row]}, SampleId {sample_id[row]})"
        if not np.array_equal(offsets[row], offsets[row + 1]):
            raise ValueError(
                f"The composite key {key} repeats with inconsistent offsets "
                f"{offsets[row]} and {offsets[row + 1]}."
            )
        raise ValueError(
            f"The composite keys (RayIndex, SampleId) repeat: {key}."
        )


def validate(
    arrays: Dict[str, np.ndarray], metadata: Dict, tolerance: float = 1e-8
):
    """Check the invariants of an assembled beam table. Raises `ValueError`.

    Checks unique keys, consistent flags, the escape-radius condition, unit
    source directions, launch handedness, tangency of both columns of S, the
    stored determinant against n . (S_1 x S_2) and det J, and the Gram
    determinant det(S^T S) against det(J)^2. Derivative checks use absolute
    tolerances scaled by max(1, |S_A|) or max(1, |S_1|^2 |S_2|^2), so they
    stay meaningful near singular maps where det J vanishes.
    """
    for field in ("RayIndex", "SampleId"):
        _indices(arrays[field], field, int(np.iinfo(np.uintp).max))
    if not np.all(np.isfinite(arrays["PixelOffset"])):
        raise ValueError("Non-finite pixel offsets.")
    _check_unique_keys(arrays)
    if np.any(arrays["RayIndex"] >= metadata["NumRays"]):
        raise ValueError(
            f"Ray indices exceed the number of rays {metadata['NumRays']}."
        )
    reason = arrays["BeamReason"]
    if np.any((reason < 0) | (reason >= NUM_BEAM_REASONS)):
        raise ValueError("Unknown BeamReason values.")
    if np.any(arrays["BeamValid"] != (reason == VALID_BEAM_REASON)):
        raise ValueError("BeamValid disagrees with BeamReason.")
    central = arrays["CentralValid"]
    if np.any(central != np.isfinite(arrays["Time"])):
        raise ValueError("CentralValid disagrees with the crossing time.")
    if not np.all(np.isfinite(arrays["State"][central])):
        raise ValueError("A valid central ray has a non-finite state.")
    if np.any(arrays["BeamValid"] & ~central):
        raise ValueError("A valid beam has no valid central ray.")

    # Escape-radius condition: a crossing stops the ray as escaped on the
    # target sphere, and a ray only escapes without crossing at the escape
    # radius
    escaped = arrays["RayStatus"] == ESCAPED_RAY_STATUS
    if np.any(central & ~escaped):
        raise ValueError("A central ray crossed without escaping.")
    radius = np.linalg.norm(arrays["State"][central, :3], axis=-1)
    target_radius = metadata["TargetRadius"]
    off_sphere = np.abs(radius - target_radius) > tolerance * target_radius
    if np.any(off_sphere):
        raise ValueError(
            "Crossings are off the target sphere of radius "
            f"{target_radius}: {radius[off_sphere]}"
        )
    if np.any(escaped & ~central) and not np.isfinite(metadata["EscapeRadius"]):
        raise ValueError(
            "A ray escaped without crossing the target sphere, but there is "
            "no escape radius."
        )

    # Unit source directions
    direction_norm = np.linalg.norm(arrays["SkyDirection"][central], axis=-1)
    if not np.all(np.abs(direction_norm - 1.0) <= tolerance):
        raise ValueError("Source directions are not unit vectors.")

    # Launch handedness c_1 x c_2 = nu
    axes = arrays["LaunchAxes"]
    has_axes = np.all(np.isfinite(axes), axis=(1, 2))
    handedness = np.einsum(
        "ri,ri->r",
        np.cross(axes[has_axes, 0], axes[has_axes, 1]),
        arrays["LaunchDirection"][has_axes],
    )
    if not np.all(np.abs(handedness - 1.0) <= tolerance):
        raise ValueError(
            "The launch axes are not right-handed: c_1 x c_2 . nu = "
            f"{handedness[np.abs(handedness - 1.0) > tolerance]}"
        )

    valid = arrays["BeamValid"]
    n = arrays["SkyDirection"][valid]
    sky_jacobian = arrays["SkyJacobian"][valid]
    determinant = arrays["AngularDeterminant"][valid]
    if not (
        np.all(np.isfinite(sky_jacobian)) and np.all(np.isfinite(determinant))
    ):
        raise ValueError("A valid beam has non-finite derivatives.")
    s1 = sky_jacobian[:, :, 0]
    s2 = sky_jacobian[:, :, 1]
    s1_norm = np.linalg.norm(s1, axis=-1)
    s2_norm = np.linalg.norm(s2, axis=-1)
    # Tangency of both columns
    for column, norm in ((s1, s1_norm), (s2, s2_norm)):
        tangency = np.einsum("ri,ri->r", n, column)
        if np.any(np.abs(tangency) > tolerance * np.maximum(1.0, norm)):
            raise ValueError("A column of S is not tangent to the sphere.")
    # Signed determinant against n . (S_1 x S_2) and det J
    scale = np.maximum(1.0, s1_norm * s2_norm)
    triple = np.einsum("ri,ri->r", n, np.cross(s1, s2))
    if np.any(np.abs(determinant - triple) > tolerance * scale):
        raise ValueError(
            "The stored AngularDeterminant disagrees with n . (S_1 x S_2)."
        )
    jacobian = angular_jacobian(
        {"SkyDirection": n, "SkyJacobian": sky_jacobian}
    )
    if np.any(np.abs(np.linalg.det(jacobian) - triple) > tolerance * scale):
        raise ValueError("det J in the source basis disagrees with the table.")
    # Gram determinant det(S^T S) = |S_1|^2 |S_2|^2 - (S_1 . S_2)^2
    gram = np.einsum("riA,riB->rAB", sky_jacobian, sky_jacobian)
    if np.any(
        np.abs(np.linalg.det(gram) - determinant**2)
        > tolerance * np.maximum(1.0, scale**2)
    ):
        raise ValueError(
            "The Gram determinant det(S^T S) disagrees with det(J)^2."
        )


def read_beams(
    h5files: Union[str, Path, Iterable[Union[str, Path]]],
    frame: int = 0,
    check: bool = True,
    tolerance: float = 1e-8,
) -> Tuple[Dict[str, np.ndarray], Dict]:
    """Read and assemble the beam tables of a frame from the files of all
    ranks and batches.

    Arguments:
      h5files: The H5 files, one per rank and batch, in any order.
      frame: The frame number N of the table `Beams/Frame<N>`.
      check: Validate the invariants of the table (see `validate`).
      tolerance: Tolerance of the checks in `validate`.

    Returns: The named arrays (see the module documentation), sorted by
    (RayIndex, SampleId), and the metadata shared by all files, without
    `Rank` and `Batch`, with `Batches` listing the batch numbers and
    `NumSamples` the total number of rows. `NumRanks` is kept only if all
    batches used the same number of ranks.

    Raises `ValueError` if a table or a required column is missing, if the
    files describe different configurations, if a rank or a row of a batch is
    missing, or if keys repeat (with the same or inconsistent offsets).
    """
    if isinstance(h5files, (str, Path)):
        h5files = [h5files]
    subfile_name = f"Beams/Frame{frame}.dat"
    batches = {}
    metadata = None
    for h5file_name in h5files:
        with h5py.File(h5file_name, "r") as h5file:
            rows, file_metadata = _read_table(h5file, subfile_name)
        if file_metadata.get("SchemaVersion") != SCHEMA_VERSION:
            raise ValueError(
                f"The beam table in '{h5file_name}' has schema version "
                f"{file_metadata.get('SchemaVersion')}, expected "
                f"{SCHEMA_VERSION}."
            )
        if not _valid_solver(file_metadata):
            raise ValueError("Incomplete or inconsistent beam solver metadata")
        if file_metadata.get("CacheKey") != cache_key(file_metadata):
            raise ValueError(
                f"The CacheKey in '{h5file_name}' disagrees with its metadata."
            )
        for key in (
            "Frame",
            "ResolutionRight",
            "ResolutionDown",
            "NumRays",
            "NumCrossingSamples",
            "MaxStencilRetries",
        ):
            if key in file_metadata:
                _indices(file_metadata[key], key)
        if (
            "ResolutionRight" in file_metadata
            and "ResolutionDown" in file_metadata
        ):
            width, height = (
                int(file_metadata["Resolution" + axis])
                for axis in ("Right", "Down")
            )
            if file_metadata.get("OnlyUpperHalf", 0) == 1:
                height = (height + 1) // 2
            if (
                not width
                or not height
                or width * height != file_metadata.get("NumRays")
            ):
                raise ValueError("Inconsistent resolution and NumRays")
        if file_metadata.get("Frame", frame) != frame:
            raise ValueError("Inconsistent frame metadata")
        for key in ("Rank", "Batch", "NumRanks", "NumSamples"):
            value = file_metadata.get(key)
            if not (
                isinstance(value, (int, float))
                and np.isfinite(value)
                and 0 <= value < 2**53
                and value == int(value)
            ):
                raise ValueError(
                    f"Invalid {key}={value}, expected integer in [0, 2^53) in"
                    f" '{h5file_name}'."
                )
        if file_metadata["Rank"] >= file_metadata["NumRanks"]:
            raise ValueError(f"Rank out of range in '{h5file_name}'.")
        rank = int(file_metadata.pop("Rank"))
        batch = int(file_metadata.pop("Batch"))
        if metadata is None:
            metadata = file_metadata
        elif file_metadata["CacheKey"] != metadata["CacheKey"]:
            raise ValueError(
                f"The beam table in '{h5file_name}' belongs to a different "
                "configuration than the other files."
            )
        batches.setdefault(batch, []).append((rank, rows, file_metadata))
    if metadata is None:
        raise ValueError("No beam files given.")

    if len(batches) > 1 and not cache_reusable(metadata):
        raise ValueError(
            "Cannot combine batches without verified background identity"
        )
    all_rows = []
    num_ranks_per_batch = set()
    for batch, tables in sorted(batches.items()):
        num_ranks = int(tables[0][2]["NumRanks"])
        num_samples = int(tables[0][2]["NumSamples"])
        for _, _, table_metadata in tables:
            if (
                table_metadata["NumRanks"] != num_ranks
                or table_metadata["NumSamples"] != num_samples
            ):
                raise ValueError(
                    f"The files of batch {batch} belong to a different "
                    "configuration or partition."
                )
        ranks = [rank for rank, _, _ in tables]
        if len(set(ranks)) != len(ranks):
            raise ValueError(
                f"Ranks repeat across the files of batch {batch}: "
                f"{sorted(ranks)}."
            )
        if num_ranks > len(ranks) + 1024:
            raise ValueError(f"Missing {num_ranks-len(ranks)} ranks")
        missing_ranks = sorted(set(range(num_ranks)) - set(ranks))
        if missing_ranks:
            raise ValueError(
                f"Missing the beam tables of ranks {missing_ranks} of "
                f"{num_ranks} in batch {batch}."
            )
        num_rows = sum(len(rows) for _, rows, _ in tables)
        if num_rows != num_samples:
            raise ValueError(
                f"Found {num_rows} rows in batch {batch} but expected "
                f"{num_samples} samples: "
                f"{'missing' if num_rows < num_samples else 'extra'} rows."
            )
        num_ranks_per_batch.add(num_ranks)
        all_rows.extend(rows for _, rows, _ in tables)

    rows = np.concatenate(all_rows, axis=0)
    metadata = dict(metadata)
    metadata["Batches"] = sorted(batches)
    metadata["NumSamples"] = len(rows)
    if len(num_ranks_per_batch) != 1:
        del metadata["NumRanks"]
    arrays = sort_by_key(_rows_to_arrays(rows))
    if check:
        validate(arrays, metadata, tolerance=tolerance)
    else:
        _check_unique_keys(arrays)
    return arrays, metadata
