<!--
Distributed under the MIT License.
See LICENSE.txt for details.
-->
# Planning and verifying Gaia base observations

Use `spectre prepare-star-catalog` to plan a field offline or verify an
existing acquisition receipt. **A receipt covers observations only.**
There is no live provider or deployable catalogue in this version. Only
the test suite injects an in-process archive. No command submits work.

Save this as `GaiaLMC.yaml`.

~~~yaml
Version: 1
Release: GaiaDR4
Field:
  Frame: ICRS
  CenterDeg: [81.28, -69.78]
  RadiusDeg: 12
Depth:
  GMaxExclusive: 20.5
  Breaks: [18, 19]
Products:
  Color: None
  Foreground: []
  Preview: None
Output: ./catalogs/lmc
Cache: ./catalog-cache
Limits:
  Workers: 1
  OutstandingJobs: 1
  TransferGiB: 4
  DiskGiB: 8
  MinFreeGiB: 5
  MemoryGiB: 4
~~~

For a small second cone save this as `Small.yaml`.

~~~yaml
Version: 1
Release: GaiaDR4
Field: {Frame: ICRS, CenterDeg: [10.6847, 41.2688], RadiusDeg: 0.1}
Depth: {GMaxExclusive: 16}
Output: ./catalogs/small
Cache: ./catalog-cache
~~~

~~~sh
spectre prepare-star-catalog --help
spectre prepare-star-catalog GaiaLMC.yaml --dry-run
spectre prepare-star-catalog Small.yaml --dry-run
spectre prepare-star-catalog GaiaLMC.yaml --acquire-only
spectre prepare-star-catalog GaiaLMC.yaml --offline --acquire-only
spectre prepare-star-catalog GaiaLMC.yaml --verify-only
~~~

The dry runs return JSON with absolute paths, shell predicates, schema,
limits and cache evidence. Counts stay unknown until a matching receipt
verifies. Transfer estimates are unknown. A fresh acquisition exits 3.
Both offline forms require a complete local receipt and cache and exit 5
if missing. Repeating a verified request only reads files. Omitting an
operation requests deployment and exits 3 before acquisition. Exit 2
means fix the YAML or flags, 4 means deferred work, 5 means investigate
integrity or I/O and 6 means review resource limits. Keep sealed files
unchanged when investigating a mismatch.

Use one plain YAML document up to 64 KiB and 12 nested collections.
Aliases, anchors, explicit tags, duplicate keys and unknown options fail.
Use separate dedicated directories relative to the YAML or absolute
paths without symlinks. The cache defaults to
`$XDG_CACHE_HOME/spectre/star-catalog` under `~/.cache` if XDG is unset.
Products and limits default to the first example. Only one worker and one
outstanding job are supported. GiB limits must be positive and at most
1048576. A request with
`Products: {Color: D1Preview, ShiftRange: [1.0, 1.0], Preview: Density}`
can be planned. All optional products including foreground policies
are unavailable for acquisition. No correction, selection by positive
flux, fitting or propagation is performed.

Use RA in [0,360), declination in [−90,90] and radius in (0,180] degrees.
Coordinates are ICRS at J2017.5 TCB. The cone includes the rim. Local
binary64 great-circle validation allows 1e−10 degrees of outward rounding.
Archive rim agreement and portable exact boundary decisions remain open.
Use up to 31 increasing breaks (default empty) below the exclusive maximum,
all in (−100,100). Stored binary32 G determines membership, including
the bright edge of each subsequent shell. The first has no bright cutoff.
Keep old upper bounds as breaks to reuse complete shells.

The fixture protocol requires an immutable revision, epoch extrema,
ordered decimal IDs and independent SHA-256 controls for every row and
shell. BINARY2 responses are limited to 1 MiB. Overflow and hits at 4096
rows force a split into half-open integer ranges. Qualification is limited
to 32768 selected IDs, 128 leaves per shell and 4 MiB per local artifact.
These bounds preclude a real LMC campaign. Use a trusted local POSIX
filesystem with flock, hard links and directory sync. The cache journal
charges transfers across restarts. Resume the same request after its
retry time. An uncertain submission requires operator reconciliation.
Do not delete a journal to force a retry.

For publications cite SpECTRE and follow the
[publication policy](../PublicationPolicy.md).

## Reading verified observations in C++

The local `StarCatalog` static target is enabled with Boost 1.90 or
later for Boost.JSON and Boost.Hash2. Include
`IO/StarCatalog/ConeIndex.hpp` and link the target. Pass the receipt's
own SHA-256 from a trusted manifest. Its filename instead identifies the
plan. Supply the separate cache root explicitly. Relative arguments use
the caller's current directory. Use trusted, stationary directories.

~~~cpp
const auto observations = star_catalog::read_observations(
    receipt_path, cache_root, trusted_receipt_hash);
const star_catalog::ConeIndex index(observations.rows,
                                    observations.footprint);
const auto matches = index.lookup({{0.0, 0.0}, 1.0});
~~~

The reader throws on failure and returns owning vectors on success.
It supports canonical v1 base receipts with 1 to 128 ASCII letters,
digits, dots, underscores or hyphens in the revision. It verifies the
shell plan, independent controls, split tree, seals, little-endian bytes
and population hashes. Metadata depth is limited to 16. The preceding
fixture limits apply. The first four null bits must be clear. Bits 4–6
require NaN rates when set. The final two require zero origin codes
when set. Present origins use one-based positions in the pinned receipt
dictionaries. The first shell has no lower bound. Subsequent lower
bounds equal the previous exclusive limit.

The index owns a copy of directions, exact IDs and original row numbers.
Use each match's `original_row` against the original row order. Results
own three ID-sorted lists. Candidates are a superset. Inside contains
definite members. Keep unresolved candidates separately whenever exact
answers matter. No result is silently truncated. Invalid data and
oversized input throw exceptions. Coincident sources keep distinct IDs.

Science cones use binary64 degrees as exact input and allow zero radius.
RA wraps across the seam. Longitude is immaterial at either pole.
A 180-degree query includes all valid directions. The geometric
footprint flag is independent of hits, unresolved rows and catalogue
completeness. Unknown includes missing footprints and uncertain rim
containment. No flux or magnitude filter runs during lookup.

The index searches outward-rounded declination bounds. Final membership
uses a cosine difference with a Taylor series and recomputes small
margins with portable Boost.Multiprecision or exact binary coordinates.
The binary64 filter assumes IEEE round-to-nearest with gradual underflow
and no unsafe reassociation. It never uses the acquisition rim allowance
as a scientific cutoff. Check `matches.unresolved.empty()` before
treating the list of hits as exhaustive for the supplied observations.

## Building and visiting a local base catalogue

Include `IO/StarCatalog/Catalog.hpp` and link the same static target.
For one pinned base-v1 receipt use a fresh directory on a trusted local
filesystem. Save the returned SHA-256 independently for subsequent opens.

~~~cpp
auto built = star_catalog::build_catalog(
    destination, {{0., 360., receipt_path, cache_root, trusted_receipt_hash}},
    1, 256, 4);
const star_catalog::Catalog catalog(destination, built.manifest_sha256);
size_t definite = 0;
size_t uncertain = 0;
const auto stats = catalog.visit(
    {{0., 0.}, 1.},
    [&](const star_catalog::Observation&, star_catalog::Membership m) {
      definite += m == star_catalog::Membership::Inside;
      uncertain += m == star_catalog::Membership::Unresolved;
    });
~~~

The last three build arguments are trusted partition count, records per
block (1 to 32768) and merge fan-in (2 to 32). Multiple inputs require
an external synthetic plan of at most 1024 pinned receipts covering
contiguous half-open RA stripes from 0 to 360 degrees. They must share
one revision, cone and shell plan. Acquisition v1 has no stripe selection
in its queries. This fixture convention cannot certify survey completeness.

The builder sorts one bounded receipt at a time, merges by numeric ID
and rejects duplicates. Reserve space for up to two copies of the 56-byte
records during merge or the final store with 24 bytes per block and up
to 75000 bytes of metadata, plus filesystem overhead. A failed build can
leave a private directory. Retry at a new path. Only the final atomic
manifest rename publishes a verified catalogue. This assumes exclusive
ownership and covers process interruption. Power loss is unqualified.

Open verifies all rows, hashes, shell counts and exact block bounds.
Keep the files unchanged through the last visit. Each query streams the
index and reads overlapping blocks. It calls the visitor in ID order,
retaining at most one block. Copy any needed fields before returning
from the callback. Exceptions propagate and can leave partial visitor
effects. Use stats.coverage for footprint containment. The acquisition
command still produces no deployable catalogue.

## Optional mapped KD-tree

For many small cones include `IO/StarCatalog/KdTree.hpp`. The
sidecar leaves the base files unchanged. Build it once on a stationary
local POSIX filesystem in a new directory. Retain both digests outside
the store. Use the same Boost-gated StarCatalog target as above.

~~~cpp
auto rows = star_catalog::catalog_source(destination, manifest_sha256);
const auto tree_pin = star_catalog::KdTree::build(index_directory, rows);
const star_catalog::KdTree tree(index_directory, rows, tree_pin);
std::array<star_catalog::Match, 256> small{};
size_t count = 0;
bool uncertain = false;
const auto work = tree.visit(
    {{0., 0.}, 0.01},
    [&](star_catalog::Match hit, star_catalog::Membership membership) {
      if (count == small.size()) {
        return false;
      }
      small[count++] = hit;
      uncertain |= membership == star_catalog::Membership::Unresolved;
      return true;
    });
~~~

Treat work.cancelled as incomplete. Retry with a streaming consumer
if necessary. For broad cones accumulate directly in the callback
and return true. Check membership and work.coverage independently.
The callback receives exact IDs and original base ordinals by value,
in deterministic left-first tree order with increasing ordinal within
each leaf. To match Catalog order sort complete small results by ID.
The candidates method visits a conservative superset including misses.

The base adapter verifies the catalogue once and owns the read-only
row mapping. Custom KdSource adapters must authenticate the supplied
base digest, supply ICRS binary64 degrees in Gaia DR4 row order and
keep access immutable, thread-safe and alive. Open verifies every
split, bound, row, source identity and checksum. Never replace or
truncate mapped files. Each visit has a private stack and propagates
exceptions, including those from the visitor. Prior callback effects
remain visible. Each handle can serve concurrent readers.

Budget linear scratch for construction and verified open. These
operations project all rows and check unique IDs. Query memory is
independent of hit count except for caller storage. Leaf capacity is
32. The index uses 176 header bytes, 4 bytes per row and 60 per node.
The maximum source count is 33554432. Publication uses a verified
temporary file followed by rename. Retry failures in a fresh directory.

For cones up to one degree, visit prepares the center trigonometry
once. After latitude exclusion, rows within one degree of raw longitude
difference can use a bounded tangent estimate followed, if necessary,
by a squared half-angle comparison. Both can accept and reject. Any
remaining doubt goes to classify with the original binary64 angles.
Seam crossings with large raw longitude differences and broader cones
use the existing predicate. This requires IEEE nearest rounding,
gradual underflow and the library's strict floating-point settings.
There is no persistent vector cache.

KdStats::fallbacks counts actual exact or wide fallbacks in point
classification. It excludes successful prepared decisions and ordinary
binary64 decisions, including ordinary decisions after deferral.
Calling classify directly retains its original used_fallback flag
and force_fallback option. Unresolved matches still reach the visitor.
