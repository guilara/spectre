<!--
Distributed under the MIT License.
See LICENSE.txt for details.
-->
# Planning and verifying Gaia base observations

Use `spectre prepare-star-catalog` to plan a field offline or verify an
existing acquisition receipt. **A receipt covers observations only.**
Small fields support opt-in anonymous ESA acquisition. Service access
and the live response schema still need qualification. No deployable
catalogue is produced. Without a provider, acquisition requires an
existing fixture receipt or an injected service.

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
verifies. Transfer estimates are unknown. A fresh provider-free acquisition
exits 3.
Both offline forms require a complete local receipt and cache and exit 5
if missing. Repeating a verified request only reads files. Omitting an
operation requests deployment and exits 3 before acquisition. Exit 2
means fix the YAML or flags, 4 means deferred work, 5 means investigate
integrity or I/O and 6 means review resource limits. Keep sealed files
unchanged when investigating a mismatch.

## Explicit ESA smoke acquisition

With the generated Python CLI, save this example in a new directory as
`Tiny.yaml`. The field, magnitude limits and optional RA breaks can be
changed for other small fields. Start each field in its own cache.

~~~yaml
Version: 1
Provider: ESA
Release: GaiaDR4
Field: {Frame: ICRS, CenterDeg: [80.89, -69.76], RadiusDeg: 0.0044}
Depth: {GMaxExclusive: 20.5, Breaks: [19]}
RABreaks: [80.89]
Cache: tiny-cache
Output: tiny-output
~~~

~~~sh
spectre prepare-star-catalog Tiny.yaml --dry-run
spectre prepare-star-catalog Tiny.yaml --acquire-only --live
spectre prepare-star-catalog Tiny.yaml --verify-only
spectre prepare-star-catalog Tiny.yaml --offline --acquire-only
~~~

Only the second command permits network access. It needs working TLS
trust roots, a POSIX main thread with a free real-time timer, and a
private filesystem supporting the lease and durable publication below.
It sends serial read-only ADQL to the ESA Gaia Archive synchronous TAP
endpoint. No credentials, proxies, redirects or asynchronous jobs.
First check the DR4 field schema and aggregate counts. Nonempty cells
also require ordered ID queries and matching nine-column BINARY2 rows.
The cone includes its rim. RA breaks partition [0,360) with a shared
boundary owned on the right. Without breaks there is one RA stripe.
The result remains subject to the local cone tolerance described below.

One campaign allows up to 2000 base IDs, 24 requests, 16 MiB each of
wire and decoded bodies, and 900 seconds from the first journal start.
Every attempt reserves 1 MiB in each budget. Successful uncompressed
bodies must be smaller than that. Timeouts and ambiguous attempts stop
the campaign. A first 429 or 503 exits 4 and records a retry time.
Repeat the same command after that time. A second rejection stops the
campaign. Preserve the cache on error. Never reset a budget by deleting
the journal. Extend depth within the same limits by retaining the old
upper edge as a break and appending new shells. Cached responses are
rechecked on reuse. A verified repeat uses zero requests.

The final `.esa` manifest binds the exact queries, raw response hashes
and native stripe receipts. Incomplete work has no valid final manifest.
Save its SHA-256 separately and compare on replay. A successful manifest
provides local delivery integrity and agreement between service queries.
Source values and the count are not independently guaranteed by ESA.
The archive can change between requests. There is no immutable remote
revision or independent per-row photometry digest. Use this evidence
only for local experiments that accept those limitations. Preserve
ESA/Gaia/DPAC credits and follow the Gaia release citation requirements.

For an ordinary ESA cone, optional `Limits: {ReturnedRows: 10000}`
charges the full requested MAXREC for each new call, including metadata,
controls and failed calls. It uses 11 for schema, 2 for counts, 2001 for
IDs and 513 for data. Choose a fresh cache and keep this limit unchanged
on restart. HTTP rejection bodies up to 1 MiB are kept privately in the
cache in this mode. Existing request, time and byte limits still apply.

Add `--pause-after-leaf` to a live cone command to return exit 4 before
the next uncached request after one new data leaf passes validation.
Repeat without that flag to continue. The command rechecks the cached
wire responses against the journal and controls before advancing.
A final leaf can finish normally. Only the final manifest seals the
field. A pause does not extend the campaign deadline.

## Planning an exterior rank

Save this as `pilot.yaml`. To plan the scientific target alone, omit
`Pilot` and choose separate paths in `proposal.yaml`.

~~~yaml
Version: 1
Provider: ESA
Release: GaiaDR4
Field: {Frame: ICRS, CenterDeg: [81.28, -69.78], RadiusDeg: 12}
Depth: {BrightestExterior: 20000000}
Pilot: {PageRows: 1000, MaxRows: 2000}
Cache: pilot-cache
Output: pilot-output
Limits: {MemoryGiB: 1, DiskGiB: 0.25, TransferGiB: 0.03125}
~~~

~~~sh
spectre prepare-star-catalog pilot.yaml --dry-run
spectre prepare-star-catalog proposal.yaml --dry-run
~~~

`BrightestExterior` replaces the magnitude depth and excludes the
entire inclusive Field cone, regardless of its catalogue depth. It
requires ESA and forbids RA breaks. Rank all eligible exterior sources
by finite stored binary32 G ascending, then exact integer source ID
ascending. Exclude missing G, keep missing flux and colour and retain
both origin flags. No derived magnitudes or regional quotas. The
existing nine fields do not include astrometric uncertainties.

The printed ADQL is a candidate only. A non-null predicate alone does
not establish finiteness. The live service, efficient global ordering,
numeric comparison at page boundaries and archive revision all require
qualification. The CLI refuses live exterior acquisition. Only an
injected offline rehearsal can make pilot receipts. PageRows is 1–1000,
MaxRows is positive and at most the target, 2000 and three pages.
Use a dedicated cache per plan. The pilot limit never changes the
scientific target. A short page stops the rehearsal. Matching control
and science pages cannot rule out shared omissions. The receipt is
always incomplete for scientific use.

Offline verification replays BINARY2 controls and rows, validates
epoch, strict order, distinct IDs and the exterior, and compares each
canonical page and cursor. Rows within 1e-10 degrees outside the rim
require investigation and stop the rehearsal to avoid silent ownership
changes. The cursor stores hexadecimal G and a decimal ID string.
Preserve the receipt digest separately. Never mix rehearsals with
live data or the deep cone.

## Offline rank receipts for interoperability tests

The internal Python module `spectre.IO.StarCatalog.Pages` accepts a
provider-free plan, a synthetic service and a virtual clock through
`prepare`. Use a dedicated cache. The only supported evidence scope is
`offline-local-rank`. No CLI flag selects it. The normal ESA path keeps
its strict stripe and shell controls and existing limits.

A v3 acquisition checks the schema, shell populations, reference epochs
and endpoint IDs. Ordered ID and binary64 RA pages determine contiguous
stripes before science delivery. Equal RAs stay together, the right
stripe owns the boundary and the last upper edge is 360 degrees.
Each science row must match its exact ordered ID and RA control.
There is no independent regional count tree. Coordinated changes to
both streams can pass, as can changes to flux or an omission common
to all controls. This evidence cannot establish survey completeness,
photometric truth or an immutable archive revision.

Keep the SHA-256 returned by `prepare` outside the immutable cache.
`Pages.verify(plan, pin)` replays the original wire responses without a
service. The digest identifies the complete local revision, including
the journal and exact request inventory. Changing a query, plan, page,
leaf mapping or policy invalidates the pin. Use a new cache for a new
plan. Preserve incomplete evidence for recovery.

For a separate native check, include `IO/StarCatalog/Pages.hpp` and call
`star_catalog::read_local_pages(cache, pin)`. Python is trusted for the
wire-to-canonical conversion. C++ hashes the wire files and verifies the
canonical pages, controls, stripe plan and exact leaf coverage before
returning owned observations in source ID order. Local leaves have
page references and no remote query of their own. The legacy v1/v2
reader, catalogue builder and lookup interfaces do not accept v3 as
a deployment receipt.

## Configuration and limits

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

For v2, first verify the entire ESA manifest and compare its saved pin.
Each entry in `units` gives `lower`, `upper`, a `receipt` filename relative
to Output, its `sha256` and its count. Use that pin with the shared Cache.
The native reader checks the stripe predicate and each delivered row.
The `esa-local-` revision identifies local evidence. Individual units
cannot establish field coverage by themselves.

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
a trusted plan of at most 1024 pinned receipts covering
contiguous half-open RA stripes from 0 to 360 degrees. They must share
one revision, cone and shell plan. Supply the exact ordered bounds,
paths and pins from the verified ESA manifest for v2. The older v1
stripe convention is synthetic and has no stripe predicate in ADQL.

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

## Offline unity photometry

Use a verified native catalogue from build_catalog and its separately
saved manifest SHA-256. This small-catalogue development tool requires
Python, Boost 1.90 or later, little-endian IEEE arithmetic and a trusted
stationary local filesystem. It makes no archive requests. It leaves
the acquisition CLI and its unsupported products unchanged.

From a configured build directory, set BASE to the catalogue directory
and BASE_PIN to its trusted digest. To exercise the machinery with two
identical artificial templates, use fresh paths for test-cal and fits.

~~~sh
ninja -j1 StarFitCatalog
module=spectre.IO.StarCatalog.Photometry
bin/python-spectre -m "$module" test-cal --init synthetic
bin/python-spectre -m "$module" test-cal --native "$PWD/bin/StarFitCatalog" \
  --base "$BASE" --pin "$BASE_PIN" --output fits
~~~

Save the printed product SHA-256 independently. Repeat the last command
with `--verify "$FIT_PIN"` for read-only validation. Repeating without
that option resumes a partial run or checks an existing seal. Keep the
same block size (default 1024, range 1 through 32768). Preserve damaged
directories and rebuild at a fresh path. Use separate directories for
base, calibration and product. The executable is a private pipe helper.

For D1 use `bin/python-spectre -m "$module" d1-cal --init D1`. This
writes only calibration.json. Supply the authorized, preintegrated
G3ARESP1 response_fine_f32.g3aresp as d1-cal/response. Use d1-cal
and a fresh output in the fitting command. The descriptor pins the
entire 49-node table, configuration and unity log rates. There is no
automatic download or raw-library builder. Preserve ESA/Gaia/DPAC
credits and Gaia data conditions, STScI/MAST CK04 terms, F19 and
dust_extinction credits and licence, and CIE 1931 2-degree attribution
and share-alike terms. Check redistribution permission separately.

D1 fits the apparent G, BP and RP electron rates at unity with v3.5
passbands. For each CK04 template and F19 R=3.1 extinction node
A0 = j/10, the log amplitude is the mean observed minus model log
rate. Minimize the centered sum of squares plus 1e-6 A0, breaking
exact ties by lowest 31t+j. No extra distance or extinction correction.
Only null G permits recovery from the stored magnitude using zero
point 25.623715. A measured nonpositive G remains invalid. Use
star_catalog::g_rate independently of colour.

GSCFit1 stores 16-byte v2 fits in increasing base ID order. The
manifest binds the plan, ordered int64 IDs and concatenated payload.
Join by original base ordinal and full ID, never traversal position
or the short CRC. Status 1 passes the development gates. Status 2
requires explicit preview opt-in because unrounded penalized RMS
exceeds 0.01 or j equals 30. Status 3 has one usable colour band,
4 only G and 0 invalid G or a failed fit. All three leave XYZ unknown.
The v3.4 corrected excess warning at 0.1 and origin flags are separate
diagnostics. No per-source error bars are available. Closure alone
cannot validate physical colour. See the following sections for masks,
native lookup and shifted response. Deployment remains separate.

## Offline LMC foreground masks

This optional visualization step keeps the verified base and its
photometry intact. It estimates no membership probabilities. Original
retains every star, including stars without reliable astrometry.
Conservative excludes only significant positive corrected parallaxes.
HighContrast also excludes large motion discrepancies. Both filters
retain stars with neither test usable. A missing supplement row fails
the entire filtered request. Use Original without a supplement.

Use the configured build directory, Python with NumPy, Boost 1.90 or
later and trusted stationary POSIX files. BASE_PIN is the separately
saved build_catalog result. SUP_PIN is an independent SHA-256 of the
supplement manifest. This module has no network or acquisition step.

~~~sh
ninja -j1 StarVerifyCatalog
module=spectre.IO.StarCatalog.Foreground
common=(--native "$PWD/bin/StarVerifyCatalog" --base "$BASE" --pin "$BASE_PIN")
extra=(--supplement "$SUP" --supplement-pin "$SUP_PIN")
bin/python-spectre -m "$module" create Original \
  "${common[@]}" --output all-stars
bin/python-spectre -m "$module" validate Conservative \
  "${common[@]}" "${extra[@]}"
bin/python-spectre -m "$module" create Conservative \
  "${common[@]}" "${extra[@]}" --output conservative
bin/python-spectre -m "$module" create HighContrast \
  "${common[@]}" "${extra[@]}" --output contrast
bin/python-spectre -m "$module" verify HighContrast \
  "${common[@]}" "${extra[@]}" --output contrast --verify "$MASK_PIN"
~~~

Save the printed JSON pin for each product independently. Repeat create
with identical arguments after interruption. It replays decisions,
checks existing chunks and installs missing ones without overwriting
conflicts. Use separate directories for inputs and each output.
Validate computes the expected seal without writing. Verify requires
all files and replays the full computation. Keep the same --block
(default 32768, range 1 through 65536). The global acquisition CLI
still refuses optional products.

### Supplement contract

The supplier writes numbered files 0.bin, 1.bin, ... and manifest.json.
Each file covers the next 1 to 65536 base rows in numeric ID order.
Within a file any permutation is valid. A present row with nulls must
still carry its exact signed int64 ID. No padding or record header.
Use the Foreground module's CORRECTED dtype (57 bytes, big endian)
for archive-corrected. The first uint16 holds BINARY2 null bits from
the high end in the following column order.

| Field | Type and units |
|---|---|
| id | int64 Gaia DR4 source_id |
| p, ep | float64 parallax and float32 error in mas |
| x, y | float64 pmra and pmdec in mas/yr, pmra already starred |
| sx, sy, rho | float32 errors in mas/yr and dimensionless correlation |
| ruwe, params, bad | float32 RUWE, int16 fitted bits, ASCII boolean |

Archive-corrected p already subtracts tentative_parallax_bias once.
For raw-with-bias use RAW (65 bytes), raw p and an appended float64
bias in mas with null bit 0x10. A null bias disables parallax. Never
supply a second correction. The supplier must attest this provenance.
For independently checked partitions, construct the descriptor using
the module's canonical encoding and record the returned hash outside
the supplement directory.

~~~py
from spectre.IO.StarCatalog import Foreground as fg

# parts contains [row_count, sha256_hex] for each file in rank order.
spec = fg.descriptor(base_pin, "archive-corrected", parts, fg.PROFILE)
data = fg.canonical(spec)
with (supplement / "manifest.json").open("xb") as stream:
    stream.write(data)
supplement_pin = fg.digest(data)
~~~

The descriptor binds Astrometry1, gaiadr4.gaia_source, J2017.5 TCB,
units, base and correction. Use fg.PROFILE only to attest compatibility
with the frozen LMC population or an explicitly verified subset.
Conservative also accepts None. Both filters require a footprint
contained in the ICRS 12 degree cone at (81.28, -69.78) degrees and
exclusive depth at most G 20.5. The refit HighContrast action with
the same input arguments audits only the full corrected population.
It checks sorted position, magnitude, ID and astrometry digests.
It never replaces the built-in reference. Use Test_Foreground.py for
a self-contained synthetic example with shuffled supplemental rows.

### Decisions and future lookup

Require reliable fitted bits, finite RUWE at most 1.4 and positive
finite relevant errors. A true unreliable flag vetoes both tests.
A null flag alone permits evidence. Reject if corrected parallax is
strictly above 0.2 + 5 hypot(ep, 0.05) mas. The 0.05 term is provisional.
HighContrast uses squared distance strictly above 25 after projecting
motion and correlated covariance onto the LMC tangent axes and adding
the reference variance. The reference uses both-usable parallax
survivors within 3 degrees and G below 19, withholding SplitMix64(id)
modulo five equal to zero. Fit component medians and squared scaled
MAD minus median observed variance with a 0.01 variance floor.

Foreground1 has one byte per base ordinal. Authenticate manifest.json
against its saved pin, then plan.json, base digest, ordered LE int64
ID hash and concatenated payload digest. For original base ordinal i
and block B read byte i mod B of file (i - i mod B).mask. The low
two bits mean usable parallax and motion. Values 4 and 8 encode their
respective rejections. Keep when byte AND the requested cut is zero.
Cuts are 0, 4 and 12 for Original, Conservative and HighContrast.
Only HighContrast computes bit 8. Original stores zeros without testing
either measurement. Never upgrade a weaker product or use KD visit
order. No runtime astrometric join is needed. Retain ESA/Gaia/DPAC
credit and applicable DR4 data-use conditions.

## Native stellar lookup

Link StarCatalog (Boost 1.90 or later) and include Lookup.hpp. The
following example takes four directory and SHA-256 pairs in order
for a verified native base, KD index, synthetic fits and HighContrast
mask. Save each pin independently at preparation. For the D1 bundle
request FitModel::D1. Both attachments must name exactly this base.

~~~cpp
#include <cstdio>
#include "IO/StarCatalog/Lookup.hpp"

int main(int argc, char** argv) {
  using namespace star_catalog;
  if (argc != 9) {
    return 2;
  }
  const Lookup stars(
      {argv[1], argv[2]}, PinnedDirectory{argv[3], argv[4]},
      FitProduct{{argv[5], argv[6]}, FitModel::Synthetic},
      MaskProduct{{argv[7], argv[8]}, Selection::HighContrast});
  size_t strict = 0;
  const auto stats = stars.visit(
      {{81.28, -69.78}, 1.2}, [&](const Star& star) {
        if (star.membership == Membership::Inside and star.selected) {
          strict += star.unity_available();
        }
        return true;
      });
  std::printf("%zu selected, %zu strict, %zu unresolved\n",
              stats.selected_inside, strict, stats.unresolved);
  return stats.cancelled or stats.coverage != Coverage::Contained;
}
~~~

Lookup(base) uses the original ID order and no filtering. Pass
std::nullopt for an omitted index, fit or mask. An index selects
the same left-first order as KdTree::visit. A supplied mask requires
its exact Selection, including Original if checking an all-zero
product. Omitting the mask also retains everyone. Only filtered
products carry an astrometric assessment. Check bit values 1 and 2
for usable tests and 4 and 8 for rejection reasons. No filter is
inferred from sky position.

Every Star carries the original base ordinal, exact Observation,
membership, selected flag, G rate and state, plus optional Fit and
mask byte. No astrometry, calibration files or Python are required
for lookup. Treat GState::Missing as a null G with failed recovery
and Invalid as a measured unusable flux. Both have NaN g. Measured
and Recovered remain usable independently of selection and fit.

| Stored fit | Strict unity | Preview unity | Meaning |
|---|---|---|---|
|Absent|No|No|Base G only|
|0|No|No|Invalid G or fit_failed() with usable G|
|1|Yes|Yes|Development parameters|
|2|No|Yes|Outside strict domain|
|3 or 4|No|No|Insufficient colour|

Preview requires unity_available(ColorMode::Preview). The signed
excess warning is independent of eligibility. At ambiguous rounded
codes use stored flags. Lookup alone supplies no shifted XYZ
or physical colour validation. Synthetic parameters are test data.

All inside and unresolved rows reach the callback, including excluded
ones. Check membership and selection separately. Lifetime ends on
return unless the caller copies the Star. False stops the traversal.
Counts include that last callback. Check cancelled before using totals.
Exceptions propagate and earlier callback effects remain. Coverage
describes footprint containment even for zero hits. Visits can share
one immutable reader with independent callbacks and scratch.

Open authenticates the base and all requested components before use.
An invalid or missing attachment throws. The GSC10LE! base fixes the
release, epoch and schema. The sidecars bind this identity through
the base pin. The reader checks ordered signed IDs, plans, chunks,
digests, model and policy, per-row CRC and flag consistency. A trusted
producer must establish correct fits and astrometry. A self-consistent
false provenance cannot be diagnosed from these products alone.

Keep all files stationary and immutable through the last visit.
Use trusted local regular files. Open scans every product. The index
path retains the verified base and tree mappings and uses existing
linear KD validation scratch. Never replace, edit or truncate a file
while any reader, copy or visit can reference it. A late truncation
can fault the process. Copies share the snapshot. Product mappings
are read-only and their descriptors close immediately after mapping.
The last owner releases them. Copy a Star to keep it after a callback.

For repeated KD queries, the reader tries to map all requested product
chunks together. It verifies the actual mapped bytes before returning.
Each hit uses the original base ordinal and checks the exact source ID.
Fit chunks have a 64-byte header and 16 bytes per record. Mask chunks
use one byte per record without a header. Each has its own block size.

Inspect `stars.storage()` to see the selected ProductAccess. None
means no records to attach. Sequential uses bounded reads in ID order.
Mapped retains the product chunks. On 64-bit Linux, admission uses
at most one quarter of the remaining map slots and address space,
capped at 4096 maps and 512 MiB per reader. It counts current process
mappings and reads the system map limit and process address limit.
Each file counts separately, rounded up to the system page size.
Concurrent product admissions are serialized. Unrelated allocations
can still race the estimate.

MapLimit and ByteLimit select verified reads before any product map.
UnknownCapacity does the same on other systems or if capacity cannot
be determined. Any integrity or mapping failure throws and releases
partial state. Read visits cache one chunk per product, at most 524352
fit bytes and 65536 mask bytes plus transient reads. Use larger writer
blocks to reduce mapping overhead, especially for repeated KD visits.

- `storage().mappings` and `storage().mapped_bytes` count retained
  product maps and page-rounded virtual bytes. Resident memory varies.
- `LookupStats::product_reads` counts chunk loads. `product_bytes`
  counts requested bytes including repeated loads and fit headers.
  Both are zero for mapped visits.
- `logical_bytes` counts product record bytes delivered, including
  excluded stars and the final callback on cancellation.

Visit counters exclude open verification, base and tree work. None of
these counters measures physical disk traffic.

## Frequency-shifted stellar response

Use `Response` for one resolved image of one fitted star. Supply
the frequency ratio g (observer over source) and the image solid
angle divided by the source solid angle, mu. The reference spectrum
is the stationary apparent source flux density. The branch must have
a known unsigned area ratio. Handle parity and critical or unresolved
images separately. A pure boost gives mu = 1/g². The evaluator never
assumes this relation.

For incident F per frequency, the observer receives mu g³ F(nu/g).
Per wavelength it receives mu g⁵ F(g lambda), in W m⁻² nm⁻¹. Total
energy flux scales by mu g⁴. The table integrates against CIE 1931
2-degree functions from 360 to 830 nm in the observer frame with
683 lm/W. XYZ is linear, with Y in lux. Do not multiply by another
Doppler factor, pixel area, determinant, distance or extinction.
The stored G is still a stationary photon count rate. No shifted G
or validation of physical stellar colours is implied.

The following example takes the base, KD and D1 fit directories with
their respective pins, then the shifted table file and its separate
pin. It evaluates a single branch with g = 1.013 and mu = 2.75 for
each definite selected hit. It counts only available strict results.

~~~cpp
#include <cstdio>
#include "IO/StarCatalog/Response.hpp"

int main(int argc, char** argv) {
  using namespace star_catalog;
  if (argc != 9) {
    return 2;
  }
  const FitProduct fits{{argv[5], argv[6]}, FitModel::D1};
  const Lookup stars({argv[1], argv[2]},
                     PinnedDirectory{argv[3], argv[4]}, fits);
  const Response response(fits.model, argv[7], argv[8]);
  size_t available = 0;
  double y = 0.;
  stars.visit({{0., 0.}, 180.}, [&](const Star& star) {
    if (star.selected and star.membership == Membership::Inside) {
      const auto image = response.evaluate(star.fit, fits.model, 1.013, 2.75);
      if (image.xyz) {
        y += (*image.xyz)[1];
        ++available;
      }
    }
    return true;
  });
  std::printf("%zu supported, %.17g lux\n", available, y);
}
~~~

A checked Fit can also be passed directly. A Fit does not carry its
model. Always pass the model used to verify it. Lookup authenticates
the GSCFit1 plan. The response checks the supplied model independently.
Strict accepts status 1. Pass ColorMode::Preview explicitly to include
status 2. Missing products, status 0, 3 or 4, invalid fits, mismatched
models, missing shapes, stencil gaps and numerical failures return
distinct ResponseStatus categories with absent XYZ. Keep selection,
membership, stationary G and response eligibility separate.

The supported closed g interval is [0.72, 1.38]. Nonpositive or
nonfinite g is invalid. Other outside shifts are unsupported.
Negative or nonfinite mu is invalid. Explicit zero area returns
available zero for an otherwise supported input. Positive light
overflowing or rounding to zero returns NumericalRange. Check the
optional before computing a colour or ratio. Black has no defined
chromaticity.

GSCXYZ1 D1 uses a separately supplied immutable file with SHA-256
`21e8d7dd679933b595165bbf82de9557f9ef90b1777c11dab2ef8c1fc6039d8d`.
Its fixed layout is 133 by 59024 by 3 little-endian binary64 natural
logs of absolute XYZ at unit amplitude and unit mu. The axes are
increasing g = 0.72 + i/200, the original D1 shape 31t+j, then X,Y,Z.
All entries are supported. The exact digest binds the entire layout.
The independent 49-node fitting calibration remains mandatory for
D1 preparation. Its relative logs are incompatible with this reader.
Use authorized local calibration data only. The synthetic test profile
is separate. No tables are distributed or downloaded.

Open verifies the file and retains a shared read-only mapping. Keep it
immutable through the last copy. Evaluation interpolates four nodes
in linear g on each log channel, then includes log amplitude and log
mu before exponentiation. No file opens or mutable shared scratch are
needed per image. See the photometry credits and data terms above.

## Portable Gaia DR4 D1 catalogues

Build StarCheckD1 with Python enabled and Boost 1.90 or newer. Put the
same build's bin directory on PATH. Run
`spectre star-catalog package --help`. The following commands assemble
the pinned complete deep and ranked selections. Use a private output
directory on the same filesystem as its parent, one writer, immutable
sources and no concurrent changes to the destination. Use an absent
destination for the first stage. Do not feed unpublished files to clients.

~~~bash
pkg() { spectre star-catalog package "$@"; }
a=(--base "$I/Original" --fits "$J/Original" --response "$XYZ"
   --notices "$J")
pkg plan "${a[@]}"
pkg stage "$root" "${a[@]}"
# Only after independent verification and lookup for the exact index.
pkg complete "$root" --index "$AIndex" --index-pin "$AIndexSHA" \
  --verified-lookup
# Retain the printed inventory SHA256 separately as LMC_SHA.
pkg verify "$root/LMC.yaml" --pin "$LMC_SHA"
pkg list "$root/LMC.yaml" --pin "$LMC_SHA"
e=(--base "$I/Exterior" --fits "$J/Exterior" --index "$EIndex")
pkg plan --population Exterior "${e[@]}"
# Apply the same approval requirement to Exterior.
pkg extend "$root" "${e[@]}" --index-pin "$EIndexSHA" \
  --verified-lookup --lmc-pin "$LMC_SHA"
pkg verify "$root/AllSky.yaml" --pin "$ALL_SHA"
~~~

I and J hold the verified bases and fits respectively. J also supplies
LICENSE.txt, extinction.LICENSE and upstream.md. XYZ is the absolute
shifted table local.bin. Plan counts inputs and estimates 4 KiB rounding.
Allow extra space for directories, inventory, descriptor and filesystem
metadata. Input verification occurs during assembly. The lookup option
is an operator attestation. Retain independent verification and query
receipts for each tree pin. The packaging command additionally reopens
the copied tree and validates its base and D1 bindings natively.

### StarCatalog-1

The wire format is canonical JSON in YAML 1.2, UTF-8, sorted object
keys, two-space indentation and one final LF. See Package.descriptor.
Only the exact schema and values for these two views are supported.
Reject duplicate keys, duplicate or reordered assignments, unknown
fields, paths and versions. Never interpret an arbitrary path from the
file. Generate the allowed relative names from the descriptor name.
Paths start at its containing directory. Require independent regular
files and directories without symbolic links within the view.

The kind is GaiaDR4 and model D1-CK04-F19-v1.3. Frame ICRS, degrees
[81.28, -69.78, 12] give RA, Dec and closed cone radius. A null epoch means no
override. Read J2017.5 TCB from the authenticated import.json schema.
Rates are electrons per
second. Original includes foreground and all fit statuses at G < 20.5.
Exterior covers the complement at a different depth, ranked by stored G
with signed source ID breaking ties. LMC alone has no coverage outside
the cone. Empty results within coverage have a different meaning.
Native import envelopes alone cannot express these selection limits.

Populations are Original in LMC and Original then Exterior in AllSky.
Each binds its name, row count and coverage to the fixed complete
selection pins. Base and fits pairs contain the relative manifest and
its SHA256. The index pair authenticates the entire tree. GSC11LE!
uses manifest, import.json, locations, rows and its own block index.
GSCFit1 uses manifest.json, plan.json and zero-based 1024-row .fit
chunks including the short tail. The DR4KD1LE tree is separate.
The response array binds relative filename, file SHA256, GSCXYZ1 and
Y units. The runtime requires neither the writer lease nor the fitting
grid, raw sources, original machine, masks or other search paths.

Checksums/VIEW.sha256 is sorted by relative pathname. Each line is
lowercase SHA256, two spaces, path and LF. It covers the descriptor,
all dependencies and notices, excluding itself. AllSky additionally
covers the unchanged LMC descriptor and inventory. The independent
external trust anchor is SHA256 of the inventory bytes. Verify that
pin, the exact descriptor, native seals and all file hashes before
using a view. The verified list includes its own inventory. Only copy
listed paths. Extension never changes an existing name. Each file is
published exclusively from a flushed temporary file outside the tree.
The descriptor is last. Repeat with identical arguments to verify and
reuse matching files. Preserve conflicts for investigation and use a
fresh root if needed. Do not delete or replace an earlier winner.

Run `StarCheckD1 --help` for the native open and optional cone probes.
Input lines give label, RA, declination and radius in degrees. Output
gives label, signed ID, ordinal, Membership, fit status, flags, shape,
log amplitude, residual, excess, ID CRC, strict and explicit preview
ResponseStatus and strict XYZ when available. Probe small fields.
The availability check requests preview only for diagnostics. No
preview colour is substituted. Open one population at a time.
A future ScreenTiles StarCatalog File option could select a descriptor.
No rendering input or simultaneous runtime is implemented here.

## Generate a synthetic point sky offline

The real observation workflow above uses `spectre prepare-star-catalog`.
For a deterministic test workload use `spectre generate-synthetic-sky`.
It runs locally without observation files, transport or a previous sky.
ScreenTiles synthetic mode is a separate workload.

Use a Python-enabled SpECTRE build with the CLI configured. From the
checkout, set the path to your build and choose an empty working directory.

~~~sh
export PATH="$PWD/build-debug/bin:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir synthetic-example && cd synthetic-example
spectre generate-synthetic-sky --help
cat > sample.yaml <<'YAML'
Version: 1
Preset: v2.1
Output: sample
Sample: true
ChunkSize: 317
YAML
spectre generate-synthetic-sky sample.yaml --dry-run
spectre generate-synthetic-sky sample.yaml --generate
spectre generate-synthetic-sky sample.yaml --verify-only
~~~

The sample generates every hundredth physical row directly, starting at
zero. It has 200,000 rows and 9.6 MB of payload. The full configuration
below writes 20 million rows and 960 MB of payload. Allow extra space for
metadata and temporary files. The writer requires a 16 MiB reserve. A
preview needs an additional 64 MiB of free space and uses about 0.5 GiB
of memory. Catalogue generation uses NumPy. Only preview rendering needs
SciPy and Pillow.

~~~sh
cat > full.yaml <<'YAML'
Version: 1
Preset: v2.1
Output: sky
Sample: false
YAML
spectre generate-synthetic-sky full.yaml --generate
spectre generate-synthetic-sky full.yaml --verify-only
spectre generate-synthetic-sky full.yaml --preview images
~~~

Choose one operation explicitly. Output is relative to the YAML file.
Preview paths are relative to the working directory. Both require fresh
destinations. To resume an interrupted generation use the original YAML
with `--resume`. It checks the plan and completed blocks and refuses a
sealed destination. To regenerate displays, supply another new preview
path. No generator runs during verification or preview. The command
prints JSON on success. Usage errors return 2, integrity or I/O errors
return 5 and insufficient space returns 6.

Version 1 describes the YAML. The binary schema and recipe have separate
versions. Use one of these presets.

- `v1` includes an isotropic field, warped disks with eight embedded
  clusters, a bulge and two clouds.
- `v2` replaces the last 600,000 isotropic stars by four landmarks.
  The historical sharp radius step creates a stripe on the shorter arm.
- `v2.1` keeps the same draws and replaces only that 0.18 degree step by
  a cubic transition from 0.75 to 0.91 in the arm's uniform variate.

Optional `Seed` is an unsigned 32-bit integer. The reference seed is
728435921. Other seeds create custom skies. Keep the preset and seed
with each source ID when comparing skies. Optional `ChunkSize` sets
the number of generated rows per batch from 1 to 100000. It defaults
to 100000. Storage and verification use fixed blocks. For byte-level
comparisons pin the numerical environment, including NumPy and BLAS.

### Reading synthetic blocks

The catalogue is self-contained. Move the entire directory, then update
Output in the YAML. A full product has `manifest.json` and
`manifest.complete`. A sample has `sample.json` and `sample.complete`.
The completion marker contains the SHA-256 of the manifest. The payload
digest covers the concatenated bytes of 200 relative files from
`000.bin` through `199.bin`. The writer also keeps `plan.json` and
per-block `.sha` checkpoints. The authoritative exposure is the top-level
`exposure` entry. The legacy `config` section preserves original recipe
parameters, including an unused trial stretch.

~~~python
from pathlib import Path

from spectre.IO.StarCatalog import SyntheticCatalog, SyntheticSky

recipe = SyntheticCatalog.Recipe("v2.1", sample=False)
for rows in SyntheticCatalog.stream(Path("sky"), recipe, only=["spiral"]):
    vectors = SyntheticSky.inertial(rows)
    xyz = rows["XYZ"]
~~~

Use the build's `python-spectre` interpreter. Omit `only` for all rows
or use `disable=["one", "two"]` to exclude the clouds. Exhaust the stream
to check the full payload digest. The packed little-endian 48-byte fields
are uint64 id, float64 lon and lat in degrees, uint8 component and pop,
uint16 T in kelvin, float32 A at 550 nm in magnitudes, float32 intrinsic
relative Y (L) and three float32 attenuated XYZ values. Population codes
0 through 4 indicate cool giant, older, intermediate, young and hot.
Keep IDs as unsigned integers. Some manifest endpoints are decimal strings.

The table lists codes and names from
`src/IO/StarCatalog/Python/SyntheticSky.py`. The common entry point is
`generate_synthetic_sky`.

| Code | Filter | Generator |
|---|---|---|
| 0 | iso | `generate_isotropic_field` |
| 1 | thin | `generate_disk(thin=True)` |
| 2 | thick | `generate_disk(thin=False)` |
| 3 | bulge | `generate_bulge` |
| 4 | one | `generate_cloud_one` |
| 5 | two | `generate_cloud_two` |
| 6 | spiral | `generate_spiral_galaxy` |
| 7 | globular | `generate_globular_cluster` |
| 8 | open-cluster | `generate_open_cluster` |
| 9 | red-association | `generate_red_association` |

Subtract 2^63 from each ID. For v1 the result is the physical row index.
For both v2 variants the three successive ranges are [0,2400000),
[20000000,20600000) and [3000000,20000000). Block 28 mixes globular
and open-cluster rows. Never derive a file offset from the ID alone.

The fixed right-handed sphere aligns local east and north at synthetic
(−80°, −33°) to RA 81.28°, Dec −69.78°. The analytic multi-lobe XYZ
approximation follows Wyman, Sloan and Shirley (2013), *Simple Analytic
Approximations to the CIE XYZ Color Matching Functions*. No CIE data
table is distributed. Planck spectra at 380–780 nm in 5 nm increments
are normalized by intrinsic Y before one combined attenuation at unity
frequency shift. These relative units carry no measured Gaia bands,
D1 fits, astrometric validity or calibrated lux.

Use the individual source vectors, unsigned IDs and spectra in a dedicated
synthetic adapter. Native observation, fitted-response and page readers
expect different products. A future adapter must define shifted response,
domain checks and branch identity. The optional `sky.png`, `landmarks.png`,
`camera-replay.json` and v2-family `spiral.png` are for inspection.
Sample previews weight light by 100, which preserves the expected scale
but increases visible shot noise.

## Separate deep and ranked Gaia DR4 surveys

Use the sibling `spectre star-catalog` group for a deep LMC cone or a
ranked exterior. Keep using `prepare-star-catalog` for ordinary fields
and RA stripes. The two survey bases stay separate. Use a POSIX local
filesystem with reliable flock, fsync, hard links and atomic rename.
Use the standard SpECTRE Python environment with Click and NumPy, the
CLI and a C++20 build with Boost 1.90 or later for native tools.

From a configured build and the repository root, these commands prepare
the tools and two example JSON policies. Planning is offline.

~~~bash
B=build-release-debug
cmake --build "$B" --target cli StarImportCatalog StarVerifyCatalog \
  StarFitCatalog -j 2
export PATH="$PWD/$B/bin:$PATH"
printf '%s\n' '{"population":"Original","limit":20.5}' > cone.json
printf '%s\n' '{"population":"Exterior","target":20000000}' > outer.json
spectre star-catalog plan cone.json
spectre star-catalog plan outer.json
~~~

The inclusive 12 degree cone is centred on ICRS (81.28, -69.78)
degrees. Original retains G below 20.5. Exterior uses the exact
complement and selects the first target rows by stored binary32 G
and signed integer source ID. The target can be 1 through 20 million.
Keep decimal ID strings intact. Do not use a spreadsheet to edit IDs.

### Offline use

Obtain the authoritative SHA-256 of each manifest independently.
For a new campaign use its manifest.json and omit the evidence option.
For an archived ranked campaign use its sealed manifest.json. For a
historical cone use manifests/catalogue.json with the additional
trusted digest of the acquisition root SHA256SUMS. Keep the source
trees stationary and read-only. For the historical cone also supply
the authenticated G3C1a1 selection, its external digest and the
corresponding cold store. The mask is optional for a new cone.
Exterior refuses masks.

~~~bash
spectre star-catalog verify-source "$CONE" --pin "$CPIN" \
  --evidence "$SUMSPIN" --other "$OUTER" --other-pin "$EPIN"
spectre star-catalog import "$CONE" --pin "$CPIN" --evidence "$SUMSPIN" \
  --mask "$MASK" --mask-pin "$MPIN" --store "$STORE" \
  --selection "$CSV" --selection-pin "$SPIN" --output cone-base \
  --native-dir "$B/bin"
spectre star-catalog import "$OUTER" --pin "$EPIN" \
  --selection "$OTHER_CSV" --selection-pin "$OTHER_SPIN" \
  --output outer-base --native-dir "$B/bin"
~~~

The selection is a UTF-8 CSV. Use header `file,start,stop` with
manifest-relative filenames and nonempty zero-based half-open ranges
or `file,row,id,sha` with a zero-based offset and SHA-256 of the
56-byte row. Extra annotations are ignored. All selected offsets must
be distinct. The pilot limit is 250,000 rows. For a separately planned
complete import replace both selection options by `--complete`.
The reader authenticates the entire parent and checks ownership,
calibration units, nulls, ID uniqueness and coverage even for a pilot.
It checks cached wire hashes, controls and both edge groups where
available. `verify-source --replay all` reselects every cached group.
Archived cone response hashes have no corresponding science bodies.
The cone reader verifies the selected NPY rows and archived controls.

Record each returned base pin separately. Repeat its import command
with `--verify "$BASE_PIN"` for read-only parent and locator checks.
A fresh import requires an absent output and an existing private
parent directory. A crash may leave a hidden or temporary staging
directory. Preserve it for diagnosis and start in a fresh destination.
Never promote an interrupted directory manually.

~~~bash
StarVerifyCatalog cone-base "$BASE_PIN"
python-spectre -m spectre.IO.StarCatalog.Photometry d1 --init D1
ln -s "$ABSOLUTE_D1_RESPONSE" d1/response
python-spectre -m spectre.IO.StarCatalog.Photometry d1 \
  --native "$B/bin/StarFitCatalog" --base cone-base --pin "$BASE_PIN" \
  --output cone-fit
~~~

Repeat the last command with `--verify "$FIT_PIN"` to reopen. Use the
other base, pin and a new output for the exterior. Verify the response
and retain its D1, passband and model notices. Use status 1 for strict
colour, require explicit preview permission for status 2, and keep
colour unknown for 3 and 4. Do not replace measurements with fitted or
recovered G. Keep ESA, Gaia, DPAC, CIE and upstream notices and follow
the release terms, SpECTRE license and publication policy.

### Formats and recovery

GaiaSurvey1 envelopes contain canonical JSON state and its SHA-256.
The policy fixes schema and ownership. Bands carry half-open bounds
and histogram scales. Wire maps query keys to body digests and parts
maps partition keys to JSON receipt digests. Receipts bind limits,
histogram, control and science queries, selected and available counts,
endpoint IDs, boundary probes and payload SHA-256. Groups are capped
at 44,000 rows below MAXREC 50,000. Separate ID, G and epoch controls
check membership. Empty bands still require controls. A single bin
over capacity stops the campaign. Recheck release and schema before
sealing and retain the externally recorded manifest digest.

GaiaImport1 in import.json binds the parent pins, scope, selection,
ordered file inventory with counts and hashes, mask digest and the
Gaia DR4 ICRS J2017.5 TCB schema. Native GSC11LE! uses zero stripes,
an all-sky bounding envelope and the SHA-256 values of import.json
and locations. Its envelope implies no sky completeness. Each sorted
row has a nine-byte little-endian locator (uint32 inventory index,
uint32 offset, uint8 mask or 255 for absent). Both indices start at
zero. Preserve every cone row. Conservative B keeps mask & 4 equal
to zero and HighContrast C keeps mask & 12 equal to zero. Legacy
GSC10LE! retains its stripe requirements. The base ceiling remains
33,554,432 rows. Sort runs use at most 32,768 rows each and fan-in
2 to 32. Allow 130 bytes per row during merge plus index, inventory,
existing outputs and headroom. Verification retains sorted int64
keys and maps the base and locations.

### Future network use only

Only after separate authorization use
`spectre star-catalog acquire cone.json --root new-cone --live`.
Use the other policy with a separate root for Exterior.
`spectre star-catalog status new-cone` reads local progress.
For a recoverable interruption use
`spectre star-catalog resume cone.json --root new-cone --live`.
No credentials are needed or accepted. Only the official HTTPS
service is used. A single writer records intent before submission,
reattaches to known jobs, honours Retry-After and skips verified work.
Connect failures before sending and explicit rejections can back off.
A confirmed aggregate timeout can subdivide a bounded band. Changed
policy, access denial, uncertain submission, expired job, integrity
failure or sealed manifest precludes automatic resubmission. Preserve
the root for operator review. Never delete intent to force a retry.
Plan reports job, call, byte and time ceilings. The clock continues
while paused. Live operation depends on unchanged provider limits,
data model, release and service behaviour.

### StarSpatial command

Build target StarSpatial with the same StarCatalog library. Run
`StarSpatial --help` for positional arguments. Supply trusted SHA256
pins for each manifest and for the tree. Build prints the new tree
pin once. Preserve it externally. Verify opens the tree and optionally
prints candidate ordinals (C), exact inside ordinals (K) and, only
when present, unresolved ordinals (U) per field. Use query
with a pinned D1 product for exact membership including unresolved
rows. Pass two dashes as separate arguments in place of index path
and hash for a base block scan. Use small cones since query buffers
hits. Query files contain whitespace-separated name, RA, declination,
closed radius in degrees and repeat count from 1 to 1000 per line.

O gives open nanoseconds, ProductAccess value, mapping count and
mapped product bytes. Q gives field, zero-based visit, nanoseconds,
inside, unresolved, chunk reads, requested bytes and Coverage.
S on first visits gives base ordinal, ID, Membership, GState, strict
and preview eligibility, amplitude bits, shape, status, flags, residual,
excess and ID checksum. Enum numbers follow Lookup.hpp and its
includes. Check exit status and unresolved counts before use.

### Catalogue preparation and independent verification

Use a normal SpECTRE build with Python enabled, Boost 1.90 or newer
and the desired site dependencies already available. Build the
catalogue targets and put that build's bin first on PATH.

~~~bash
cmake --build "$B" -j1 --target StarSpatial StarCheckD1 \
  StarImportCatalog StarVerifyCatalog StarFitCatalog
export PATH="$B/bin:$PATH"
StarSpatial --help
spectre star-catalog --help
spectre star-catalog package --help
~~~

Only for a separately authorized future acquisition, plan with
`spectre star-catalog plan policy.json` and use
`spectre star-catalog acquire policy.json --root new-survey --live`.
Use the correct policy and a distinct root per survey. New surveys
have their own pins. The packaged profile above is specific to the
already authenticated complete bases and D1 fits.

The following historical creation sequence uses the full acquisition
inputs described above. Use a fresh output per operation. The mask
is retained as sensitivity metadata only. Never rebuild a sealed tree.

~~~bash
spectre star-catalog import "$CONE" --pin "$CPIN" --evidence "$SUMSPIN" \
  --mask "$MASK" --mask-pin "$MPIN" --store "$STORE" --complete \
  --chunk 32768 --fan 4 --output "$I/Original" --native-dir "$B/bin"
spectre star-catalog import "$OUTER" --pin "$EPIN" --complete \
  --chunk 32768 --fan 4 --output "$I/Exterior" --native-dir "$B/bin"
~~~

For each population separately set BASE to its output, BASE_PIN to
the returned manifest digest, FITS and INDEX to absent directories
and D1 to the pinned unity calibration directory. Keep the resulting
fit and tree digests outside their products.

~~~bash
python-spectre -m spectre.IO.StarCatalog.Photometry "$D1" \
  --native "$B/bin/StarFitCatalog" --base "$BASE" --pin "$BASE_PIN" \
  --block 1024 --output "$FITS"
StarSpatial build "$BASE" "$BASE_PIN" "$INDEX"
~~~

For existing products run only read operations. The tree pin is the
SHA256 of the complete tree file. Verify the base and spatial binding
before querying. Use the portable commands above after separate
lookup acceptance. No index construction needs D1 or XYZ.

~~~bash
StarVerifyCatalog "$BASE" "$BASE_PIN"
StarSpatial verify "$BASE" "$BASE_PIN" "$INDEX" "$TREE_PIN"
printf 'field 81.28 -69.78 0.06 1\n' > fields.txt
StarSpatial query "$BASE" "$BASE_PIN" "$INDEX" "$TREE_PIN" \
  "$FITS" "$FIT_PIN" fields.txt
~~~

With a verified package, use the same commands with Base, Index
and Fits under the selected population. Take the three digests
from the corresponding manifest and tree pairs in the authenticated
descriptor. Native loading needs neither the acquisition directories
nor the unity fitting calibration.
