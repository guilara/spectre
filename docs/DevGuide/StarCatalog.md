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
