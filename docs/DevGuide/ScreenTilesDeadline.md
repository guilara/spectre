\cond NEVER
Distributed under the MIT License.
See LICENSE.txt for details.
\endcond

# ScreenTiles wall-time decisions {#screen_tiles_deadline}

Use this opt-in feature for one physical Margin still on a Linux
multicore Charm++ node with OpenSSL, side 32, Regenerate and one writer.
Keep the exact executable, runtime, input bytes, PE count and placement.
The input must specify Rendering.Backgrounds. Use the same science file
for every process. Only the time settings and restart mode change.

## Invocation

Supply one SpECTRE YAML mapping in `SPECTRE_SCREEN_DEADLINE`. Omission
disables automatic decisions. The following example assumes at least
half an hour **remaining** when the runtime initializes. Subtract elapsed
allocation time, launcher delay and pre-initialization costs first.
Replace every allowance with a conservative bound for your workload.

~~~bash
export SPECTRE_SCREEN_DEADLINE='
WallclockHours: 0.5
ReserveSeconds: 60
CentersSeconds: 300
ParentSeconds: 30
SelectionSeconds: 60
RaysSeconds: 300
ChildSeconds: 30
ImageSeconds: 120'
SPECTRE_SCREEN_CHECKPOINT="$PWD/snapshot" \
  charmrun ++local +p2 ScreenTiles --input-file ScreenStill.yaml
~~~

Use a new private directory name separate from the image tree. On a
subsequent invocation, refresh the mapping, change to a clean working
directory and replace `SPECTRE_SCREEN_CHECKPOINT` by exactly one of
`SPECTRE_SCREEN_RESTART_CENTERS` or `SPECTRE_SCREEN_RESTART_RAYS` with
the original absolute snapshot path. Give the same absolute deck path
or a byte-identical copy. Never mix automatic decisions with either
manual STOP_AFTER control. Existing untimed modes retain their behavior.

## Timing and decisions

All eight fields are required, finite and positive. The upper bound per
field is 4294967295 seconds after conversion. Time starts at Charm timer
initialization. Use a monotonic Charm build and elapsed mode. Never use
`+useAbsoluteTime`. Runtime startup and verification consume budget.
The controller checks elapsed time at whole-batch barriers only.

* ReserveSeconds covers drain, exit and scheduling uncertainty. Set it
  aside for every decision. Equality admits the next interval.
* CentersSeconds covers preparation and all center integrations or
  restores. ParentSeconds covers owner writes, closure and verification.
  A fresh invocation must afford both. It commits the Centers parent
  before any center retirement.
* SelectionSeconds covers exchange, reconstruction and selection.
  RaysSeconds covers the whole ordinary integration or restore batch.
  ChildSeconds covers sparse writes, verification and child commitment.
  At Centers allow all three. After selection recheck the latter two.
  If short, keep the parent and issue no ordinary work.
* ImageSeconds covers Correct through verified HDF5 publication.
  At Rays prefer that path if it fits. Otherwise commit the child if
  ChildSeconds remains. A shortfall here risks all new ordinary work.
* Restarts must afford advancement. A Centers restart budgets restoration,
  selection, Rays and child. A Rays restart budgets restoration, selection,
  Rays restoration and the image. Raising the budget may be necessary.
  A delayed restart that can only repeat the same stop fails.

Owner shards can overlap integrations. Bound each interval on the critical
path. No deadline interrupts a solver, guarantees timely completion or
estimates a larger workload from a small sample.

## Results and recovery

`DEADLINE` rows give event, recovery stage, reason, elapsed seconds,
remaining seconds, reserve seconds, seconds since the last row and path.
Read the final path as a snapshot directory until publication, then as
the image manifest. `SOLVER_STARTS` gives new primary and ordinary counts.

* Status 0 with COMPLETE and IMAGE_DRAINED means the image was published.
  Verify the exact IMAGE_MANIFEST. Never restart over an existing winner.
* Status 2 with STOP and the matching stage drain means an intentional
  verified stop. Preserve the whole snapshot directory.
* Treat any other result as failure. Check for a verified image first.
  A committed parent requires manifest and all owner shards. A committed
  child additionally requires rays-manifest and all ray shards. Validation
  occurs again on restart. A pending file or shard alone cannot resume.

A kill during Centers can lose the entire batch. A kill during ordinary
work can lose all ordinary integrations, leaving the verified parent.
A full completion can leave uncommitted ray shards. Nothing is garbage
collected. Inspect existing child data before reuse. A timed Centers
restart rejects an occupied child namespace. After an interrupted child,
preserve the originals and use the verified parent in untimed Centers
restart mode only after accounting for any lost work. Keep the parent
with every child until the verified image is safely retained.

These are application snapshots. Native Charm++ `+restart` and automatic
segmented resubmission are unsupported. Do not connect status 2 directly
to the generic scheduler template. Follow the SpECTRE publication policy
when publishing code or results.
