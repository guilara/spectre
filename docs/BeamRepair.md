\cond NEVER
Distributed under the MIT License.
See LICENSE.txt for details.
\endcond
# P7A.2 fixed-budget beam repair

Run each block from the repository root in the same Bash session. Stop on any
error. The commands assume an existing configured Kokkos build. Only the
explicit trace commands integrate beams. Keep one writer per prefix on a
filesystem supporting hard links. Resume with the same plan and rows prefix.
After interruption only published chunks are reusable. A process killed
during a solve can lose work in that chunk.

## Build and test

```bash
cmake -S . -B build-kokkos
cmake --build build-kokkos --target PyInformer PyRayTracer cli -j 1
tests='BeamRepair|BeamCalibration|BeamNeighbors|BeamValidation'
tests+='|BeamRefinement|RenderBeams'
ctest --test-dir build-kokkos --output-on-failure \
  -R "^Unit\.Visualization\.Python\.($tests)$"
```

## Set up a fresh study

Run mkdir once. If the directory already exists, choose a fresh O for a new
experiment. For a resume, restore the variables and skip mkdir.

```bash
O=out/repair7a2
V=out/validation5b
BC=out/beam_comparison
R=(build-kokkos/bin/spectre study-beam-repair)
BASE=(--replay-beams "$BC/Beam_beams.h5"
      --replay-beams "$BC/Beam_beams_batch1.h5")
SCENE=(--mass 1 --spin 0.5 --distance 50 --inclination 90
       --projection perspective --fov 30 --resolution 128 96
       --integration-time 500 --num-threads 2)
B=("--request" "$V/B_request.h5" "${BASE[@]}")
C=("--request" "$V/C_request.h5" "${BASE[@]}")
PLAN=("${R[@]}" plan "${C[@]}" --cohort-from out/calibration7a1/C_summary.json
      --cohort-quadrature 16 32 -o "$O/C")
TRACE=("${R[@]}" trace "$O/C_plan.json" "${BASE[@]}" "${SCENE[@]}"
       -o "$O/C_rows")
SCORE=("${R[@]}" score "$O/C_plan.json" "${C[@]}" --rows "$O/C_rows"
       --reference "$V/C_rays")
mkdir "$O"
```

## B smoke test

U screens at 16 × 32. Up to three new launches are shared across the three
requested targets. Score at 8 × 16 only.

```bash
"${R[@]}" plan "${B[@]}" --arm U --budget 0 --budget 3 -o "$O/B"
"${R[@]}" trace "$O/B_plan.json" "${BASE[@]}" "${SCENE[@]}" -o "$O/B_rows"
"${R[@]}" score "$O/B_plan.json" "${B[@]}" --rows "$O/B_rows" \
  --reference "$V/B_rays" --quadrature 8 16 -o "$O/B_smoke"
```

## C preview and baseline

Both planning commands and all scoring commands integrate zero beams.
The preview writes nothing. The study uses the fixed rules directly, including
the full floating-point value of 2π. Only the primary IDs come from calibration.
The reference prefix expands internally to the saved ordinary-ray chunks.

```bash
"${PLAN[@]}" --dry-run
"${PLAN[@]}"
"${SCORE[@]}" --quadrature 8 16 --quadrature 16 32 -o "$O/C_base"
```

Before tracing, check 16,640 rows in batches 0 and 1, 27 of 28 parents,
13 each for M and E, and the overlap and differences in C_plan.json.
Check the saved target radius 100, disabled independent escape cutoff,
MaxRedshift 5 and both tolerances 1e-6. The trace stage checks the live key.
Inspect C_base_table.txt for strict B disagreement near 1.23575 at 8 × 16
and 0.858712 at 16 × 32. At the latter density expect mean 0.0318 and
white and texture relative L2 near 0.0307 and 0.0663. The historical 0.308
rad RMS used joint A/B/reference support. Compare M and E detection shares
for visibility (0.634, 0.652), squared angle (0.737, 0.714) and texture
(0.610, 0.390). Diagnose discrepancies before proceeding.

## First pilot

At most 130 unique launches across five arms. Missing later levels are
listed as untraced. Inspect the pilot table and coverage before extending.

```bash
"${TRACE[@]}" --max-budget 26
"${SCORE[@]}" --quadrature 16 32 -o "$O/C_pilot"
```

## Extend and replay

Cumulative upper bounds are 260 and 520. After a completed pilot the two
extensions add at most 130 and 260 respectively. A completed rerun integrates
zero. The 104 command can also follow the pilot directly. Both quadratures
reuse the same frozen selection and launch order.

```bash
"${TRACE[@]}" --max-budget 52
"${TRACE[@]}" --max-budget 104
"${TRACE[@]}" --max-budget 104
"${SCORE[@]}" --quadrature 8 16 --quadrature 16 32 --write-nodes -o "$O/C_full"
```

Send the CTest output, plans, trace run JSON files and each score's table,
summary, arms CSV and parents JSON. Keep the H5 chunks and node details locally
for investigation. Use fresh score prefixes on replay.

U is greedy equal-area coverage. Compare M-area with E-area for selection,
then compare area with risk within each selector. Risk changes both Gaussian
weighting and flag concentration. Optional Gaussian controls require a separate
plan with --optional-arms and tracing with --include-optional. At most 728
distinct launches are needed for all seven arms through 104 in that plan.

Read the unknown bounds alongside disagreement. Visibility reductions use
common known support, angular reductions use paired trusted sky, and headline
flux comparisons use parents complete across the scored levels for each sky
and variant. Compare levels within one replay because this common set can
shrink during extension. Negative reductions are regressions. Inspect selected
and unselected groups for spillover. Mirror pairs are correlated. The oracle
measures detection on this cohort only. These results cannot establish
independent validation or full-frame accuracy.

Publications using SpECTRE code or data must cite SpECTRE and follow
[the publication policy](PublicationPolicy.md).
