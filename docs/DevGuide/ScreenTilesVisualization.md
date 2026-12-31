\cond NEVER
Distributed under the MIT License.
See LICENSE.txt for details.
\endcond

# Export a ScreenTiles frame {#screen_tiles_visualization}

After a successful job, use the exact published path from `IMAGE_MANIFEST`.
From the run directory, try

~~~sh
spectre render-image images/front/frame-000000/frame.h5 --output image.png
~~~

Use a new PNG name each time. The immediate frame directory also works.
Old hexadecimal paths work in place. Keep the published directory and its
attempts together and immutable. The command opens that one manifest and
does no discovery. A pending link, a raw pack and a checkpoint are invalid
inputs. Use real paths without symlinks and an existing output directory
on a filesystem supporting hard links. The command checks a private PNG
before linking it into place, and refuses to replace any file.

## Requirements

Use a SpECTRE build with Python bindings and ScreenTiles enabled. After
refreshing the CMake configuration, build the `cli` and `TestScreenImage`
targets and put the build's `bin` directory on `PATH`. For an installed CLI,
make the matching `TestScreenImage` executable available on `PATH` as well.
Python uses Click, NumPy, h5py and Pillow. No display server is needed.

The command runs `TestScreenImage verify` on the manifest. This calls the
full native Image 1.0 reader, checking identity, ownership, geometry,
storage, checksums and scientific values in all winning packs. A failure
stops export. A second read converts one tile at a time to display bytes.
Budget memory for the native resolution byte raster and PNG encoding.
Detector x increases right and y down from the upper left. Only the visible
raster is exported. There is no filtering, reprojection or resizing.

## Signals

~~~sh
spectre render-image --list-channels
frame=images/front/frame-000000/frame.h5
spectre render-image "$frame" --channel checker --output checker.png
spectre render-image "$frame" --channel band --exposure -1 \
  --tone-map asinh --output band.png
spectre render-image "$frame" --channel direction --strict --output strict.png
spectre render-image "$frame" --channel unknown --output unknown.png
~~~

Both directory layouts use the same diffuse Image 1.0 schema. The eight
linear `Means` components in model units are white, dirR/G/B, checker and
bandR/G/B. The default `direction` shows the filtered RGB sky whose sample
colours are 0.5 plus 0.4 times the source direction components. The other
views show a uniform white source, a one-degree checkerboard and synthetic
coloured bands. These are analytic tests. The frame contains no Gaia list
or calibrated stellar photometry. Generic one- and three-component images
are outside this command's scope.

Preview retains the full geometric denominator. Unknown support contributes
zero numerator. The stored means already include that weighting. Do not
divide by coverage or multiply by `Omega` (solid angle in steradians).
Half white plus half known zero and half white plus half unknown both give
0.5, displayed as 188 at default settings. With `--strict`, any positive
`Unknown` gives alpha zero, representing the native strict mean's NaN.
All other pixels including known black stay opaque. Stored means must be
finite. The summary counts pixels with any unknown weight before rounding.

Negative values are set to zero. Multiply the pixel peak by 2 raised to
the exposure in stops (default 0, range −32 to 32) and clip to [0,1].
Keep this peak for `linear` or use asinh(10 peak) / asinh(10) for `asinh`.
Scale RGB together to that peak, leaving zero black. Apply the standard
sRGB transfer to each component (12.92 x up to 0.0031308, otherwise
1.055 x^(1/2.4) − 0.055). Round each clipped value to the nearest byte
with floor(255 x + 0.5). No frame statistics enter this mapping.

## Diagnostic fractions

Each map uses a fixed dimensionless scale from black (0) to white (1),
clipped and rounded directly to bytes without sRGB, exposure, tone mapping
or strict masking. Small positive fractions can round to black.

- `unknown` shows the stored unknown weight. `coverage` shows its complement,
  including supported dark contributions.
- The four `Assessment` columns give weight fractions for `crossing`
  (source crossing), `model-absent` (source absent in the model),
  `numerical-miss` and `incomplete`. These describe trace assessments.
  Unknown weight can include additional unresolved contributions.

The diffuse `Causes` bits mark legacy data and unclassified unknowns.
`Choices` records donor selections. Neither provides an exact map of
receiving pixels that were corrected or refiltered.

Cite SpECTRE when publishing results and follow the
[publication policy](../PublicationPolicy.md).
