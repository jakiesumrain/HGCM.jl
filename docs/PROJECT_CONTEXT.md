# HGCM.jl project context

HGCM stands for hybrid gradient and center of mass. The Julia package finds
electron flash positions in Andor camera frames. The command-line tool reads
Andor HDF5 files and writes positions, frame counts, and timing data.
The project tests whether centroiding can keep up with data collection
and preserve the resolution of the photoelectron spectrum.

## Code map

| Path | Role |
| --- | --- |
| `Project.toml` | Julia dependencies and test setup |
| `src/HGCM.jl` | Background estimate, stock flood fill, and flash centers |
| `src/labeling.jl` | Serial run-length labeling and threaded strip labeling |
| `src/andor.jl` | Andor input, frame order, timings, and result files |
| `bin/hgcm.jl` | Command-line interface for the Julia package |
| `test/runtests.jl` | Tests for coordinates, overlap, background, and HDF5 input and output |
| `benchmark/` | Reference benchmark reports and the Python scripts for the earlier PicassoSR comparison |
| `results/` | Local data products, ignored by Git |

HGCM estimates a background value for each UInt16 frame by default.
It uses the median after up to five rounds of clipping at three standard
deviations. It then groups pixels above a threshold. Pixels can connect
through an edge or a corner. Small groups get an intensity-weighted center.
Larger groups can use gradients to find more than one peak.

Run-length labeling is the default. Tiled labeling runs the same scan in
horizontal strips and joins groups across the seams before applying area
rules. The stock flood fill remains available for comparisons.
[Labeling options](../README.md#choose-a-labeling-backend)

Python sees the input `raw/data` shape as `(frames, y, x)`. HDF5.jl reads
it as `(x, y, frames)`. A call to `centroid!` takes one `image[x, y]` matrix.
The output positions use zero-based detector coordinates. The output also
records every frame's source file, source row, timestamp, and count.
See the [README](../README.md) for the result fields.

## Andor baseline on 1705_1ms_ele

The local input folder is `D:/work/data/20261113/1705_1ms_ele`. It has 2,763
frames of 1024 × 1024 pixels in 22 files. Read the inputs in filename order.
Keep the raw files and the archived detections read-only.

The original HGCM configuration used a 30 ADU threshold. An ADU is a unit
of camera intensity. It required three connected pixels and enabled
gradient splitting for groups of 41 pixels or more. The tuning sweep
tested 17 configurations. The selected configuration uses 28 ADU and
a two-pixel minimum, with gradient splitting off.

Run this command from the HGCM.jl directory to replay the selected configuration.
Create `results/` first if the directory is absent. Replace `INPUT` with the
Andor directory. Use a new output filename.

```shell
julia --threads=1 --project=. bin/hgcm.jl INPUT results/tuned_replay.h5 --threshold 28 --min-area 2 --overlap-area 1048577 --labeling stock --warmup
```

The overlap area in
this command exceeds the area of a whole 1024 × 1024 frame, so HGCM keeps
one center per retained group.

| Measurement on the same frames | Original HGCM | Tuned HGCM | PicassoSR |
| --- | ---: | ---: | ---: |
| Detections | 2,024,618 | 1,217,691 | 1,258,772 |
| Lower peak FWHM (pixel²) | 1,438 | 1,186 | 1,139 |
| Upper peak FWHM (pixel²) | 1,407 | 1,186 | 1,204 |
| Frames per second including reads | 49.2 | 48.4 | 3.5 |

FWHM means full width at half maximum above the local baseline.
The tuned run took about 4.4 ms or less for background correction and
centroiding on 95% of frames. The median capture interval was 100.05 ms.
The speed measurements came from saved frames on one worker.

## Option tests on 1105_1_ele

These tests use 1,200 sampled frames from a 120,000-frame acquisition, with
the same per-pixel dark correction and frame selection for the HGCM and
saved PicassoSR comparison. The HGCM baseline keeps the 28 ADU threshold,
two-pixel minimum, and splitting off. The sweep varies the overlap area with
the merge radius fixed at 1.5 pixels.

Every tested global overlap area of 500 pixels or higher preserved the Xe 4d
doublet on the sample. At 6,400 pixels, the low-energy signal was 14.9% of
the taller 4d peak, compared with 19.1% for PicassoSR and 6.9% with splitting
off. All 20 groups that reached 6,400 pixels included the spectrum center.
A separate prototype tested splitting only small groups inside a central region.
[Sample, settings, and measurements](../benchmark/ANDOR_1105_1_ELE.md)

## Start on the Windows workstation

If `julia` is absent from PATH, use
`%LOCALAPPDATA%/Programs/Julia-1.11.3/bin/julia.exe`.
Put the writable Julia cache in the ignored `depot/` directory if a local
cache is necessary. The standard Julia user depot can supply installed
packages.

If Git reports an ownership warning for this checkout, run this command
from the HGCM.jl root to inspect the status.

```shell
git -c safe.directory=D:/work/HGCM.jl status --short --branch
```

## Compare later changes

Use the same frames, preprocessing, histogram bins, detector center, rotation,
energy axis, and peak-width measurement for both methods. The `1705_1ms_ele`
tests use detector center X = 476, Y = 473 and an uncalibrated squared-radius
axis in pixel². The `1105_1_ele` tests use X = 475, Y = 473 and the saved
PicassoSR energy calibration. Both use one-pixel bins and Hansen–Law
inversion on all four quadrants after a 90° counterclockwise rotation.
[1705_1ms_ele spectra](../benchmark/ANDOR_PES.md) ·
[1105_1_ele spectra](../benchmark/ANDOR_1105_1_ELE.md)

Start by running the Julia tests. For `1705_1ms_ele`, use the saved spectra
as the reference plots. `results/tuning/selected_preset.json` records the
measured preset, and `results/tuning/sweep_results.csv` records the 17 cases.
These files and the raw data are local to the lab machine. Use the tracked
guides for settings and summary values on another checkout.

PicassoSR and PyAbel ran in a separate VMI Analysis environment for the
historical comparisons. In the read-only VMI GUI checkout, the reference
PicassoSR worker is in
`src/vmi_analysis/centroiding/process_andor_vmi_PICASSO_v5_h5_batch.py`.
The reference spectrum workflow is in `src/vmi_analysis/pes.py`.
Use a separate Python environment for new analysis and write the outputs
under HGCM.jl. [Original benchmark](../benchmark/ANDOR.md)
