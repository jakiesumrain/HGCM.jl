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
| `src/HGCM.jl` | Background estimate, connected pixel groups, and flash centers |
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

Python sees the input `raw/data` shape as `(frames, y, x)`. HDF5.jl reads
it as `(x, y, frames)`. A call to `centroid!` takes one `image[x, y]` matrix.
The output positions use zero-based detector coordinates. The output also
records every frame's source file, source row, timestamp, and count.
See the [README](../README.md) for the result fields.

## Current Andor baseline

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
julia --threads=1 --project=. bin/hgcm.jl INPUT results/tuned_replay.h5 --threshold 28 --min-area 2 --overlap-area 1048577 --warmup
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

The photoelectron spectrum (PES) tests use the same frames for both
methods. They bin the positions with one-pixel bins and use center
X = 476, Y = 473. The reconstruction rotates the histogram 90°
counterclockwise before PyAbel applies Hansen–Law inversion to all four
quadrants. The comparison
uses the squared radius axis in pixel² and scales the taller peak to 100%.
[The Andor spectrum tests](../benchmark/ANDOR_PES.md)

Start by running the Julia tests. If you need a reference plot, use the
saved spectra. `results/tuning/selected_preset.json` records the
measured preset. `results/tuning/sweep_results.csv` records the 17 cases.
These files and the raw data are local to the lab machine. Use the
tracked guides for settings and summary values on another checkout.

PicassoSR and PyAbel ran in a separate VMI Analysis environment for the
historical comparisons. In the read-only VMI GUI checkout, the reference
PicassoSR worker is in
`src/vmi_analysis/centroiding/process_andor_vmi_PICASSO_v5_h5_batch.py`.
The reference spectrum workflow is in `src/vmi_analysis/pes.py`.
Use a separate Python environment for new analysis and write the outputs
under HGCM.jl. [Original benchmark](../benchmark/ANDOR.md)
