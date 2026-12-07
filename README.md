# HGCM.jl

HGCM finds electron flashes in camera frames and returns subpixel positions. It
implements the hybrid gradient–center-of-mass method described by DeWitt et al.
[Paper and method](https://doi.org/10.1021/acs.jpca.2c06214)

## Run on Andor HDF5

Install Julia 1.10 or newer. Run these commands from this repository.
This example uses the tuned configuration for the tested 1024 × 1024 Andor frames.

```shell
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. bin/hgcm.jl INPUT OUTPUT.h5 --threshold 28 --min-area 2 --overlap-area 1048577
```

The command accepts one HDF5 file or a folder of `.h5` files. It reads
`raw/data` in the Andor layout `(frames, y, x)` as seen from Python and uses
timestamp columns 4 and 5 of `raw/meta`, numbered from 1. Files are processed in
filename order. Keep the output outside the input folder for easier repeat runs.
The command creates a new file and refuses to overwrite an existing file.
`--help` lists all options.

The default `--background sigma-clip` estimates one background value per
UInt16 frame. It takes the median after up to five passes, clipping at three
standard deviations around the median on each pass. Use `--background none`
if the frames already have zero background.

- `--threshold` is required. A pixel must be strictly above background plus
  this threshold, in camera intensity units (ADU). Changing it also changes
  which pixels connect and how large the groups are.
- `--min-area` defaults to 3 pixels. It rejects groups with fewer above-threshold
  pixels. Pixels can connect along an edge or a corner.
- `--overlap-area` is required and must be at least `--min-area`. At or above
  this group size, HGCM searches for peaks along both axes and interpolates the
  gradient zero crossings. Smaller groups and groups with no usable peak get
  one intensity-weighted center.
- `--merge-radius` defaults to 1.5 pixels. It combines gradient candidates
  closer than this distance within a group, weighting them by their peak
  intensities. A radius of zero disables candidate merging.

## Choose a labeling backend

| `--labeling` | How HGCM finds connected groups |
| --- | --- |
| `runs` (default) | Scans rows and joins adjacent runs of above-threshold pixels. |
| `tiled` | Labels horizontal strips in parallel and joins their components across strip boundaries. |
| `stock` | Uses the original pixel-by-pixel flood fill for comparisons. |

For tiled labeling, start Julia with multiple threads. `--tiles` sets the
maximum number of strips per frame and defaults to the Julia thread count.
For example, this uses up to four strips at a time.

```shell
julia --threads=4 --project=. bin/hgcm.jl INPUT OUTPUT.h5 --threshold 28 --min-area 2 --overlap-area 1048577 --labeling tiled --tiles 4
```

The backend leaves the threshold, areas, and merge radius as separate settings.
In `runs` and `tiled` modes, groups that reach the overlap area use the original
queue order for gradient candidate selection and merging. The intensity-weighted
center can differ at floating-point rounding precision because the run labelers
sum the pixels in a different order. Tiled mode uses a serial scan for Julia
matrices without strided storage.

## Choose settings for Andor spectra

Start with **28 ADU, a two-pixel minimum, and splitting off** for the tested
acquisitions. An overlap area larger than the frame disables splitting. Use
`1048577` for 1024 × 1024 frames. For a different detector or gain, measure
background noise and the areas of isolated flashes before choosing a threshold
and minimum area.

On the dark-corrected `1105_1_ele` sample, every tested global overlap area
of 500 pixels or higher preserved the Xe 4d doublet. Low-energy intensity
still depended strongly on the cutoff. At 6,400 pixels, splitting stayed
enabled and the low-energy intensity was close to the saved PicassoSR level.
Use the split-off setting for the baseline PES.
[1105_1_ele option tests](benchmark/ANDOR_1105_1_ELE.md)

## Use from Julia

```julia
using HGCM

settings = Settings(threshold=28, min_area=2, overlap_area=length(frame) + 1)
workspace = Workspace()
hits = Detection[]
background = clipped_background!(workspace, frame)
centroid!(hits, workspace, frame, settings; background)
```

Pass a Julia matrix indexed as `frame[x, y]`. For example, reading one frame
from an Andor HDF5 stack with HDF5.jl already gives this order. Reuse the
workspace and result vector across frames in one caller. Each call replaces
`hits` with the detections in that frame. Choose a backend with
`Workspace(labeling=:tiled, tiles=4)` or `Workspace(labeling=:stock)`.
`run_andor` accepts the same `labeling` and `tiles` keywords.

For a per-pixel dark map, subtract it from the frame in floating point before
calling `centroid!` with `background=0.0`. The CLI's `--background none` sets
the scalar background to zero for its UInt16 input. Apply a separate dark map
in the Julia workflow.

## Output HDF5

| Dataset | Contents |
| --- | --- |
| `files` | Input file names |
| `frames/file_index`, `frames/source_row` | Zero-based index into `files` and zero-based row in the source file |
| `frames/timestamp_ns`, `frames/count` | Nanosecond timestamp and detection count, including frames with zero detections |
| `frames/background` | Background subtracted in ADU |
| `events/frame`, `events/x`, `events/y` | Zero-based output frame index and zero-based subpixel coordinates |
| `events/method` | 0 for intensity-weighted center, 1 for gradient |
| `frames/background_s`, `frames/detect_s` | Per-frame processing time in seconds |
| `batches/first_frame`, `batches/count`, `batches/read_s` | HDF5 read start, number of frames, and time in seconds |

The root attributes `labeling` and `tiles` record the selected backend and
maximum strip count. Older files may omit these attributes.

Run the Julia tests with `julia --project=. -e "using Pkg; Pkg.test()"`.
Julia and HDF5.jl are sufficient to run HGCM. The comparison scripts use the
VMI Analysis Python environment for PicassoSR and PyAbel.
See the original speed and count tests. [Andor benchmark](benchmark/ANDOR.md)
See how the photoelectron spectra changed across 17 configurations.
[Andor spectrum and tuning tests](benchmark/ANDOR_PES.md)

## Develop in this repository

Read the project instructions and context before starting a change.
[Agent instructions](AGENTS.md) · [Project context](docs/PROJECT_CONTEXT.md)
